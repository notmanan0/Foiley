//! `foiley-studio`: Foiley Studio, the graphical interface.
//!
//! The headless `foiley` binary starts it for `foiley studio [files]`,
//! `foiley <file>`, desktop starts and `foiley snap`, so the command line
//! never links the windowing and GL stack.  It can also be run directly.

#[global_allocator]
static GLOBAL: mimalloc::MiMalloc = mimalloc::MiMalloc;

#[cfg(feature = "snap")]
mod cli_snap;
mod desktop;

use clap::{Parser, Subcommand, ValueEnum};
use std::ffi::OsString;
use std::path::PathBuf;

#[derive(Parser)]
#[command(name = "foiley-studio", version, about = "Foiley Studio, the graphical interface of Foiley", args_conflicts_with_subcommands = true)]
struct Cli {
    /// compute threads (0 = all cores but one)
    #[arg(long, global = true, default_value_t = 0)]
    threads: usize,
    /// files to open: .foiley project, xflr5 .xfl / flow5 .fl5 project, .plr polars, plane XML, AVL geometry, foil .dat
    files: Vec<PathBuf>,
    /// module to start in
    #[arg(long, value_enum)]
    module: Option<StudioModule>,
    /// start a 3D panel analysis of the first plane right away
    #[arg(long)]
    run: bool,
    #[command(subcommand)]
    cmd: Option<Cmd>,
}

#[derive(Subcommand)]
enum Cmd {
    /// Capture Foiley Studio images and motion traces without opening a window
    #[cfg(feature = "snap")]
    Snap(cli_snap::SnapArgs),
}

#[derive(Clone, Copy, ValueEnum)]
pub(crate) enum StudioModule {
    /// foil design
    Foil,
    /// 2D analysis
    #[value(name = "2d")]
    Analysis2d,
    /// plane design
    Plane,
    /// 3D analysis
    #[value(name = "3d")]
    Analysis3d,
    /// stability
    Stability,
}

impl From<StudioModule> for foiley_studio::Module {
    fn from(m: StudioModule) -> Self {
        match m {
            StudioModule::Foil => Self::FoilDesign,
            StudioModule::Analysis2d => Self::FoilAnalysis,
            StudioModule::Plane => Self::PlaneDesign,
            StudioModule::Analysis3d => Self::PlaneAnalysis,
            StudioModule::Stability => Self::Stability,
        }
    }
}

/// The first argument after the global `--threads` option.
fn first_command(args: &[OsString]) -> Option<String> {
    let mut it = args.iter().skip(1).map(|a| a.to_string_lossy());
    while let Some(a) = it.next() {
        if a == "--threads" {
            it.next();
        } else if !a.starts_with("--threads=") {
            return Some(a.into_owned());
        }
    }
    None
}

fn main() {
    let args: Vec<OsString> = std::env::args_os().collect();
    let cli = Cli::try_parse_from(&args).unwrap_or_else(|error| {
        // `foiley snap` documents exit status 1 for argument errors
        if error.use_stderr() && first_command(&args).as_deref() == Some("snap") {
            let _ = error.print();
            std::process::exit(1);
        }
        error.exit()
    });
    if let Err(e) = foiley_app::jobs::check_threads(cli.threads) {
        eprintln!("foiley-studio: {e}");
        std::process::exit(1);
    }
    #[cfg(feature = "snap")]
    if let Some(Cmd::Snap(snap)) = cli.cmd {
        snap.run(cli.threads);
        return;
    }
    let launch = foiley_studio::Launch { files: cli.files, module: cli.module.map(Into::into), run: cli.run, threads: cli.threads };
    let desktop = desktop::from_desktop();
    if desktop {
        desktop::free_console();
    }
    if let Err(e) = foiley_studio::run(launch) {
        if desktop {
            foiley_studio::error_dialog(&e);
        }
        eprintln!("foiley-studio: {e}");
        std::process::exit(1);
    }
}
