//! `foiley`: headless command-line driver for the Foiley airfoil, wing,
//! plane, propeller, and AVL analysis engines.

#[global_allocator]
static GLOBAL: mimalloc::MiMalloc = mimalloc::MiMalloc;

/// A line for the user on stderr: plain text, or a JSON object with
/// `--json-progress`, which promises nothing but JSON lines there.
macro_rules! note {
    ($($text:tt)*) => { $crate::progress_ui::note(&format!($($text)*)) };
}

mod args;
mod cmd;
mod io;
mod launch;
mod legacy;
mod progress_ui;
mod script;
mod strict;

use args::{Cli, Cmd, COMMAND_NAMES};
use clap::{Parser, ValueEnum};
use foiley_app::JobManager;
use progress_ui::Ui;
use std::ffi::OsString;
use std::io::IsTerminal;

fn real_main() -> Result<(), String> {
    let mut args: Vec<OsString> = std::env::args_os().collect();
    launch::route(&mut args, COMMAND_NAMES);
    let cli = Cli::try_parse_from(&args).unwrap_or_else(|error| error.exit());
    let Some(cmd) = cli.cmd else {
        if !std::io::stdin().is_terminal() {
            return legacy::run(None, cli.verbose);
        }
        return Err("no command given. Try `foiley --help`, or pipe an XFoil script on stdin (or use `foiley xfoil`). `foiley studio` opens the graphical interface.".into());
    };
    let cmd = match cmd {
        Cmd::Studio { files, module, run } => {
            let mut a: Vec<OsString> = Vec::new();
            if let Some(m) = module {
                a.push("--module".into());
                a.push(m.to_possible_value().expect("module name").get_name().into());
            }
            if run {
                a.push("--run".into());
            }
            a.push("--".into());
            a.extend(files.into_iter().map(OsString::from));
            return launch::studio(cli.threads, a);
        }
        Cmd::Snap { args } => return launch::studio(cli.threads, std::iter::once(OsString::from("snap")).chain(args).collect()),
        cmd => cmd,
    };
    progress_ui::set_json(cli.json_progress);
    let mut mgr = JobManager::new(foiley_app::jobs::check_threads(cli.threads)?);
    let mut ui = Ui::new(cli.quiet, cli.verbose, cli.json_progress);
    match cmd {
        Cmd::Xfoil { file } => legacy::run(file, cli.verbose),
        Cmd::Avl { file, mass, run, exec, json } => cmd::extra::run_avl(file, mass, run, exec, json),
        Cmd::Project { file, save } => cmd::extra::run_project(file, save),
        Cmd::Foil(fc) => cmd::foil::run(&mut mgr, &mut ui, fc),
        Cmd::Plane(pc) => cmd::plane::run(&mut mgr, &mut ui, pc),
        Cmd::Prop { blades, radius, velocity, rpm, thrust, kv, voltage, throttle, json } => {
            cmd::extra::run_prop(blades, radius, velocity, rpm, thrust, kv, voltage, throttle, json)
        }
        Cmd::Run { script: path } => script::run_script(&mut mgr, &mut ui, &path),
        Cmd::Serve => cmd::extra::run_serve(),
        Cmd::Studio { .. } | Cmd::Snap { .. } => unreachable!(),
    }
}

fn main() {
    match real_main() {
        Ok(()) => {}
        Err(e) => {
            progress_ui::error(&e);
            std::process::exit(if e == "cancelled" { 130 } else { 1 });
        }
    }
}

#[cfg(test)]
mod parse_tests {
    use crate::cmd::foil::{parse_op_point, parse_spar};
    use crate::io::csv_escape;
    use foiley_foil2d::optim::DragGoal;

    #[test]
    fn parse_op_point_and_spar_and_csv_escape() {
        let p = parse_op_point("Slow:1.2e5:0.9:<=orig:1.5").unwrap();
        assert_eq!(p.label, "Slow");
        assert!((p.re - 1.2e5).abs() < 1.0);
        assert!((p.cl - 0.9).abs() < 1e-9);
        assert_eq!(p.goal, DragGoal::AtMostOriginal);
        assert!((p.weight - 1.5).abs() < 1e-9);

        let p2 = parse_op_point("2e5:0.5:<=0.011").unwrap();
        assert!(p2.label.is_empty());
        assert_eq!(p2.goal, DragGoal::AtMost { cd: 0.011 });

        let p3 = parse_op_point("Cruise:1.8e5:0.5:=0.009:2").unwrap();
        assert_eq!(p3.goal, DragGoal::Target { cd: 0.009 });

        assert!(parse_op_point("cruise:175000:0.50:min:1:extra").is_err());
        assert!(parse_op_point("cruise:NaN:0.50:min").is_err());
        assert!(parse_op_point("cruise:1.8e5:0.50:min:inf").is_err());

        let sp = parse_spar("0.30,11.5%").unwrap();
        assert!((sp.x - 0.30).abs() < 1e-9 && (sp.min_thickness - 0.115).abs() < 1e-9);
        assert!(parse_spar("0.30,0.115,extra").is_err());
        assert!(parse_spar("NaN,0.115").is_err());

        assert_eq!(csv_escape("cd_0_Cruise"), "cd_0_Cruise");
        assert_eq!(csv_escape("cd_0_a,b\"c"), "\"cd_0_a,b\"\"c\"");
    }
}
