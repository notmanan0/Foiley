//! `foiley-import <in> --out <out> [--units auto|m|cm|mm|in|ft|FACTOR]
//! [--target-triangles N] [--json-report]`
//!
//! * `.xfl` / `.fl5` / `.plr` (and `.avl`) -> a Foiley project (`.foiley`);
//! * `.step` / `.stp` -> an STL body in metres (STEP units are read from
//!   the file; `--units` scales the result further).
//!
//! `--wire` writes the JSON that `foiley` reads back instead of a project or
//! STL (lossless f64).  The report goes to stderr as text, or to stdout as
//! JSON with `--json-report`.

#[global_allocator]
static GLOBAL: mimalloc::MiMalloc = mimalloc::MiMalloc;

use clap::Parser;
use foiley_app::Project;
use foiley_core::Progress;
use foiley_aero3d::cad::Tri;
use std::path::{Path, PathBuf};

#[derive(Parser)]
#[command(name = "foiley-import", version, about = "Convert xflr5 / flow5 archives to Foiley projects and STEP bodies to STL")]
struct Cli {
    /// input: .xfl, .fl5, .plr, .avl, .step or .stp
    input: PathBuf,
    /// output: .foiley (archives) or .stl (STEP)
    #[arg(long)]
    out: PathBuf,
    /// extra scale to metres for STEP bodies: auto (the file's own units), m, cm, mm, in, ft or a factor
    #[arg(long, default_value = "auto")]
    units: String,
    /// STEP: tessellate to about this many triangles
    #[arg(long, default_value_t = 4000)]
    target_triangles: usize,
    /// print the conversion report as JSON on stdout
    #[arg(long)]
    json_report: bool,
    /// write the JSON wire format `foiley` reads (lossless) instead of a project / STL
    #[arg(long, hide = true)]
    wire: bool,
}

fn unit_scale(units: &str) -> Result<Option<f64>, String> {
    Ok(match units.to_ascii_lowercase().as_str() {
        "auto" | "" => None,
        "m" => Some(1.0),
        "cm" => Some(0.01),
        "mm" => Some(0.001),
        "in" => Some(0.0254),
        "ft" => Some(0.3048),
        s => Some(s.parse::<f64>().ok().filter(|v| v.is_finite() && *v > 0.0).ok_or_else(|| format!("bad --units {units}"))?),
    })
}

fn write_json<T: serde::Serialize>(path: &Path, v: &T) -> Result<(), String> {
    let f = std::fs::File::create(path).map_err(|e| format!("{}: {e}", path.display()))?;
    let mut w = std::io::BufWriter::new(f);
    serde_json::to_writer(&mut w, v).map_err(|e| e.to_string())?;
    std::io::Write::flush(&mut w).map_err(|e| e.to_string())
}

fn step(cli: &Cli) -> Result<serde_json::Value, String> {
    let text = std::fs::read_to_string(&cli.input).map_err(|e| format!("cannot read {}: {e}", cli.input.display()))?;
    let (mut tris, mut notes): (Vec<Tri>, Vec<String>) = foiley_import::step::read_step_target_with(&text, cli.target_triangles, &Progress::none())?;
    if let Some(s) = unit_scale(&cli.units)? {
        for t in &mut tris {
            for p in t.iter_mut() {
                *p = *p * s;
            }
        }
        notes.push(format!("scaled by {s}"));
    }
    let report = serde_json::json!({ "source": cli.input.file_name().map(|f| f.to_string_lossy().to_string()), "triangles": tris.len(), "notes": notes });
    if cli.wire {
        write_json(&cli.out, &foiley_app::companion::StepWire { triangles: tris, notes })?;
    } else {
        let name = cli.input.file_stem().map(|s| s.to_string_lossy().to_string()).unwrap_or_default();
        std::fs::write(&cli.out, foiley_aero3d::cad::write_stl(&tris, &name)).map_err(|e| format!("{}: {e}", cli.out.display()))?;
        if !cli.json_report {
            eprintln!("{}: {} triangles{}", cli.input.display(), tris.len(), notes.iter().map(|n| format!("; {n}")).collect::<String>());
        }
    }
    Ok(report)
}

fn archive(cli: &Cli) -> Result<serde_json::Value, String> {
    let imp = foiley_import::legacy_io::read_any(&cli.input)?;
    let mut report = imp.report.clone();
    if report.source.is_empty() {
        report.source = cli.input.file_name().map(|f| f.to_string_lossy().to_string()).unwrap_or_default();
    }
    let json = serde_json::to_value(&report).map_err(|e| e.to_string())?;
    if cli.wire {
        write_json(&cli.out, &imp)?;
    } else {
        let name = cli.input.file_stem().map(|s| s.to_string_lossy().to_string()).unwrap_or_else(|| "imported".into());
        let mut p = Project::new(&name);
        let rep = foiley_app::interchange::merge_into(&mut p, imp, &cli.input);
        p.save(&cli.out)?;
        if !cli.json_report {
            eprint!("{}", rep.text());
        }
    }
    Ok(json)
}

fn main() {
    let cli = Cli::parse();
    let ext = cli.input.extension().and_then(|e| e.to_str()).unwrap_or("").to_ascii_lowercase();
    let r = if matches!(ext.as_str(), "step" | "stp") { step(&cli) } else { archive(&cli) };
    match r {
        Ok(report) => {
            if cli.json_report {
                println!("{report}");
            }
        }
        Err(e) => {
            eprintln!("foiley-import: {e}");
            std::process::exit(1);
        }
    }
}
