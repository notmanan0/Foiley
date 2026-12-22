use crate::cmd::foil::{extract_3d_station_regimes, make_batch_cases, print_multipoint_summary, select_3d_polar};
use crate::io::{ensure_polars, import_file, plane_polar_table, resolve_foil, run_job, strips_csv};
use crate::progress_ui::Ui;
use foiley_aero3d::PlanePolarDef;
use foiley_app::{JobKind, JobManager, JobOutput, Project};
use foiley_foil2d::{AnalysisSettings, Foil, Sweep};
use std::path::{Path, PathBuf};

/// JSON job script.
#[derive(serde::Deserialize)]
struct Script {
    #[serde(default)]
    project: Option<PathBuf>,
    #[serde(default)]
    save: Option<PathBuf>,
    #[serde(default)]
    output_dir: Option<PathBuf>,
    steps: Vec<Step>,
}

#[derive(serde::Deserialize)]
#[serde(rename_all = "snake_case")]
enum Step {
    Import(PathBuf),
    Naca(String),
    FoilPolar {
        foil: String,
        #[serde(default)]
        settings: AnalysisSettings,
        sweep: Sweep,
    },
    Batch {
        foils: Vec<String>,
        re: Vec<f64>,
        #[serde(default)]
        mach: Vec<f64>,
        #[serde(default)]
        ncrit: Vec<f64>,
        #[serde(default)]
        settings: AnalysisSettings,
        sweep: Sweep,
    },
    PlanePolar {
        #[serde(default)]
        plane: Option<String>,
        def: PlanePolarDef,
        #[serde(default = "six")]
        auto_polars: usize,
    },
    Optimize {
        foil: String,
        #[serde(default)]
        name: Option<String>,
        #[serde(default)]
        from_3d: Option<From3dSpec>,
        #[serde(default)]
        settings: foiley_foil2d::optim::OptimSettings,
    },
    CopyPlane {
        #[serde(default)]
        plane: Option<String>,
        name: String,
        #[serde(default)]
        wing: Option<usize>,
        #[serde(default)]
        replace_foil: Option<(String, String)>,
    },
    ImportFuselage {
        file: PathBuf,
        #[serde(default)]
        plane: Option<String>,
        /// metres per file unit (default: what a STEP file declares, metres for STL)
        #[serde(default)]
        scale: Option<f64>,
    },
}

#[derive(serde::Deserialize)]
struct From3dSpec {
    #[serde(default)]
    polar: Option<String>,
    #[serde(default)]
    wing: usize,
    #[serde(default)]
    station_y: Option<f64>,
    #[serde(default)]
    station_frac: Option<f64>,
}

fn six() -> usize {
    6
}

pub fn run_script(mgr: &mut JobManager, ui: &mut Ui, path: &Path) -> Result<(), String> {
    let text = std::fs::read_to_string(path).map_err(|e| format!("{}: {e}", path.display()))?;
    let sc: Script = serde_json::from_str(&text).map_err(|e| format!("{}: {e}", path.display()))?;
    let base = path.parent().unwrap_or(Path::new("."));
    let rel = |p: &Path| if p.is_absolute() { p.to_path_buf() } else { base.join(p) };
    let mut proj = match &sc.project {
        Some(p) => Project::load(&rel(p))?,
        None => Project::new("script"),
    };
    let outdir = sc.output_dir.as_ref().map(|d| rel(d));
    if let Some(d) = &outdir {
        std::fs::create_dir_all(d).map_err(|e| e.to_string())?;
    }
    let n = sc.steps.len();
    for (k, step) in sc.steps.into_iter().enumerate() {
        eprintln!("step {}/{n}", k + 1);
        match step {
            Step::Import(p) => eprintln!("  imported {}", import_file(&mut proj, &rel(&p))?),
            Step::Naca(c) => {
                let f = Foil::naca(&c).map_err(|e| e.to_string())?;
                eprintln!("  added {}", f.name);
                proj.upsert_foil(f);
            }
            Step::FoilPolar { foil, settings, sweep } => {
                let f = resolve_foil(&foil, &proj)?;
                if let JobOutput::FoilPolar { polar, .. } = run_job(mgr, ui, &format!("{} polar", f.name), JobKind::FoilPolar { foil: f, settings, sweep })? {
                    if let Some(d) = &outdir {
                        std::fs::write(d.join(format!("{}.csv", polar.export_stem())), polar.to_csv()).map_err(|e| e.to_string())?;
                    }
                    proj.add_foil_polar(polar);
                }
            }
            Step::Batch { foils, re, mach, ncrit, settings, sweep } => {
                let fs: Vec<Foil> = foils.iter().map(|s| resolve_foil(s, &proj)).collect::<Result<_, _>>()?;
                let mach = if mach.is_empty() { vec![0.0] } else { mach };
                let ncrit = if ncrit.is_empty() { vec![9.0] } else { ncrit };
                let cases = make_batch_cases(&re, &mach, &ncrit);
                if let JobOutput::Batch(pols) = run_job(mgr, ui, "batch", JobKind::Batch { foils: fs, cases, settings, sweep })? {
                    for p in pols {
                        if let Some(d) = &outdir {
                            std::fs::write(d.join(format!("{}.csv", p.export_stem())), p.to_csv()).map_err(|e| e.to_string())?;
                        }
                        proj.add_foil_polar(p);
                    }
                }
            }
            Step::Optimize { foil, name, from_3d, mut settings } => {
                let f = resolve_foil(&foil, &proj)?;
                if let Some(ref explicit) = name {
                    if proj.foil(explicit).is_some() {
                        return Err(format!("optimize: foil '{explicit}' already exists in the project (choose a distinct name)"));
                    }
                }
                if let Some(spec) = from_3d {
                    let polar = select_3d_polar(&proj, spec.polar.as_deref())?;
                    let station_str = if let Some(y) = spec.station_y {
                        if !y.is_finite() {
                            return Err("from_3d: station_y must be finite".into());
                        }
                        Some(format!("{y}"))
                    } else if let Some(frac) = spec.station_frac {
                        if !frac.is_finite() || !(0.0..=1.0).contains(&frac) {
                            return Err(format!("from_3d: station_frac {frac} must be between 0 and 1"));
                        }
                        Some(format!("{}%", frac * 100.0))
                    } else {
                        None
                    };
                    let (chosen, regimes) = extract_3d_station_regimes(&proj, polar, spec.wing, station_str.as_deref())?;
                    settings.operating_points = regimes.iter().map(|sp| sp.to_default_operating_point()).collect();
                    eprintln!("  3D station: {} {} y = {:.3} m ({:.0}% span, c = {:.3} m)", polar.plane, chosen.wing_name, chosen.span_pos, chosen.span_frac * 100.0, chosen.chord);
                }
                settings.validate()?;
                settings.analysis.validate()?;
                let spar_opt = settings.spar;
                if let JobOutput::Optimise(r) = run_job(mgr, ui, &format!("optimise {}", f.name), JobKind::Optimise { foil: f.clone(), settings })? {
                    let b = r.best.as_ref().filter(|c| c.constraints_met()).ok_or("optimize: no feasible design satisfied all constraints")?;
                    if !b.op_points.is_empty() {
                        print_multipoint_summary(&r, spar_opt);
                    }
                    let mut g = b.foil.clone();
                    g.name = name.unwrap_or_else(|| proj.unique_foil_name(&format!("{} opt", f.name)));
                    eprintln!("  best -> foil '{}'", g.name);
                    proj.foils.push(g);
                }
            }
            Step::CopyPlane { plane, name, wing, replace_foil } => {
                if proj.planes.iter().any(|p| p.name == name) {
                    return Err(format!("copy_plane: plane '{name}' already exists in the project"));
                }
                let src_pl = match &plane {
                    Some(n) => proj.planes.iter().find(|p| &p.name == n).cloned().ok_or_else(|| format!("no plane '{n}'"))?,
                    None => proj.planes.first().cloned().ok_or("no plane loaded")?,
                };
                let mut copy = src_pl;
                copy.name = name.clone();
                if let Some(target) = wing {
                    if target >= copy.wings.len() {
                        return Err(format!("copy_plane: wing index {target} out of range (plane '{}' has {} wing(s))", copy.name, copy.wings.len()));
                    }
                }
                if let Some((old_f, new_f)) = replace_foil {
                    if proj.foil(&new_f).is_none() {
                        return Err(format!("copy_plane: replacement foil '{new_f}' is not in the project"));
                    }
                    let mut replaced = 0usize;
                    for (iw, w) in copy.wings.iter_mut().enumerate() {
                        if wing.is_some_and(|target| target != iw) {
                            continue;
                        }
                        for sec in &mut w.sections {
                            if sec.foil_right == old_f {
                                sec.foil_right = new_f.clone();
                                replaced += 1;
                            }
                            if sec.foil_left == old_f {
                                sec.foil_left = new_f.clone();
                                replaced += 1;
                            }
                        }
                    }
                    if replaced == 0 {
                        return Err(format!("copy_plane: no section matched foil '{old_f}'"));
                    }
                }
                eprintln!("  added plane '{}'", copy.name);
                proj.planes.push(copy);
            }
            Step::ImportFuselage { file, plane, scale } => {
                let idx = match &plane {
                    Some(n) => proj.planes.iter().position(|p| &p.name == n).ok_or_else(|| format!("no plane '{n}'"))?,
                    None => 0,
                };
                eprintln!("  {}", proj.import_fuselage(&rel(&file), idx, scale, 3000)?);
            }
            Step::PlanePolar { plane, def, auto_polars } => {
                let pl = match &plane {
                    Some(n) => proj.planes.iter().find(|p| &p.name == n).cloned().ok_or_else(|| format!("no plane '{n}'"))?,
                    None => proj.planes.first().cloned().ok_or("no plane loaded")?,
                };
                for foil in proj.ensure_plane_foils(&pl, &[base]) {
                    eprintln!("  added foil {foil}");
                }
                let mut def = def;
                if def.name.is_empty() {
                    def.name = def.auto_name();
                }
                ensure_polars(mgr, ui, &mut proj, &pl, &def, auto_polars)?;
                let db = proj.foil_db();
                if let JobOutput::PlanePolar(pol) = run_job(mgr, ui, &format!("{} {}", pl.name, def.name), JobKind::PlanePolar { plane: pl, db, def })? {
                    print!("{}", plane_polar_table(&pol));
                    if let Some(d) = &outdir {
                        std::fs::write(d.join(format!("{}_{}.csv", pol.plane.replace(' ', "_"), pol.name)), pol.to_csv()).map_err(|e| e.to_string())?;
                        if pol.points.iter().any(|q| !q.strips.is_empty()) {
                            std::fs::write(d.join(format!("{}_{}_strips.csv", pol.plane.replace(' ', "_"), pol.name)), strips_csv(&pol)).map_err(|e| e.to_string())?;
                        }
                    }
                    proj.add_plane_polar(*pol);
                }
            }
        }
    }
    if let Some(s) = &sc.save {
        proj.save(&rel(s))?;
        eprintln!("saved {}", rel(s).display());
    }
    Ok(())
}
