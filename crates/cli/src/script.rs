use crate::cmd::foil::{extract_3d_station_regimes, make_batch_cases, print_multipoint_summary, select_3d_polar};
use crate::io::{ensure_polars, import_file, plane_polar_table, preflight_output, resolve_foil, run_job, strips_csv, write_file};
use crate::progress_ui::Ui;
use crate::strict;
use foiley_aero3d::PlanePolarDef;
use foiley_app::{JobKind, JobManager, JobOutput, Project};
use foiley_foil2d::{AnalysisSettings, Foil, Sweep};
use std::collections::HashMap;
use std::path::{Path, PathBuf};

/// JSON job script.
#[derive(serde::Deserialize)]
#[serde(deny_unknown_fields)]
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
#[serde(rename_all = "snake_case", deny_unknown_fields)]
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
#[serde(deny_unknown_fields)]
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

/// Misspelled keys of the settings and definitions inside the steps.
fn unknown_keys(script: &serde_json::Value) -> Vec<String> {
    use foiley_aero3d::analysis::{ControlRange, ElevatorTrim, ExtraDrag, Range};
    use foiley_aero3d::geom::Inertia;
    use foiley_foil2d::optim::{ObjectiveSpec, OperatingPoint, OptimSettings, SparConstraint};
    let mut unknown = Vec::new();
    for (k, step) in script["steps"].as_array().into_iter().flatten().enumerate() {
        let u = &mut unknown;
        let at = |place: &str| format!("step {}: {place}", k + 1);
        for kind in ["foil_polar", "batch"] {
            strict::check::<AnalysisSettings>(&step[kind]["settings"], &at("settings"), u);
        }
        let def = &step["plane_polar"]["def"];
        strict::check::<PlanePolarDef>(def, &at("def"), u);
        strict::check::<Range>(&def["range"], &at("range"), u);
        strict::check::<foiley_core::atmosphere::Fluid>(&def["fluid"], &at("fluid"), u);
        strict::check::<Inertia>(&def["inertia"], &at("inertia"), u);
        strict::check::<foiley_aero3d::FamilySelector>(&def["family"], &at("family"), u);
        strict::check::<ElevatorTrim>(&def["elevator_trim"], &at("elevator_trim"), u);
        for range in def["ranges"].as_array().into_iter().flatten() {
            strict::check::<ControlRange>(range, &at("ranges"), u);
        }
        for drag in def["extra_drag"].as_array().into_iter().flatten() {
            strict::check::<ExtraDrag>(drag, &at("extra_drag"), u);
        }
        let settings = &step["optimize"]["settings"];
        strict::check::<OptimSettings>(settings, &at("settings"), u);
        strict::check::<AnalysisSettings>(&settings["analysis"], &at("analysis"), u);
        strict::check::<SparConstraint>(&settings["spar"], &at("spar"), u);
        for point in settings["operating_points"].as_array().into_iter().flatten() {
            strict::check::<OperatingPoint>(point, &at("operating_points"), u);
        }
        for objective in settings["objectives"].as_array().into_iter().flatten() {
            strict::check::<ObjectiveSpec>(objective, &at("objectives"), u);
        }
    }
    unknown
}

/// Where a run writes its files, relative to the script.
struct Place<'a> {
    base: &'a Path,
    outdir: Option<PathBuf>,
    /// CSV names used in this run -> the polar (plane, name) they belong to
    used: HashMap<String, (String, String)>,
}

impl Place<'_> {
    fn rel(&self, p: &Path) -> PathBuf {
        if p.is_absolute() {
            p.to_path_buf()
        } else {
            self.base.join(p)
        }
    }

    /// A CSV name for a 3D polar.  Polars whose names differ only in
    /// characters a file name cannot hold get a number.
    fn stem(&mut self, polar: &foiley_aero3d::PlanePolar) -> String {
        let owner = (polar.plane.clone(), polar.name.clone());
        let stem = polar.export_stem();
        let mut name = stem.clone();
        let mut n = 2;
        // file systems may not tell upper from lower case
        while self.used.get(&name.to_lowercase()).is_some_and(|o| *o != owner) {
            name = format!("{stem}_{n}");
            n += 1;
        }
        self.used.insert(name.to_lowercase(), owner);
        name
    }
}

/// Store a 2D polar and, if the project does not have it, the foil it was
/// computed for.
fn add_polar(proj: &mut Project, foil: &Foil, mut polar: foiley_foil2d::FoilPolar) {
    if polar.foil == foil.name {
        polar.foil = proj.place_foil(foil);
    }
    proj.add_foil_polar(polar);
}

pub fn run_script(mgr: &mut JobManager, ui: &mut Ui, path: &Path) -> Result<(), String> {
    let text = std::fs::read_to_string(path).map_err(|e| format!("{}: {e}", path.display()))?;
    let sc: Script = serde_json::from_str(&text).map_err(|e| format!("{}: {e}", path.display()))?;
    let unknown = unknown_keys(&serde_json::from_str(&text).map_err(|e| format!("{}: {e}", path.display()))?);
    if !unknown.is_empty() {
        return Err(format!("{}: {}", path.display(), unknown.join("; ")));
    }
    let mut place = Place { base: path.parent().unwrap_or(Path::new(".")), outdir: None, used: HashMap::new() };
    let mut proj = match &sc.project {
        Some(p) => Project::load(&place.rel(p))?,
        None => Project::new("script"),
    };
    place.outdir = sc.output_dir.as_ref().map(|d| place.rel(d));
    if let Some(d) = &place.outdir {
        std::fs::create_dir_all(d).map_err(|e| format!("{}: {e}", d.display()))?;
    }
    let save = sc.save.as_ref().map(|s| place.rel(s));
    if let Some(s) = &save {
        preflight_output(s, false)?;
    }
    let n = sc.steps.len();
    for (k, step) in sc.steps.into_iter().enumerate() {
        note!("step {}/{n}", k + 1);
        if let Err(e) = run_step(mgr, ui, step, &mut proj, &mut place) {
            // the finished steps are kept, beside the file the whole run would have written
            if let Some(partial) = save.as_ref().filter(|_| k > 0).map(|s| s.with_extension("partial.foiley")) {
                match proj.save(&partial) {
                    Ok(()) => note!("the results of the steps before it are in {}", partial.display()),
                    Err(e) => note!("the results of the steps before it could not be saved: {e}"),
                }
            }
            return Err(if e == "cancelled" { e } else { format!("step {}/{n}: {e}", k + 1) });
        }
    }
    if let Some(s) = &save {
        proj.save(s)?;
        note!("saved {}", s.display());
    }
    Ok(())
}

fn run_step(mgr: &mut JobManager, ui: &mut Ui, step: Step, proj: &mut Project, place: &mut Place) -> Result<(), String> {
    match step {
        Step::Import(p) => note!("  imported {}", import_file(proj, &place.rel(&p))?),
        Step::Naca(c) => {
            let f = Foil::naca(&c).map_err(|e| e.to_string())?;
            note!("  added {}", f.name);
            proj.upsert_foil(f);
        }
        Step::FoilPolar { foil, settings, sweep } => {
            let f = resolve_foil(&foil, proj)?;
            if let JobOutput::FoilPolar { polar, .. } = run_job(mgr, ui, &format!("{} polar", f.name), JobKind::FoilPolar { foil: f.clone(), settings, sweep })? {
                let csv = place.outdir.as_ref().map(|d| (d.join(format!("{}.csv", polar.export_stem())), polar.to_csv()));
                add_polar(proj, &f, polar);
                if let Some((path, text)) = csv {
                    write_file(&path, text)?;
                }
            }
        }
        Step::Batch { foils, re, mach, ncrit, settings, sweep } => {
            let fs: Vec<Foil> = foils.iter().map(|s| resolve_foil(s, proj)).collect::<Result<_, _>>()?;
            let mach = if mach.is_empty() { vec![0.0] } else { mach };
            let ncrit = if ncrit.is_empty() { vec![9.0] } else { ncrit };
            let cases = make_batch_cases(&re, &mach, &ncrit);
            let wanted = fs.len() * cases.len();
            if let JobOutput::Batch(pols) = run_job(mgr, ui, "batch", JobKind::Batch { foils: fs.clone(), cases, settings, sweep })? {
                if pols.is_empty() && wanted > 0 {
                    return Err("batch: every polar failed (see the messages above)".into());
                }
                for p in pols {
                    let csv = place.outdir.as_ref().map(|d| (d.join(format!("{}.csv", p.export_stem())), p.to_csv()));
                    match fs.iter().find(|f| f.name == p.foil && p.foil_hash.is_none_or(|h| h == f.geom_hash())) {
                        Some(f) => add_polar(proj, f, p),
                        None => {
                            proj.add_foil_polar(p);
                        }
                    }
                    if let Some((path, text)) = csv {
                        write_file(&path, text)?;
                    }
                }
            }
        }
        Step::Optimize { foil, name, from_3d, mut settings } => {
            let f = resolve_foil(&foil, proj)?;
            if let Some(ref explicit) = name {
                if proj.foil(explicit).is_some() {
                    return Err(format!("optimize: foil '{explicit}' already exists in the project (choose a distinct name)"));
                }
            }
            if let Some(spec) = from_3d {
                let polar = select_3d_polar(proj, spec.polar.as_deref())?;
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
                let (chosen, regimes) = extract_3d_station_regimes(proj, polar, spec.wing, station_str.as_deref())?;
                settings.operating_points = regimes.iter().map(|sp| sp.to_default_operating_point()).collect();
                note!("  3D station: {} {} y = {:.3} m ({:.0}% span, c = {:.3} m)", polar.plane, chosen.wing_name, chosen.span_pos, chosen.span_frac * 100.0, chosen.chord);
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
                note!("  best -> foil '{}'", g.name);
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
            note!("  added plane '{}'", copy.name);
            proj.planes.push(copy);
        }
        Step::ImportFuselage { file, plane, scale } => {
            let idx = match &plane {
                Some(n) => proj.planes.iter().position(|p| &p.name == n).ok_or_else(|| format!("no plane '{n}'"))?,
                None => 0,
            };
            note!("  {}", proj.import_fuselage(&place.rel(&file), idx, scale, 3000)?);
        }
        Step::PlanePolar { plane, def, auto_polars } => {
            let pl = match &plane {
                Some(n) => proj.planes.iter().find(|p| &p.name == n).cloned().ok_or_else(|| format!("no plane '{n}'"))?,
                None => proj.planes.first().cloned().ok_or("no plane loaded")?,
            };
            for foil in proj.ensure_plane_foils(&pl, &[place.base]) {
                note!("  added foil {foil}");
            }
            let mut def = def;
            if def.name.is_empty() {
                def.name = def.auto_name();
            }
            ensure_polars(mgr, ui, proj, &pl, &def, auto_polars)?;
            let db = proj.foil_db();
            if let JobOutput::PlanePolar(pol) = run_job(mgr, ui, &format!("{} {}", pl.name, def.name), JobKind::PlanePolar { plane: pl, db, def })? {
                print!("{}", plane_polar_table(&pol));
                proj.add_plane_polar((*pol).clone());
                let stem = place.stem(&pol);
                if let Some(d) = &place.outdir {
                    write_file(&d.join(format!("{stem}.csv")), pol.to_csv())?;
                    if pol.points.iter().any(|q| !q.strips.is_empty()) {
                        write_file(&d.join(format!("{stem}_strips.csv")), strips_csv(&pol))?;
                    }
                }
            }
        }
    }
    Ok(())
}
