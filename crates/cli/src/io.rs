use crate::args::{Out, PlaneSrc};
use crate::progress_ui::Ui;
use foiley_aero3d::analysis::PolarKind;
use foiley_aero3d::{Plane, PlanePolar, PlanePolarDef};
use foiley_app::project::{atomic_write, is_device_path};
use foiley_app::{auto, JobKind, JobManager, JobOutput, Project};
use foiley_foil2d::gen::naca;
use foiley_foil2d::{Foil, FoilPolar};
use std::fmt::Write as _;
use std::path::{Path, PathBuf};

/// Whether two paths name the same file (identity or normalized path).
pub fn same_file(a: &Path, b: &Path) -> bool {
    if same_file::is_same_file(a, b).unwrap_or(false) {
        return true;
    }
    let full = |p: &Path| -> PathBuf {
        if let Ok(c) = std::fs::canonicalize(p) {
            return c;
        }
        let parent = p.parent().filter(|d| !d.as_os_str().is_empty()).unwrap_or(Path::new("."));
        match (std::fs::canonicalize(parent), p.file_name()) {
            (Ok(d), Some(n)) => d.join(n),
            _ => std::path::absolute(p).unwrap_or_else(|_| p.to_path_buf()),
        }
    };
    let (a, b) = (full(a), full(b));
    if cfg!(windows) {
        a.to_string_lossy().to_lowercase() == b.to_string_lossy().to_lowercase()
    } else {
        a == b
    }
}

/// Refuse outputs that are an input file or each other.
pub fn guard_paths(outputs: &[&Option<PathBuf>], inputs: &[&Option<PathBuf>]) -> Result<(), String> {
    let outs: Vec<&PathBuf> = outputs.iter().filter_map(|p| p.as_ref()).filter(|p| !is_device_path(p)).collect();
    for (i, o) in outs.iter().enumerate() {
        for p in inputs.iter().filter_map(|p| p.as_ref()) {
            if same_file(o, p) {
                return Err(format!("the output {} is the input file {}: it would be overwritten", o.display(), p.display()));
            }
        }
        for q in &outs[i + 1..] {
            if same_file(o, q) {
                return Err(format!("two outputs name the same file: {} and {}", o.display(), q.display()));
            }
        }
    }
    Ok(())
}

/// Refuse a `--save` that would replace an input which is not a project: a
/// project is added to, anything else would be lost.
pub fn guard_save(save: &Option<PathBuf>, inputs: &[&Option<PathBuf>]) -> Result<(), String> {
    let sources: Vec<&Option<PathBuf>> = inputs.iter().copied().filter(|p| p.as_ref().is_some_and(|p| !matches!(ext_lower(p).as_str(), "foiley" | "json"))).collect();
    guard_paths(&[save], &sources)
}

/// The project a command adds its results to: the `--save` file if it exists.
pub fn load_save(save: &Option<PathBuf>) -> Result<Option<Project>, String> {
    match save {
        Some(p) if p.exists() => Project::load(p).map(Some),
        _ => Ok(None),
    }
}

/// `text` to `path`, naming the path when it fails.
pub fn write_file(path: &Path, text: impl AsRef<[u8]>) -> Result<(), String> {
    std::fs::write(path, text).map_err(|e| format!("{}: {e}", path.display()))
}

/// The two integer indices and the value of a "wing,flap,deg" option.
pub fn parse_flap(spec: &str, usage: &str) -> Result<(usize, usize, f64), String> {
    let fields: Vec<&str> = spec.split([',', ';']).map(str::trim).collect();
    let [wing, flap, value] = fields.as_slice() else { return Err(usage.into()) };
    let index = |t: &str| t.parse::<usize>().map_err(|_| format!("{usage}: '{t}' in '{spec}' is not an index (0, 1, 2, ...)"));
    let value: f64 = value.parse().ok().filter(|v: &f64| v.is_finite()).ok_or_else(|| format!("{usage}: '{value}' in '{spec}' is not a number"))?;
    Ok((index(wing)?, index(flap)?, value))
}

/// Preflight an output file destination before starting a long computation.
pub fn preflight_output(path: &Path, allow_device: bool) -> Result<(), String> {
    if is_device_path(path) {
        return if allow_device { Ok(()) } else { Err(format!("{}: cannot write a project file to a device", path.display())) };
    }
    if path.file_name().is_none() {
        return Err(format!("{}: not a file name", path.display()));
    }
    if path.is_dir() {
        return Err(format!("{}: is a directory", path.display()));
    }
    let parent = path.parent().filter(|p| !p.as_os_str().is_empty()).unwrap_or(Path::new("."));
    if !parent.is_dir() {
        return Err(format!("{}: parent directory '{}' does not exist", path.display(), parent.display()));
    }
    Ok(())
}

/// Write a file atomically after re-checking `protected` paths.
pub fn publish(path: &Path, bytes: &[u8], protected: &[&Option<PathBuf>]) -> Result<(), String> {
    if !is_device_path(path) {
        for p in protected.iter().filter_map(|p| p.as_ref()) {
            if same_file(path, p) {
                return Err(format!("the output {} is the input file {}: it would be overwritten", path.display(), p.display()));
            }
        }
    }
    atomic_write(path, bytes)
}

/// Write text either to `path` (via `publish`) or to stdout.
pub fn emit_text(path: &Option<PathBuf>, text: &str, protected: &[&Option<PathBuf>]) -> Result<(), String> {
    match path {
        Some(p) => publish(p, text.as_bytes(), protected),
        None => {
            print!("{text}");
            Ok(())
        }
    }
}

pub fn write_out(out: &Out, text: &str, protected: &[&Option<PathBuf>]) -> Result<(), String> {
    emit_text(&out.out, text, protected)
}

/// Print a one-line summary of a foil to stderr and write it.
pub fn emit_foil(f: &Foil, out: &Option<PathBuf>, protected: &[&Option<PathBuf>]) -> Result<(), String> {
    let p = f.props();
    note!(
        "  {}: {} points, t/c {:.2}% at {:.3}, camber {:.2}% at {:.3}, LE radius {:.4}",
        f.name,
        p.points,
        p.thickness * 100.0,
        p.x_thickness,
        p.camber * 100.0,
        p.x_camber,
        p.le_radius
    );
    emit_text(out, &f.to_dat(), protected)
}

pub fn ext_lower(p: &Path) -> String {
    p.extension().map(|e| e.to_string_lossy().to_lowercase()).unwrap_or_default()
}

pub fn parse_list(s: &str) -> Result<Vec<f64>, String> {
    s.split([',', ';'])
        .map(|t| t.trim())
        .filter(|t| !t.is_empty())
        .map(|t| t.parse::<f64>().map_err(|_| format!("'{t}' is not a number")))
        .collect()
}

pub fn parse_n<const N: usize>(s: &str, err: &str) -> Result<[f64; N], String> {
    let v = parse_list(s)?;
    v.try_into().map_err(|_| err.to_string())
}

/// "a:b:s" -> (a, b, s); "x" -> (x, x, 1)
pub fn parse_range(s: &str) -> Result<(f64, f64, f64), String> {
    let v: Vec<&str> = s.split(':').collect();
    let num = |t: &str| t.trim().parse::<f64>().map_err(|_| format!("'{t}' is not a number in range '{s}'"));
    match v.len() {
        1 => Ok((num(v[0])?, num(v[0])?, 1.0)),
        3 => Ok((num(v[0])?, num(v[1])?, num(v[2])?)),
        _ => Err(format!("range '{s}' must be 'from:to:step' or a single value")),
    }
}

pub fn load_project(p: &Option<PathBuf>) -> Result<Project, String> {
    match p {
        Some(path) => Project::load(path),
        None => Ok(Project::new("cli")),
    }
}

pub fn find_plane(proj: &Project, name: Option<&str>) -> Result<Plane, String> {
    match name {
        Some(n) => proj.planes.iter().find(|p| p.name == n).cloned().ok_or_else(|| format!("no plane named '{n}'")),
        None => proj.planes.first().cloned().ok_or_else(|| "the file contains no plane".into()),
    }
}

/// Resolve a foil spec: file, NACA code or project name.
pub fn resolve_foil(spec: &str, proj: &Project) -> Result<Foil, String> {
    if let Some(f) = proj.foil(spec) {
        return Ok(f.clone());
    }
    let path = Path::new(spec);
    if path.exists() {
        return Foil::load(path).map_err(|e| e.to_string());
    }
    if let Some(r) = naca::foil_from_name(spec) {
        return r.map_err(|e| e.to_string());
    }
    let l = spec.trim();
    if l.starts_with(|c: char| c.is_ascii_digit()) {
        return Foil::naca(l).map_err(|e| format!("'{spec}' is not a file or a foil in the project, nor a NACA designation ({e})"));
    }
    Err(format!("'{spec}' is not a file, a NACA designation, or a foil in the project"))
}

pub fn csv_escape(s: &str) -> String {
    let clean = s.replace(['\r', '\n'], " ");
    if clean.contains([',', '"']) {
        format!("\"{}\"", clean.replace('"', "\"\""))
    } else {
        clean
    }
}

pub fn foil_polar_table(p: &FoilPolar) -> String {
    let mut s = format!(
        "# {} | {} | Re {} M {:.2} Ncrit {:.1} xtr {:.2}/{:.2}\n  alpha      CL        CD       CDp       Cm    Xtr_top  Xtr_bot    L/D       Re   flag\n",
        p.foil, p.name, p.re, p.mach, p.ncrit, p.xtr_top, p.xtr_bot
    );
    for q in &p.points {
        let _ = writeln!(
            s,
            "{:7.2} {:8.4} {:9.5} {:9.5} {:8.4} {:8.4} {:8.4} {:7.2} {:9} {}",
            if p.polar_type == 6 { q.flap } else { q.alpha },
            q.cl, q.cd, q.cdp, q.cm, q.xtr_top, q.xtr_bot, q.ld(), q.re,
            if q.recovered { "recovered" } else { "" }
        );
    }
    if !p.failed.is_empty() {
        let _ = writeln!(s, "# not converged: {:?}", p.failed);
    }
    if let (Some(a0), Some(cla)) = (p.alpha0(), p.cl_alpha()) {
        let _ = write!(s, "# alpha0 = {a0:.3} deg, CLa = {cla:.4} /deg");
        if let Some(m) = p.cl_max() {
            let _ = write!(s, ", CLmax = {:.4} at {:.2} deg", m.cl, m.alpha);
        }
        if let Some(m) = p.ld_max() {
            let _ = write!(s, ", L/Dmax = {:.1} at {:.2} deg", m.ld(), m.alpha);
        }
        s.push('\n');
    }
    s
}

pub fn plane_polar_table(p: &PlanePolar) -> String {
    let (s, b, c) = p.ref_dims;
    let control = if p.def.as_ref().is_some_and(|d| d.kind == PolarKind::TrimmedGlide) { " Elev deg" } else { "    ctrl" };
    let mut t = format!(
        "# {} | {} | Sref {s:.4} m2, bref {b:.3} m, cref {c:.4} m, {} unknowns\n  alpha   beta      V{control}       CL        CD      CDi      CDv        Cm        Cn    L/D     Vz\n",
        p.plane, p.name, p.unknowns
    );
    for o in &p.points {
        let _ = writeln!(
            t,
            "{:7.2} {:6.2} {:6.2} {:7.3} {:8.4} {:9.5} {:8.5} {:8.5} {:9.5} {:>9} {:6.2} {:6.3}",
            o.alpha, o.beta, o.velocity, o.elevator_deg.unwrap_or(o.ctrl), o.cl, o.cd, o.cdi, o.cdv, o.cm,
            o.cn.map(|v| format!("{v:.5}")).unwrap_or_else(|| "-".into()),
            o.ld(), o.vz()
        );
    }
    if let Some((sink, glide)) = p.trimmed_glide_extrema() {
        let _ = writeln!(t, "# minimum sampled sink {:.3} m/s at {:.2} m/s | best sampled L/D {:.2} at {:.2} m/s", sink.vz(), sink.velocity, glide.ld(), glide.velocity);
    }
    for o in &p.points {
        if let Some(s) = &o.stability {
            let _ = writeln!(
                t,
                "# ctrl {:.3}: trim alpha {:.3} deg, V {:.3} m/s | static margin {:.1}% | x_NP {:.4} m | Cma {:.3} Cmq {:.2} Clp {:.3} Cnb {:.4}",
                o.ctrl, s.alpha, s.u0, s.static_margin * 100.0, s.x_np, s.nondim.cma, s.nondim.cmq, s.nondim.clp, s.nondim.cnb
            );
            if let Some(c) = &s.control {
                let _ = writeln!(t, "#   control derivatives per unit: X {:+.4} Y {:+.4} Z {:+.4} N | L {:+.4} M {:+.4} N {:+.4} N.m", c[0], c[1], c[2], c[3], c[4], c[5]);
            }
            for m in &s.modes {
                let _ = writeln!(
                    t,
                    "#   {:16} lambda = {:+9.4} {:+9.4}i  f = {:7.4} Hz  zeta = {:+.3}  {} {:.2} s",
                    m.name, m.eigenvalue.re, m.eigenvalue.im, m.freq_hz, m.damping,
                    if m.stable { "t_half" } else { "t_double" },
                    m.t_half_or_double
                );
            }
        }
    }
    let mut warns: Vec<&String> = p.points.iter().flat_map(|o| o.warnings.iter()).collect();
    warns.sort();
    warns.dedup();
    for w in warns {
        let _ = writeln!(t, "# warning: {w}");
    }
    for f in &p.failed {
        let _ = writeln!(t, "# failed: {f}");
    }
    t
}

pub fn strips_csv(p: &PlanePolar) -> String {
    let mut s = String::from("alpha,V,ctrl,wing,span_pos,chord,Cl,Cdi,Cdv,ai_deg,Re,Xtr_top,Xtr_bot,gamma,lift_per_span,bending,out_of_polar,envelope\n");
    for o in &p.points {
        for r in &o.strips {
            let _ = writeln!(
                s,
                "{:.3},{:.3},{:.3},{},{:.5},{:.5},{:.5},{:.6},{:.6},{:.4},{:.0},{:.4},{:.4},{:.5},{:.4},{:.4},{},{}",
                o.alpha, o.velocity, o.ctrl, r.wing, r.span_pos, r.chord, r.cl, r.cdi, r.cdv, r.ai, r.re,
                r.xtr_top, r.xtr_bot, r.gamma, r.lift_per_span, r.bending, r.out_of_polar,
                foiley_aero3d::foildb::Envelope::from_u8(r.envelope).label()
            );
        }
    }
    s
}

/// Import a file into a project, printing conversion reports for interchange formats.
pub fn import_file(p: &mut Project, file: &Path) -> Result<String, String> {
    if foiley_app::interchange::is_interchange(file) {
        let r = foiley_app::interchange::import_into(p, file)?;
        note!("{}", r.text().trim_end());
        Ok(format!("{} ({} mapped, {} approximated, {} skipped)", r.source, r.mapped.len(), r.approximated.len(), r.skipped.len()))
    } else {
        p.import(file)
    }
}

/// Load a plane (xml or project) and the foils it needs.
pub fn load_plane(src: &PlaneSrc) -> Result<(Project, Plane), String> {
    let ext = ext_lower(&src.plane);
    let mut proj = if ext == "foiley" || ext == "json" { Project::load(&src.plane)? } else { Project::new("cli") };
    match ext.as_str() {
        "foiley" | "json" => {}
        "xml" => note!("  imported {}", proj.import(&src.plane)?),
        "xfl" | "fl5" | "avl" => note!("  imported {}", import_file(&mut proj, &src.plane)?),
        _ => return Err(format!("{}: a plane comes from an .xml, .foiley, .xfl, .fl5 or .avl file", src.plane.display())),
    }
    let plane = find_plane(&proj, src.name.as_deref())?;
    let dirs: Vec<&Path> = src.foils.iter().map(PathBuf::as_path).collect();
    proj.ensure_plane_foils(&plane, &dirs);
    for name in plane.foil_names() {
        if proj.foil(&name).is_none() {
            return Err(format!("foil '{name}' used by the plane was not found (give --foils DIR with {name}.dat)"));
        }
    }
    Ok((proj, plane))
}

pub fn run_job(mgr: &mut JobManager, ui: &mut Ui, title: &str, kind: JobKind) -> Result<JobOutput, String> {
    let job = mgr.submit(title, kind);
    ui.wait(mgr, &job)?;
    job.take_output().ok_or_else(|| "job produced no output".into())
}

pub fn ensure_polars(mgr: &mut JobManager, ui: &mut Ui, proj: &mut Project, plane: &Plane, def: &PlanePolarDef, count: usize) -> Result<(), String> {
    if !def.viscous || count == 0 {
        return Ok(());
    }
    let db = proj.foil_db();
    let job = if def.kind == PolarKind::TrimmedGlide {
        JobKind::PrepareAutoPolars { plane: plane.clone(), foils: proj.foils.clone(), db: std::sync::Arc::new(db), def: def.clone(), count, defaults: Default::default() }
    } else {
        let plan = auto::plan(plane, &proj.foils, &db, def, count)?;
        if plan.is_empty() {
            return Ok(());
        }
        note!("  computing {}", plan.describe());
        JobKind::AutoPolars { batches: plan.batches }
    };
    if let JobOutput::Batch(pols) = run_job(mgr, ui, "2D polar mesh", job)? {
        for p in pols {
            proj.add_foil_polar(p);
        }
    }
    Ok(())
}

/// `foil polar --details DIR`: one file per polar point, named by alpha.
pub fn write_point_details(dir: &Path, polar: &FoilPolar, details: &[foiley_foil2d::analysis::PointDetail]) -> Result<usize, String> {
    let files = polar
        .points
        .iter()
        .map(|p| details.iter().rfind(|d| d.point == *p).map(|d| (format!("point_a{:+07.2}.json", p.alpha), d)).ok_or_else(|| format!("no distributions kept for the point at alpha {}", p.alpha)))
        .collect::<Result<Vec<_>, String>>()?;
    let mut names: Vec<&str> = files.iter().map(|(n, _)| n.as_str()).collect();
    names.sort_unstable();
    if let Some(w) = names.windows(2).find(|w| w[0] == w[1]) {
        return Err(format!("two polar points would both be written to {} (--details names files by alpha to 0.01 degree)", w[0]));
    }
    std::fs::create_dir_all(dir).map_err(|e| format!("{}: {e}", dir.display()))?;
    for (name, d) in &files {
        let path = dir.join(name);
        std::fs::write(&path, serde_json::to_string_pretty(d).unwrap()).map_err(|e| format!("{}: {e}", path.display()))?;
    }
    Ok(files.len())
}
