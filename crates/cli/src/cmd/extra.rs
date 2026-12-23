use crate::io::{ext_lower, guard_save, import_file, preflight_output};
use foiley_app::Project;
use foiley_foil2d::{AnalysisSettings, Foil, Sweep};
use std::path::PathBuf;

pub fn run_avl(file: Option<PathBuf>, mass: Option<PathBuf>, run: Option<PathBuf>, exec: bool, json: bool) -> Result<(), String> {
    let mut sess = foiley_aero3d::avl::AvlSession::default();
    if let Some(ref f) = file {
        // .avl files keep all that Foiley's own planes cannot hold; anything
        // else goes through the project
        if !matches!(ext_lower(f).as_str(), "avl" | "txt" | "dat" | "") {
            let proj = if matches!(ext_lower(f).as_str(), "foiley" | "json") {
                Project::load(f)?
            } else {
                let mut p = Project::new("avl");
                import_file(&mut p, f)?;
                // a plane file names its foils; look for them beside it
                if let Some(plane) = p.planes.first().cloned() {
                    let dirs: Vec<&std::path::Path> = f.parent().into_iter().collect();
                    p.ensure_plane_foils(&plane, &dirs);
                    for name in plane.foil_names() {
                        if p.foil(&name).is_none() {
                            return Err(format!("foil '{name}' used by the plane was not found beside {}", f.display()));
                        }
                    }
                }
                p
            };
            let plane = proj.planes.first().ok_or("the file contains no planes")?;
            let db = proj.foil_db();
            sess.set_aircraft(foiley_aero3d::avl::plane_to_avl(plane, &db, 0.0, None));
            sess.mass = Some(foiley_aero3d::avl::plane_to_mass(plane, &db, 1.225));
            sess.apply_mass_to_cases();
        } else {
            sess.load_avl_file(f)?;
        }
    }
    if let Some(ref m) = mass {
        sess.load_mass_file(m)?;
    }
    if let Some(ref r) = run {
        sess.load_run_file(r)?;
    }
    for note in sess.notes.drain(..) {
        note!("  ** {note}");
    }
    if !exec {
        let (stdin, stdout) = (std::io::stdin(), std::io::stdout());
        return sess.run_stream(stdin.lock(), stdout.lock());
    }
    if sess.aircraft.is_none() {
        return Err("AVL --exec requires an input file".into());
    }
    sess.ensure_derivs()?;
    let case = &sess.cases[sess.cur_case];
    if case.inertia.is_some_and(|i| i.mass > 0.0) {
        if case.velocity > 0.0 {
            sess.ensure_dynamics()?;
        } else {
            note!("  no flight modes: the airspeed is not known; give it in a --run file (\"velocity = 15\")");
        }
    }
    let (Some(sys), Some(sol), Some(derivs)) = (&sess.system, &sess.last_sol, &sess.last_derivs) else {
        return Err("AVL --exec produced no solution".into());
    };
    let dyn_sys = &sess.last_dyn;
    if json {
        println!("{}", serde_json::to_string_pretty(&serde_json::json!({ "solution": sol, "derivatives": derivs, "dynamics": dyn_sys })).unwrap());
    } else {
        print!("{}", foiley_aero3d::avl::output::format_ft(sys, sol));
        print!("{}", foiley_aero3d::avl::output::format_st(derivs));
        if !sol.hinge_moments.is_empty() {
            print!("{}", foiley_aero3d::avl::output::format_hm(sol));
        }
        print!("{}", foiley_aero3d::avl::output::format_vm(sol));
        if let Some(d) = dyn_sys {
            print!("{}", foiley_aero3d::avl::output::format_eig(d));
        }
    }
    Ok(())
}

pub fn run_project(file: PathBuf, save: Option<PathBuf>) -> Result<(), String> {
    guard_save(&save, &[&Some(file.clone())])?;
    if let Some(out) = &save {
        preflight_output(out, false)?;
    }
    let p = if matches!(ext_lower(&file).as_str(), "foiley" | "json") {
        Project::load(&file)?
    } else {
        let mut p = Project::new(&file.file_stem().map(|s| s.to_string_lossy().to_string()).unwrap_or_default());
        let msg = import_file(&mut p, &file)?;
        note!("  imported {msg}");
        p
    };
    if let Some(out) = &save {
        p.save(out)?;
        note!("  saved {}", out.display());
    }
    println!("project '{}'", p.name);
    println!("  foils ({}): {}", p.foils.len(), p.foils.iter().map(|f| f.name.as_str()).collect::<Vec<_>>().join(", "));
    println!("  2D polars: {}", p.foil_polars.len());
    for f in &p.foils {
        let n = p.foil_polars.iter().filter(|q| q.foil == f.name).count();
        if n > 0 {
            println!("    {}: {n} polars", f.name);
        }
    }
    println!("  planes ({}): {}", p.planes.len(), p.planes.iter().map(|f| f.name.as_str()).collect::<Vec<_>>().join(", "));
    for q in &p.plane_polars {
        println!("    {} / {}: {} points", q.plane, q.name, q.points.len());
    }
    Ok(())
}

#[allow(clippy::too_many_arguments)]
pub fn run_prop(blades: usize, radius: f64, velocity: f64, rpm: f64, thrust: f64, kv: Option<f64>, voltage: f64, throttle: f64, json: bool) -> Result<(), String> {
    let spec = foiley_prop::QmilSpec {
        name: format!("QMIL {blades}b R={radius:.3}m"),
        blades,
        radius,
        hub_radius: 0.15 * radius,
        velocity,
        rpm,
        thrust_target: Some(thrust),
        power_target: None,
        design_cl: 0.55,
        rho: 1.225,
        nu: 1.5e-5,
        n_stations: 24,
        polar: foiley_prop::BladeSectionPolar::default(),
    };
    let rotor = foiley_prop::qmil_design(&spec)?;
    let res = if let Some(kv_v) = kv {
        let motor = foiley_prop::MotorModel { kv_rpm_per_v: kv_v, voltage, ..Default::default() };
        foiley_prop::qprop_coupled(&rotor, &motor, velocity, throttle, 1.225, 1.5e-5, 340.3)
    } else {
        foiley_prop::qprop_at_rpm(&rotor, velocity, rpm, 1.225, 1.5e-5, 340.3)
    };
    let spl_db = foiley_prop::xrotor_tonal_spl_db(&rotor, &res, 10.0, 90.0, 340.3);
    if json {
        println!("{}", serde_json::to_string_pretty(&serde_json::json!({ "rotor": rotor, "result": res, "spl_10m_db": spl_db })).unwrap());
    } else {
        println!("Propeller: {} ({} blades, R={:.4} m)", rotor.name, rotor.blades, rotor.radius);
        println!("  V={:.2} m/s  RPM={:.0}  J={:.3}  T={:.3} N  Q={:.4} N.m", res.velocity, res.rpm, res.advance_ratio_j, res.thrust, res.torque);
        println!("  P_shaft={:.2} W  P_elec={:.2} W  I={:.2} A  eta_prop={:.1}%  eta_tot={:.1}%  SPL@10m={:.1} dB", res.shaft_power, res.elec_power, res.current_amp, res.prop_eff * 100.0, res.total_eff * 100.0, spl_db);
    }
    Ok(())
}

/// The foil, settings and angle of a `foil_point` request: absent keys have
/// defaults; a wrong type or an unknown key is an error, not a default.
fn point_request(req: &serde_json::Value) -> Result<(String, AnalysisSettings, f64), String> {
    const KEYS: [&str; 6] = ["op", "id", "foil", "re", "alpha", "mach"];
    if let Some(key) = req.as_object().into_iter().flat_map(|o| o.keys()).find(|key| !KEYS.contains(&key.as_str())) {
        return Err(format!("unknown key '{key}' (foil_point takes foil, re, alpha and mach)"));
    }
    let number = |key: &str, default: f64| match req.get(key) {
        None => Ok(default),
        Some(v) => v.as_f64().ok_or_else(|| format!("'{key}' must be a number, not {v}")),
    };
    let foil = match req.get("foil") {
        None => "NACA 2412",
        Some(v) => v.as_str().ok_or_else(|| format!("'foil' must be a string, not {v}"))?,
    };
    let settings = AnalysisSettings { re: number("re", 5e5)?, mach: number("mach", 0.0)?, ..Default::default() };
    Ok((foil.to_owned(), settings, number("alpha", 0.0)?))
}

pub fn run_serve() -> Result<(), String> {
    use std::io::{BufRead, Write};
    let (stdin, stdout) = (std::io::stdin(), std::io::stdout());
    let mut out = stdout.lock();
    let mut prepared_cache: std::collections::HashMap<String, (Foil, foiley_foil2d::analysis::PreparedFoil)> = std::collections::HashMap::new();
    for line in stdin.lock().lines() {
        let Ok(raw) = line else { break };
        let trimmed = raw.trim();
        if trimmed.is_empty() {
            continue;
        }
        let req: serde_json::Value = match serde_json::from_str(trimmed) {
            Ok(v) => v,
            Err(e) => {
                let _ = writeln!(out, "{}", serde_json::json!({ "ok": false, "error": e.to_string() }));
                let _ = out.flush();
                continue;
            }
        };
        let op = req["op"].as_str().unwrap_or("");
        let resp = match op {
            "ping" => serde_json::json!({ "ok": true, "pong": true }),
            "quit" => {
                let _ = writeln!(out, "{}", serde_json::json!({ "ok": true }));
                let _ = out.flush();
                break;
            }
            "foil_point" => {
                let (name, st, alpha) = match point_request(&req) {
                    Ok(point) => point,
                    Err(e) => {
                        let _ = writeln!(out, "{}", serde_json::json!({ "ok": false, "error": e }));
                        let _ = out.flush();
                        continue;
                    }
                };
                let entry = if let Some(pair) = prepared_cache.get(&name) {
                    Ok(pair.clone())
                } else {
                    Foil::naca(&name).and_then(|f| {
                        let pf = foiley_foil2d::analysis::PreparedFoil::new(&f, &st.paneling, st.wake_length)?;
                        prepared_cache.insert(name.clone(), (f.clone(), pf.clone()));
                        Ok((f, pf))
                    })
                };
                match entry {
                    Ok((f, pf)) => match foiley_foil2d::analysis::analyze_with_prepared(&f, &pf, &st, &Sweep::Alpha { from: alpha, to: alpha, step: 1.0 }, &foiley_core::Progress::none()) {
                        Ok((pol, _)) => serde_json::json!({ "ok": true, "point": pol.points.first() }),
                        Err(e) => serde_json::json!({ "ok": false, "error": e.to_string() }),
                    },
                    Err(e) => serde_json::json!({ "ok": false, "error": e.to_string() }),
                }
            }
            _ => serde_json::json!({ "ok": false, "error": format!("unknown op '{op}'") }),
        };
        let _ = writeln!(out, "{resp}");
        let _ = out.flush();
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::point_request;
    use serde_json::json;

    #[test]
    fn serve_reports_wrong_types_and_unknown_keys() {
        assert!(point_request(&json!({"op": "foil_point", "alpha": 2})).is_ok());
        for bad in [json!({"alpha": "5"}), json!({"Re": 3e5}), json!({"foil": 2412})] {
            assert!(point_request(&bad).is_err(), "{bad}");
        }
    }
}
