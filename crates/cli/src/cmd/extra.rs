use crate::io::{ext_lower, import_file};
use foiley_app::Project;
use foiley_foil2d::{AnalysisSettings, Foil, Sweep};
use std::path::PathBuf;

pub fn run_avl(file: Option<PathBuf>, mass: Option<PathBuf>, run: Option<PathBuf>, exec: bool, json: bool) -> Result<(), String> {
    let mut sess = foiley_aero3d::avl::AvlSession::default();
    if let Some(ref f) = file {
        if matches!(ext_lower(f).as_str(), "foiley" | "json") {
            let proj = Project::load(f)?;
            let plane = proj.planes.first().ok_or("project contains no planes")?;
            let db = proj.foil_db();
            sess.aircraft = Some(foiley_aero3d::avl::plane_to_avl(plane, &db, 0.0, None));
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
    if !exec {
        let (stdin, stdout) = (std::io::stdin(), std::io::stdout());
        return sess.run_stream(stdin.lock(), stdout.lock());
    }
    let ac = sess.aircraft.as_ref().ok_or("AVL --exec requires an input file")?;
    let case = &sess.cases[sess.cur_case];
    let lat = foiley_aero3d::avl::AvlLattice::build(ac, Some(case.mach))?;
    let sys = foiley_aero3d::avl::AvlSystem::build(lat, &foiley_core::Progress::none())?;
    let (st, sol) = foiley_aero3d::avl::solve_run_case(&sys, case)?;
    let derivs = foiley_aero3d::avl::compute_derivatives(&sys, &st);
    let dyn_sys = case
        .inertia
        .or_else(|| sess.mass.as_ref().map(|m| m.lumped()))
        .and_then(|lm| if lm.mass > 0.0 { foiley_aero3d::avl::build_dynamics(&sys, case, lm, &sol, &derivs).ok() } else { None });
    if json {
        println!("{}", serde_json::to_string_pretty(&serde_json::json!({ "solution": sol, "derivatives": derivs, "dynamics": dyn_sys })).unwrap());
    } else {
        print!("{}", foiley_aero3d::avl::output::format_ft(&sys, &sol));
        print!("{}", foiley_aero3d::avl::output::format_st(&derivs));
        if !sol.hinge_moments.is_empty() {
            print!("{}", foiley_aero3d::avl::output::format_hm(&sol));
        }
        print!("{}", foiley_aero3d::avl::output::format_vm(&sol));
        if let Some(ref d) = dyn_sys {
            print!("{}", foiley_aero3d::avl::output::format_eig(d));
        }
    }
    Ok(())
}

pub fn run_project(file: PathBuf, save: Option<PathBuf>) -> Result<(), String> {
    let p = if matches!(ext_lower(&file).as_str(), "foiley" | "json") {
        Project::load(&file)?
    } else {
        let mut p = Project::new(&file.file_stem().map(|s| s.to_string_lossy().to_string()).unwrap_or_default());
        let msg = import_file(&mut p, &file)?;
        eprintln!("  imported {msg}");
        p
    };
    if let Some(out) = &save {
        p.save(out)?;
        eprintln!("  saved {}", out.display());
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
                let name = req["foil"].as_str().unwrap_or("NACA 2412");
                let re = req["re"].as_f64().unwrap_or(5e5);
                let alpha = req["alpha"].as_f64().unwrap_or(0.0);
                let mach = req["mach"].as_f64().unwrap_or(0.0);
                let st = AnalysisSettings { re, mach, ..Default::default() };
                let entry = if let Some(pair) = prepared_cache.get(name) {
                    Ok(pair.clone())
                } else {
                    Foil::naca(name).and_then(|f| {
                        let pf = foiley_foil2d::analysis::PreparedFoil::new(&f, &st.paneling, st.wake_length)?;
                        prepared_cache.insert(name.to_string(), (f.clone(), pf.clone()));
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
