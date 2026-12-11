//! Physics validation of the 3D solvers against theory and consistency
//! checks.  Run with `cargo test --release -p foiley-plane`.

use foiley_core::{Progress, Spacing, Vec3};
use foiley_foil2d::{analyze, AnalysisSettings, Foil, Sweep};
use foiley_aero3d::analysis::*;
use foiley_aero3d::geom::*;
use foiley_aero3d::FoilDb;
use std::sync::OnceLock;

fn rect(foil: &str, ar: f64, nx: usize, ny: usize) -> Plane {
    let mut a = WingSection::new(0.0, 1.0, 0.0, foil);
    a.nx = nx;
    a.ny = ny;
    a.ydist = Spacing::Uniform;
    let b = WingSection::new(ar / 2.0, 1.0, 0.0, foil);
    Plane { name: "rect".into(), description: String::new(), wings: vec![Wing::new("w", WingKind::Main, vec![a, b])], fuses: vec![], point_masses: vec![] }
}

/// Foils with polar meshes (computed once with the 2D engine).
fn db() -> &'static FoilDb {
    static DB: OnceLock<FoilDb> = OnceLock::new();
    DB.get_or_init(|| {
        let mut db = FoilDb::new();
        let mut thin = Foil::naca("0012").unwrap().scaled_tc(0.01, 1.0).unwrap();
        thin.name = "thin".into();
        db.add_foil(&thin);
        for code in ["2412", "0009", "0012"] {
            let f = Foil::naca(code).unwrap();
            db.add_foil(&f);
            for re in [6e4, 1.2e5, 2.5e5, 5e5, 1e6] {
                let st = AnalysisSettings { re, ..Default::default() };
                let (p, _) = analyze(&f, &st, &Sweep::Alpha { from: -8.0, to: 14.0, step: 0.5 }, &Progress::none()).unwrap();
                db.add_polar(&p);
            }
        }
        db
    })
}

fn run(p: &Plane, def: &PlanePolarDef) -> PlanePolar {
    run_polar(p, db(), def, &Progress::none(), &|_| {}).unwrap()
}

fn inviscid(method: Method, alpha: f64) -> PlanePolarDef {
    PlanePolarDef { method, viscous: false, reference: RefDims::Planform, range: Range { from: alpha, to: alpha, step: 1.0 }, ..Default::default() }
}

#[test]
fn vlm_rectangular_wing_matches_lifting_surface_theory() {
    let p = rect("thin", 8.0, 8, 40);
    for m in [Method::Vlm1, Method::Vlm2] {
        let r = run(&p, &inviscid(m, 5.0));
        let o = &r.points[0];
        let cla = o.cl / 5f64.to_radians().sin();
        // lifting-surface value for AR 8 rectangular ~4.6/rad (Helmbold 4.9 is an upper bound)
        assert!((4.5..4.75).contains(&cla), "{m:?} CLa = {cla}");
        // rectangular wing span efficiency ~0.97-0.99
        assert!((0.95..1.0).contains(&o.efficiency), "{m:?} e = {}", o.efficiency);
        assert!(o.cy.unwrap().abs() < 1e-9 && o.cn.unwrap().abs() < 1e-9, "symmetric flight must have no side force / yaw");
    }
}

#[test]
fn panel_method_thickness_effect_and_consistency() {
    let pv = run(&rect("thin", 8.0, 8, 20), &inviscid(Method::Vlm2, 5.0));
    let pp = run(&rect("NACA 0012", 8.0, 16, 20), &inviscid(Method::PanelP1, 5.0));
    let (cv, cp) = (pv.points[0].cl, pp.points[0].cl);
    // a 12% thick wing lifts a few percent more than a flat plate in potential flow
    assert!(cp > cv && cp < 1.10 * cv, "panel {cp} vs VLM {cv}");
    let r0 = run(&rect("NACA 0012", 8.0, 12, 12), &inviscid(Method::PanelP1, 0.0));
    assert!(r0.points[0].cl.abs() < 1e-6, "symmetric section at 0 deg must have no lift");
}

#[test]
fn ground_effect_reduces_induced_drag() {
    let p = rect("thin", 8.0, 6, 20);
    let free = run(&p, &inviscid(Method::Vlm2, 4.0)).points[0].clone();
    let mut d = inviscid(Method::Vlm2, 4.0);
    d.ground_height = Some(0.3);
    let ge = run(&p, &d).points[0].clone();
    assert!(ge.cdi < 0.8 * free.cdi, "CDi free {} vs ground {}", free.cdi, ge.cdi);
    assert!(ge.cl > free.cl, "ground effect should increase lift");
}

#[test]
fn dihedral_gives_stable_roll_due_to_sideslip() {
    let mut p = rect("thin", 8.0, 4, 12);
    p.wings[0].sections[0].dihedral = 6.0;
    let mut d = inviscid(Method::Vlm2, 4.0);
    d.kind = PolarKind::Sideslip;
    d.alpha = 4.0;
    d.range = Range { from: -5.0, to: 5.0, step: 5.0 };
    let r = run(&p, &d);
    let (m, z, pl) = (&r.points[0], &r.points[1], &r.points[2]);
    assert!(z.cr.unwrap().abs() < 1e-9 && z.cy.unwrap().abs() < 1e-9);
    // antisymmetric response
    assert!((m.cr.unwrap() + pl.cr.unwrap()).abs() < 1e-6 * (1.0 + m.cr.unwrap().abs()));
    assert!(m.cr.unwrap() != 0.0 && m.cy.unwrap() != 0.0);
}

#[test]
fn default_plane_viscous_t1_t2_t3() {
    let p = Plane::default_plane("NACA 2412", "NACA 0009");
    let mut d = PlanePolarDef { range: Range { from: -2.0, to: 8.0, step: 2.0 }, ..Default::default() };
    let r = run(&p, &d);
    assert_eq!(r.points.len(), 6, "failed: {:?}", r.failed);
    for o in &r.points {
        assert!(o.cdv > 0.004 && o.cdv < 0.05, "CDv {}", o.cdv);
        assert!(o.cd > o.cdi);
    }
    // Cm decreasing with alpha (statically stable default plane)
    assert!(r.points.last().unwrap().cm < r.points[0].cm);
    let ld = r.points.iter().map(|o| o.ld()).fold(0.0, f64::max);
    assert!((10.0..40.0).contains(&ld), "L/D max {ld}");
    // T2: lift = weight
    d.kind = PolarKind::FixedLift;
    let r2 = run(&p, &d);
    let w = r2.points[0].mass * G;
    for o in &r2.points {
        if o.cl > 0.05 {
            assert!((o.lift - w).abs() / w < 1e-6, "lift {} weight {}", o.lift, w);
        }
    }
    // T3: aerodynamic force = weight
    d.kind = PolarKind::Glide;
    let r3 = run(&p, &d);
    for o in &r3.points {
        let ca = (o.cl * o.cl + o.cd * o.cd).sqrt();
        let fa = 0.5 * 1.225 * o.velocity * o.velocity * r3.ref_dims.0 * ca;
        assert!((fa - w).abs() / w < 0.01, "aero force {fa} vs weight {w}");
        assert!(o.vz() > 0.0 && o.vz() < 2.0);
    }
}

#[test]
fn stability_polar_trims_and_finds_modes() {
    let p = Plane::default_plane("NACA 2412", "NACA 0009");
    let d = PlanePolarDef { kind: PolarKind::Stability, range: Range { from: 0.0, to: 0.0, step: 1.0 }, ..Default::default() };
    let r = run(&p, &d);
    assert_eq!(r.points.len(), 1, "{:?}", r.failed);
    let o = &r.points[0];
    assert!(o.cm.abs() < 0.01, "trimmed Cm {} (viscous moment only)", o.cm);
    let s = o.stability.as_ref().expect("stability result");
    assert!(s.static_margin > 0.02 && s.static_margin < 0.6, "static margin {}", s.static_margin);
    assert!(s.nondim.cma < 0.0 && s.nondim.cmq < 0.0 && s.nondim.clp < 0.0 && s.nondim.cnb > 0.0, "{:?}", s.nondim);
    let names: Vec<&str> = s.modes.iter().map(|m| m.name.as_str()).collect();
    for want in ["Short period", "Phugoid", "Dutch roll", "Roll damping", "Spiral"] {
        assert!(names.iter().any(|n| n.starts_with(want)), "missing {want}: {names:?}");
    }
    let sp = s.modes.iter().find(|m| m.name == "Short period").unwrap();
    assert!(sp.stable && sp.damping > 0.3, "short period {:?}", sp);
    let ph = s.modes.iter().find(|m| m.name == "Phugoid").unwrap();
    assert!(ph.freq_hz < sp.freq_hz && ph.freq_hz > 0.02);
    let roll = s.modes.iter().find(|m| m.name == "Roll damping").unwrap();
    assert!(roll.stable);
    // phugoid frequency vs the quasi-steady (short-period residualised)
    // approximation w^2 = -g Zu / (m u0 + Zq - Zw Mq / Mw)
    let d = &s.dim;
    let m = o.mass;
    let w2 = -G * d.zu / (m * s.u0 + d.zq - d.zw * d.mq / d.mw);
    let w_ph = ph.eigenvalue.abs();
    assert!((w_ph / w2.sqrt() - 1.0).abs() < 0.15, "phugoid {w_ph} rad/s vs approximation {}", w2.sqrt());
    assert!((d.zu + 2.0 * m * G / s.u0).abs() < 0.02 * d.zu.abs(), "Zu = -2mg/u0");
    let resp = foiley_aero3d::stability::time_response(&s.a_long, [1.0, 0.0, 0.0, 0.0], 5.0, 0.01);
    assert!(resp.len() > 400);
}

#[test]
fn control_polar_flap_changes_moment() {
    let mut p = Plane::default_plane("NACA 2412", "NACA 0009");
    // make the elevator foil a control surface
    let mut ff = Foil::naca("0009").unwrap();
    ff.name = "elev".into();
    ff.hinge = Some((0.7, 0.5));
    let mut dbx = db().clone();
    dbx.add_foil(&ff);
    for s in &mut p.wings[1].sections {
        s.foil_left = "elev".into();
        s.foil_right = "elev".into();
    }
    let d = PlanePolarDef {
        kind: PolarKind::Control,
        viscous: false,
        alpha: 2.0,
        range: Range { from: 0.0, to: 1.0, step: 1.0 },
        ranges: vec![ControlRange { target: ControlTarget::Flap { wing: 1, index: 0 }, min: 0.0, max: 10.0 }, ControlRange { target: ControlTarget::Flap { wing: 1, index: 1 }, min: 0.0, max: 10.0 }],
        ..Default::default()
    };
    let r = run_polar(&p, &dbx, &d, &Progress::none(), &|_| {}).unwrap();
    assert_eq!(r.points.len(), 2);
    // elevator TE down -> more tail lift -> nose-down moment
    assert!(r.points[1].cm < r.points[0].cm - 0.02, "{} -> {}", r.points[0].cm, r.points[1].cm);
    let _ = Vec3::ZERO;
}

#[test]
fn panel_method_with_fuselage_runs() {
    let mut p = Plane::default_plane("NACA 2412", "NACA 0009");
    p.fuses.push(Fuse::default_pod());
    for w in &mut p.wings {
        for s in &mut w.sections {
            s.ny = s.ny.min(8);
            s.nx = s.nx.min(8);
        }
    }
    let d = PlanePolarDef { method: Method::PanelP1, range: Range { from: 0.0, to: 4.0, step: 4.0 }, ..Default::default() };
    let r = run(&p, &d);
    assert_eq!(r.points.len(), 2, "{:?}", r.failed);
    assert!(r.points[1].cl > r.points[0].cl + 0.2);
    assert!(r.points.iter().all(|o| o.cp.iter().all(|c| c.is_finite())));
}

/// flow5 example CAD files (GPL-3.0, copied from flow5's API_examples)
const CAD_DIR: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/../../tests/data/cad");

#[test]
fn nurbs_fuselage_and_cad_imports() {
    // NURBS body converted from the elliptic pod meshes and analyses
    let mut p = Plane::default_plane("NACA 2412", "NACA 0009");
    let mut f = Fuse::default_pod();
    f.nurbs = f.to_nurbs();
    let a_ell = Fuse::default_pod().wetted_area();
    let a_nrb = f.wetted_area();
    assert!((a_nrb / a_ell - 1.0).abs() < 0.15, "NURBS area {a_nrb} vs elliptic {a_ell}");
    p.fuses.push(f);
    for w in &mut p.wings {
        for s in &mut w.sections {
            s.nx = s.nx.min(8);
            s.ny = s.ny.min(8);
        }
    }
    let r = run(&p, &PlanePolarDef { method: Method::PanelP1, viscous: false, range: Range { from: 2.0, to: 2.0, step: 1.0 }, ..Default::default() });
    assert_eq!(r.points.len(), 1);
    // CAD fuselage (flow5 example file; its STEP twin is checked against it
    // by the foiley-import companion's tests)
    let stl = std::path::Path::new(CAD_DIR).join("pw5_fuse.stl");
    {
        let t1 = foiley_aero3d::cad::read_stl(&std::fs::read(&stl).unwrap()).unwrap();
        let (a, _) = (foiley_aero3d::cad::bbox(&t1), ());
        println!("STL {} tris, length {}", t1.len(), (a.1 - a.0).x);
        let fz = Fuse::from_triangles("stl", t1, 1.0);
        let vol: f64 = fz.triangles.iter().map(|t| t[0].dot(t[1].cross(t[2]))).sum::<f64>() / 6.0;
        assert!(vol > 0.0, "outward orientation");
        assert!(fz.section_at(fz.position.x + 0.5 * fz.length()).is_some());
    }
}

#[test]
fn free_wake_close_to_rigid_and_rolls_down() {
    let p = rect("thin", 8.0, 4, 16);
    let rigid = run(&p, &inviscid(Method::Vlm2, 6.0)).points[0].clone();
    let mut d = inviscid(Method::Vlm2, 6.0);
    d.free_wake = 4;
    let free = run(&p, &d).points[0].clone();
    assert!((free.cl / rigid.cl - 1.0).abs() < 0.05, "free {} rigid {}", free.cl, rigid.cl);
    assert!(!free.wake.is_empty());
    // wake trails downward relative to the freestream direction behind a lifting wing
    let mid = &free.wake[free.wake.len() / 2];
    let (a, b) = (mid[0], mid[mid.len() / 3]);
    let dz = (b[2] - a[2]) as f64 - ((b[0] - a[0]) as f64) * 6f64.to_radians().tan();
    assert!(dz < 0.0, "downwash should deflect the wake down: {dz}");
}

#[test]
fn long_free_wake_cancels() {
    use std::time::{Duration, Instant};

    let p = rect("thin", 8.0, 4, 16);
    let mut d = inviscid(Method::Vlm2, 6.0);
    d.free_wake = 1_000_000;
    d.wake_tol = 0.0; // never converged: run until cancelled
    let db = db();
    // Other validation tests can occupy the shared Rayon pool for several seconds.
    let pool = rayon::ThreadPoolBuilder::new().num_threads(2).build().unwrap();
    let prog = Progress::new();
    let (result, latency) = std::thread::scope(|scope| {
        let solver = scope.spawn(|| pool.install(|| run_polar(&p, db, &d, &prog, &|_| {})));
        while !prog.stage_text().starts_with("Free wake iteration ") {
            if solver.is_finished() || prog.elapsed() > Duration::from_secs(30) {
                prog.cancel();
                panic!("Solver did not reach a free wake iteration. Last stage was {}", prog.stage_text());
            }
            std::thread::sleep(Duration::from_millis(1));
        }
        let start = Instant::now();
        prog.cancel();
        (solver.join().unwrap(), start.elapsed())
    });
    assert!(matches!(result, Err(foiley_aero3d::PlaneError::Cancelled)), "{result:?}");
    let limit = Duration::from_secs(if cfg!(debug_assertions) { 10 } else { 1 });
    assert!(latency < limit, "Cancellation took {latency:?}");
    assert!(prog.fraction() < 0.9, "cancelled point counted as done: {}", prog.fraction());
}

#[test]
fn control_derivatives_and_forced_response() {
    let mut p = Plane::default_plane("NACA 2412", "NACA 0009");
    let mut ff = Foil::naca("0009").unwrap();
    ff.name = "elev".into();
    ff.hinge = Some((0.7, 0.5));
    let mut dbx = db().clone();
    dbx.add_foil(&ff);
    for s in &mut p.wings[1].sections {
        s.foil_left = "elev".into();
        s.foil_right = "elev".into();
    }
    let d = PlanePolarDef {
        kind: PolarKind::Stability,
        viscous: false,
        range: Range { from: 0.0, to: 0.0, step: 1.0 },
        gains: vec![(ControlTarget::Flap { wing: 1, index: 0 }, 5.0), (ControlTarget::Flap { wing: 1, index: 1 }, 5.0)],
        ..Default::default()
    };
    let r = run_polar(&p, &dbx, &d, &Progress::none(), &|_| {}).unwrap();
    let s = r.points[0].stability.as_ref().unwrap();
    let c = s.control.expect("control derivatives");
    assert!(c[4] < 0.0, "elevator TE down must pitch nose down: M_delta = {}", c[4]);
    let resp = foiley_aero3d::stability::forced_response(&s.a_long, &s.b_long, foiley_aero3d::stability::ControlInput::Step, 0.2, 3.0, 0.005);
    let theta_end = resp.last().unwrap().1[3];
    assert!(theta_end < 0.0, "step down-elevator pitches nose down: theta = {theta_end}");
}

#[test]
fn tri_panels_with_fuselage_consistent_with_quads() {
    let mut p = Plane::default_plane("NACA 2412", "NACA 0009");
    p.wings.truncate(2);
    p.fuses.push(Fuse::default_pod());
    for w in &mut p.wings {
        for s in &mut w.sections {
            s.nx = s.nx.min(8);
            s.ny = s.ny.min(8);
        }
    }
    let mut d = PlanePolarDef { method: Method::Vlm2, viscous: false, range: Range { from: 0.0, to: 4.0, step: 2.0 }, ..Default::default() };
    let v = run(&p, &d);
    d.method = Method::PanelP1;
    let t = run(&p, &d);
    for (a, b) in v.points.iter().zip(&t.points) {
        println!("alpha {}: VLM2 CL {:.4} CDi {:.5} | PanelP1 CL {:.4} CDi {:.5} Cn {:.1e}", a.alpha, a.cl, a.cdi, b.cl, b.cdi, b.cn.unwrap());
        // thick surfaces with a fuselage stay close to the lifting-surface model
        assert!((b.cl - a.cl).abs() < 0.05 + 0.15 * a.cl.abs());
        assert!(b.cn.unwrap().abs() < 1e-3, "symmetric plane must have no yaw");
        assert!(b.cdi >= 0.0);
    }
}

#[test]
fn part_span_flap_increment_is_linear_and_matches_between_lattices() {
    // a flap with plain wing inboard and outboard of it: its lift increment
    // must not depend on alpha (a lattice is linear), and VLM1 and VLM2 agree
    let mut ff = Foil::naca("0012").unwrap();
    ff.name = "flap 0012".into();
    ff.hinge = Some((0.7, 0.5));
    let mut dbx = db().clone();
    dbx.add_foil(&ff);
    let sec = |y: f64, foil: &str| {
        let mut s = WingSection::new(y, 1.0, 0.0, foil);
        s.nx = 12;
        s.ny = 6;
        s.ydist = Spacing::Uniform;
        s
    };
    let secs = vec![sec(0.0, "NACA 0012"), sec(1.0, "flap 0012"), sec(2.0, "flap 0012"), sec(3.0, "NACA 0012")];
    let p = Plane { name: "part-span flap".into(), description: String::new(), wings: vec![Wing::new("w", WingKind::Main, secs)], fuses: vec![], point_masses: vec![] };
    let dcl = |method: Method| -> Vec<f64> {
        let cl = |d: f64| {
            let def = PlanePolarDef { method, viscous: false, reference: RefDims::Planform, flaps: vec![((0, 0), d), ((0, 1), d)], range: Range { from: -6.0, to: 10.0, step: 8.0 }, ..Default::default() };
            run_polar(&p, &dbx, &def, &Progress::none(), &|_| {}).unwrap().points.iter().map(|q| q.cl).collect::<Vec<_>>()
        };
        cl(10.0).iter().zip(cl(0.0)).map(|(a, b)| a - b).collect()
    };
    let (v1, v2) = (dcl(Method::Vlm1), dcl(Method::Vlm2));
    for d in [&v1, &v2] {
        assert!(d[0] > 0.1, "flap down must add lift: {d:?}");
        assert!((d[2] - d[0]).abs() < 0.02 * d[0], "flap increment changes with alpha: {d:?}");
    }
    for (a, b) in v1.iter().zip(&v2) {
        assert!((a - b).abs() < 0.03 * a, "VLM1 {v1:?} vs VLM2 {v2:?}");
    }
}

#[test]
fn panel_p1_assembled_aircraft_converges_without_wake_blowup() {
    // Wing + horizontal tail + vertical fin + closed fuselage: cross-surface wake
    // regularization must prevent singular wake piercing on tail/fin/fuselage.
    let make_plane = |nx: usize, ny: usize| {
        let mut p = Plane::default_plane("NACA 0012", "NACA 0012");
        for w in &mut p.wings {
            for s in &mut w.sections {
                s.nx = nx;
                s.ny = ny;
            }
        }
        p.fuses.push(Fuse::default_pod());
        p
    };
    let solve = |nx: usize, ny: usize| {
        let p = make_plane(nx, ny);
        let d = PlanePolarDef {
            method: Method::PanelP1,
            viscous: false,
            include_fuse: true,
            range: Range { from: 4.0, to: 4.0, step: 1.0 },
            ..Default::default()
        };
        run(&p, &d).points.remove(0)
    };
    let coarse = solve(3, 4);
    let fine = solve(6, 6);
    println!("PanelP1 assembled aircraft: coarse CL={:.4} CDi={:.5} Cm={:.4} | fine CL={:.4} CDi={:.5} Cm={:.4}", coarse.cl, coarse.cdi, coarse.cm, fine.cl, fine.cdi, fine.cm);
    for (tag, pt) in [("coarse", &coarse), ("fine", &fine)] {
        assert!(pt.cl.is_finite() && (0.15..0.80).contains(&pt.cl), "{tag} CL blowup: {}", pt.cl);
        assert!(pt.cdi.is_finite() && pt.cdi >= 0.0 && pt.cdi < 0.05, "{tag} CDi blowup: {}", pt.cdi);
        assert!(pt.cm.is_finite() && pt.cm.abs() < 1.0, "{tag} Cm blowup: {}", pt.cm);
    }
    assert!((fine.cl - coarse.cl).abs() / fine.cl.abs() < 0.08, "coarse {} vs fine {} did not converge", coarse.cl, fine.cl);
}

#[test]
fn vlm_near_field_yaw_derivatives_match_avl() {
    // Near-field induced-velocity Kutta-Joukowski moments close the Cnp and Cnr gap vs AVL.
    let p = rect("NACA 0012", 8.0, 6, 12);
    let mesh = foiley_aero3d::mesh::build(&p, db(), &foiley_aero3d::mesh::MeshOptions::default()).unwrap();
    let cog = Vec3::new(0.25, 0.0, 0.0);
    let sys = foiley_aero3d::vlm::VlmSystem::build(&mesh, true, cog, None, &Progress::none()).unwrap();
    let (sref, span) = (8.0, 8.0);
    let alpha_deg = 6.0;
    let alpha = alpha_deg * foiley_core::DEG;
    let v0 = Vec3::new(alpha.cos(), 0.0, alpha.sin());
    let dp = 1e-4;
    // Stability-axis yaw moment: N_stab = -M_x sin(alpha) + M_z cos(alpha), Cn = N_stab / (0.5 * S * b)
    let cn_stab = |omega: Vec3| {
        let m = sys.loads(&sys.solve(v0, omega), v0, omega).moment;
        let n_stab = -m.x * alpha.sin() + m.z * alpha.cos();
        n_stab / (0.5 * sref * span)
    };
    // Stability-axis roll/yaw rate vectors in body axes:
    // p_s -> (cos a, 0, sin a), r_s -> (-sin a, 0, cos a)
    let e_ps = Vec3::new(alpha.cos(), 0.0, alpha.sin());
    let e_rs = Vec3::new(-alpha.sin(), 0.0, alpha.cos());
    let vlm_cnp = (cn_stab(e_ps * dp) - cn_stab(e_ps * -dp)) / (2.0 * dp * span * 0.5);
    let vlm_cnr = (cn_stab(e_rs * dp) - cn_stab(e_rs * -dp)) / (2.0 * dp * span * 0.5);

    let mut cfg = foiley_aero3d::avl::bridge::plane_to_avl(&p, db(), 0.0, None);
    cfg.ref_xyz = cog;
    let lat = foiley_aero3d::avl::lattice::AvlLattice::build(&cfg, None).unwrap();
    let avl = foiley_aero3d::avl::solver::AvlSystem::build(lat, &Progress::none()).unwrap();
    let st = foiley_aero3d::avl::solver::AvlState { alpha_deg, beta_deg: 0.0, pb2v: 0.0, qc2v: 0.0, rb2v: 0.0, controls: vec![], designs: vec![] };
    let d = foiley_aero3d::avl::oper::compute_derivatives(&avl, &st);
    println!("VLM2 Cnp={:.5} Cnr={:.5} | AVL Cnp={:.5} Cnr={:.5}", vlm_cnp, vlm_cnr, d.cnp, d.cnr);
    assert!(vlm_cnp < -0.01 && (vlm_cnp - d.cnp).abs() < 0.01, "Cnp mismatch: VLM2 {vlm_cnp} vs AVL {}", d.cnp);
    assert!(vlm_cnr < -0.001 && (vlm_cnr - d.cnr).abs() < 0.005, "Cnr mismatch: VLM2 {vlm_cnr} vs AVL {}", d.cnr);
}

#[test]
fn compressibility_and_vlm_slender_body_physics() {
    // 1. Prandtl-Glauert compressibility increases 3D lift slope for both VLM2 and PanelP1.
    let p_wing = rect("NACA 0012", 10.0, 4, 8);
    for method in [Method::Vlm2, Method::PanelP1] {
        let cl_at = |velocity: f64| {
            let d = PlanePolarDef {
                method,
                viscous: false,
                velocity,
                range: Range { from: 4.0, to: 4.0, step: 1.0 },
                ..Default::default()
            };
            run(&p_wing, &d).points[0].cl
        };
        // 10 m/s (M ~ 0.029, incompressible) vs 170.15 m/s (M ~ 0.50)
        let (cl0, cl5) = (cl_at(10.0), cl_at(170.15));
        let ratio = cl5 / cl0;
        println!("{method:?} PG M=0.5/M=0.03 CL ratio = {ratio:.4} (cl0={cl0:.4}, cl5={cl5:.4})");
        assert!(ratio > 1.08 && ratio < 1.25, "{method:?} PG ratio {ratio} out of expected 3D range");
    }

    // 2. VLM slender-body fuselage produces wing-root upwash (+CL) and Munk destabilizing +dCm/dalpha
    // while preserving exact lateral symmetry.
    let mut p_body = rect("NACA 0012", 6.0, 4, 8);
    p_body.fuses.push(Fuse::default_pod());
    let run_vlm = |include_fuse: bool| {
        let d = PlanePolarDef {
            method: Method::Vlm2,
            viscous: false,
            include_fuse,
            range: Range { from: 0.0, to: 6.0, step: 6.0 },
            ..Default::default()
        };
        run(&p_body, &d).points
    };
    let no_f = run_vlm(false);
    let with_f = run_vlm(true);
    let dcm_with = with_f[1].cm - with_f[0].cm;
    let dcm_ref = no_f[1].cm - no_f[0].cm;
    println!(
        "VLM2 fuselage (0->6 deg): CL without={:.5}, with={:.5} | dCm without={dcm_ref:.5}, with={dcm_with:.5}, delta={:.5}",
        no_f[1].cl,
        with_f[1].cl,
        dcm_with - dcm_ref
    );
    assert!(with_f[1].cl > no_f[1].cl + 1e-4, "fuselage crossflow doublet must induce upwash on wing: {} vs {}", with_f[1].cl, no_f[1].cl);
    assert!(dcm_with > dcm_ref + 1e-4, "slender-body Munk moment must destabilize dCm/dalpha: {dcm_with} vs {dcm_ref}");
    assert!(with_f[1].cy.unwrap().abs() < 1e-9 && with_f[1].cn.unwrap().abs() < 1e-9, "slender body broke symmetry");
}
