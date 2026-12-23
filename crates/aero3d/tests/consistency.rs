//! Results that must agree between two ways of asking for the same thing.
mod common;
use common::*;
use foiley_aero3d::analysis::*;
use foiley_aero3d::avl::body::Inside;
use foiley_aero3d::avl::{self, AvlLattice, AvlState, AvlSystem, SymFlag};
use foiley_aero3d::geom::*;
use foiley_core::{Progress, Vec3};

fn close(a: f64, b: f64, tol: f64, what: &str) {
    assert!((a - b).abs() <= tol * b.abs().max(1e-3), "{what}: {a} vs {b}");
}

/// The section angle is the one between the local wind and the chord plane: a
/// fin sees sideslip, not angle of attack.
#[test]
fn effective_angle_follows_the_strip_orientation() {
    let f = naca0012();
    let db = db_with(&f);
    let mut p = review_rect(&f);
    let mut root = WingSection::new(0.0, 0.6, 0.0, &f.name);
    root.ny = 6;
    let mut fin = Wing::new("fin", WingKind::Fin, vec![root, WingSection::new(1.0, 0.6, 0.0, &f.name)]);
    fin.position = Vec3::new(4.0, 0.0, 0.0);
    fin.rx = 90.0;
    fin.two_sided = false;
    p.wings.push(fin);
    let at = |beta: f64| {
        let d = PlanePolarDef { viscous: false, beta, range: Range { from: 5.0, to: 5.0, step: 1.0 }, ..Default::default() };
        run1(&p, &db, &d).strips.into_iter().filter(|s| s.wing == 1).map(|s| s.alpha_eff - s.ai).collect::<Vec<_>>()
    };
    assert!(at(0.0).iter().all(|a| a.abs() < 1e-9), "{:?}", at(0.0));
    assert!(at(3.0).iter().all(|a| (a.abs() - 3.0).abs() < 0.02), "{:?}", at(3.0));
}

/// Every polar type sees the compressibility of the speed it flies at.
#[test]
fn polar_types_agree_at_the_same_speed() {
    let f = naca0012();
    let db = db_with(&f);
    let p = review_rect(&f);
    let base = PlanePolarDef { viscous: false, inertia: Some(Inertia { mass: 8000.0, ..review_inertia() }), alpha: 4.0, range: Range { from: 4.0, to: 4.0, step: 1.0 }, ..Default::default() };
    let t2 = run1(&p, &db, &PlanePolarDef { kind: PolarKind::FixedLift, ..base.clone() });
    let v = t2.velocity;
    assert!(base.fluid.mach(v) > 0.3, "the case must be compressible: {v} m/s");
    let t1 = run1(&p, &db, &PlanePolarDef { velocity: v, ..base.clone() });
    let slow = run1(&p, &db, &base);
    assert!(t1.cl > 1.03 * slow.cl);
    close(t2.cl, t1.cl, 3e-3, "T2 CL");
    let t4 = run1(&p, &db, &PlanePolarDef { kind: PolarKind::FixedAlpha, range: Range { from: v, to: v, step: 1.0 }, ..base.clone() });
    close(t4.cl, t1.cl, 3e-3, "T4 CL");
    // the second point of a list, after one at another speed
    let t8 = run_polar1(&p, &db, &PlanePolarDef { kind: PolarKind::List, list: vec![(4.0, 0.0, 10.0), (4.0, 0.0, v)], ..base.clone() });
    close(t8.points[0].cl, slow.cl, 3e-3, "T8 slow CL");
    close(t8.points[1].cl, t1.cl, 3e-3, "T8 fast CL");
    let speed = ControlRange { target: ControlTarget::Velocity, min: 10.0, max: v };
    let t6 = run_polar1(&p, &db, &PlanePolarDef { kind: PolarKind::Control, ranges: vec![speed], range: Range { from: 0.0, to: 1.0, step: 1.0 }, ..base });
    close(t6.points[1].cl, t1.cl, 3e-3, "T6 CL");
}

/// Drag between two Re stations follows the power law through them.
#[test]
fn polar_interpolation_is_exact_for_a_power_law() {
    let f = naca0012();
    let mut db = db_with(&f);
    let cd = |re: f64| 1.5 / re.sqrt();
    for re in [1e5, 4e5] {
        db.add_polar(&synth_polar(&f.name, &format!("Re{re}"), re, 9.0, cd(re)));
    }
    let id = db.families_of(&f.name)[0];
    for re in [1.3e5, 2e5, 3.1e5] {
        let (p, _) = db.at_re_cl(id, re, 0.4).unwrap();
        assert!((p.cd / cd(re) - 1.0).abs() < 1e-12, "Re {re}: {} vs {}", p.cd, cd(re));
        assert!((p.cl - 0.4).abs() < 1e-12);
    }
}

const HALF_WING: &str = "wing
0.0
IYSYM 0 0.0
4.0 1.0 4.0
0.25 0.0 0.0
SURFACE
Wing
6 1.0
DUP
SECTION
0.0 0.0 0.0 1.0 2.0 8 -2.0
SECTION
0.3 2.0 0.2 0.8 -1.0 1 0.0
";

fn system(text: &str) -> AvlSystem {
    AvlSystem::build(AvlLattice::build(&avl::parse_avl(text, None).unwrap(), None).unwrap(), &Progress::none()).unwrap()
}

/// iYsym = 1 with one half and YDUPLICATE with none describe the same wing.
#[test]
fn avl_half_model_equals_the_full_model() {
    let half = system(&HALF_WING.replace("IYSYM", "1").replace("DUP\n", ""));
    let full = system(&HALF_WING.replace("IYSYM", "0").replace("DUP", "YDUPLICATE\n0.0"));
    assert_eq!(half.lat.iysym, SymFlag::Symmetric);
    let st = AvlState { alpha_deg: 4.0, qc2v: 0.02, ..Default::default() };
    let (h, f) = (half.evaluate(&st), full.evaluate(&st));
    for (a, b, what) in [(h.cl, f.cl, "CL"), (h.cd_ff, f.cd_ff, "CDff"), (h.cm_mom, f.cm_mom, "Cm"), (h.cl_ff, f.cl_ff, "CLff"), (h.oswald_e, f.oswald_e, "e")] {
        assert!((a - b).abs() < 1e-9 * b.abs().max(1.0), "{what}: half {a} full {b}");
    }
    assert!(h.cy == 0.0 && h.cl_mom == 0.0 && h.cn_mom == 0.0 && f.cy.abs() < 1e-9);
}

/// Incidence turns a vertical fin exactly like sideslip does.
#[test]
fn avl_fin_incidence_makes_side_force() {
    let fin = |inc: f64| system(&format!("fin\n0.0\n0 0 0.0\n1.0 1.0 1.0\n0 0 0\nSURFACE\nFin\n4 1.0\nSECTION\n0 0 0 1.0 {inc} 8 1.0\nSECTION\n0 0 1 1.0 {inc} 1 0\n"));
    let by_incidence = fin(2.0).evaluate(&AvlState::default());
    let by_sideslip = fin(0.0).evaluate(&AvlState { beta_deg: 2.0, ..Default::default() });
    assert!(by_incidence.cy.abs() > 0.02, "CY {}", by_incidence.cy);
    close(by_incidence.cy.abs(), by_sideslip.cy.abs(), 0.01, "CY");
}

/// CLAF scales the two-dimensional lift slope.
#[test]
fn avl_claf_scales_the_section_lift_slope() {
    let slope = |claf: f64| {
        let sys = system(&format!("2d\n0.0\n0 0 0.0\n400.0 1.0 400.0\n0 0 0\nSURFACE\nW\n1 0.0\nSECTION\n0 -200 0 1.0 0 40 1.0\nCLAF\n{claf}\nSECTION\n0 200 0 1.0 0 1 0\nCLAF\n{claf}\n"));
        let s = sys.evaluate(&AvlState { alpha_deg: 1.0, ..Default::default() });
        s.strips[s.strips.len() / 2].cl / foiley_core::DEG
    };
    let two_pi = 2.0 * std::f64::consts::PI;
    close(slope(1.0), two_pi, 0.02, "CLAF 1");
    close(slope(1.1), 1.1 * two_pi, 0.02, "CLAF 1.1");
}

#[test]
fn avl_spacing_and_surface_level_strips() {
    let u = avl::avl_spacing(8, 3.0);
    assert!(u.iter().enumerate().all(|(i, x)| (x - i as f64 / 8.0).abs() < 1e-12), "{u:?}");
    // a surface-level Nspan is the count for the whole surface, sections included
    let sys = system("s\n0.0\n0 0 0.0\n1 1 1\n0 0 0\nSURFACE\nW\n2 0.0 10 0.0\nSECTION\n0 0 0 1 0 99 1\nSECTION\n0 0.52 0 1 0 99 1\nSECTION\n0 2 0 1 0\n");
    assert_eq!(sys.lat.strips.len(), 10);
    let edges: Vec<f64> = sys.lat.strips.iter().map(|s| s.le_b.y).collect();
    assert!(edges.iter().any(|y| (y - 0.52).abs() < 1e-12), "a strip edge must fall on the section: {edges:?}");
}

/// Every case of a run file carries its own mass, and a missing foil file is
/// reported.
#[test]
fn avl_files_are_read_completely() {
    let case = |n: usize, m: f64| format!(" Run case {n}: c{n}\n mass = {m}\n X_cg = 0.{n}\n Ixx = 1.0\n Iyy = 1.0\n Izz = 1.0\n");
    let cases = avl::parse_run(&(case(1, 2.0) + &case(2, 3.0))).unwrap();
    assert_eq!(cases.iter().map(|c| c.inertia.unwrap().mass).collect::<Vec<_>>(), [2.0, 3.0]);
    assert_eq!(cases[0].inertia.unwrap().cog.x, 0.1);
    let text = "s\n0.0\n0 0 0.0\n1 1 1\n0 0 0\nSURFACE\nW\n2 0.0 10 0.0\nSECTION\n0 0 0 1 0\nAFILE\nmissing.dat\n";
    let e = avl::parse_avl(text, Some(&data_dir())).unwrap_err();
    assert!(e.contains("missing.dat"), "{e}");
}

/// T7's state matrix against the AVL port's, whose modes were checked with AVL
/// 3.52: both count the air that moves with the surfaces.
#[test]
fn state_matrix_agrees_with_the_avl_port() {
    let f = naca0012();
    let db = db_with(&f);
    let p = Plane::default_plane(&f.name, &f.name);
    let (alpha, speed) = (3.0, 12.0);
    let def = PlanePolarDef { method: Method::Vlm1, viscous: false, derivatives: true, velocity: speed, range: Range { from: alpha, to: alpha, step: 1.0 }, ..Default::default() };
    let s = run1(&p, &db, &def).stability.unwrap();
    let i = p.inertia(&db);
    let mut lat = AvlLattice::build(&avl::bridge::plane_to_avl(&p, &db, 0.0, None), None).unwrap();
    lat.ref_xyz = i.cog;
    let sys = AvlSystem::build(lat, &Progress::none()).unwrap();
    let case = avl::RunCase { alpha_deg: alpha, velocity: speed, density: def.fluid.rho, gravity: G, mass: i.mass, cog: i.cog, lunit: 1.0, ..Default::default() };
    let mass = avl::model::LumpedMass { mass: i.mass, ixx: i.ixx, iyy: i.iyy, izz: i.izz, ixy: i.ixy, ixz: i.ixz, iyz: i.iyz, ..Default::default() };
    let state = AvlState { alpha_deg: alpha, controls: vec![0.0; sys.lat.control_names.len()], ..Default::default() };
    let port = avl::build_dynamics(&sys, &case, mass, &state).unwrap();
    println!("air {:?} of {} kg, inertia {:?} of {:?}", s.air_mass, i.mass, s.air_inertia, s.inertia_s);
    assert!(s.air_inertia[0][0] > 0.1 * i.ixx, "the air is too light to matter: {:?}", s.air_inertia);
    // without the air w would be 13% off, p 24% and q 8%
    for (r, c, tol) in [(1, 1, 0.02), (5, 5, 0.03), (2, 2, 0.02)] {
        println!("a[{r}][{c}] = {} port {}", s.a[r][c], port.a_12[r][c]);
        close(s.a[r][c], port.a_12[r][c], tol, &format!("a[{r}][{c}]"));
    }
}

/// Off the ends of a long body the crossflow is that around a circular
/// cylinder: twice the onset flow at its side, falling with 1 / r^2.
#[test]
fn slender_body_crossflow_matches_the_cylinder() {
    let r = 0.1;
    let frame = |x: f64, w: f64| FuseFrame { x, z: 0.0, half_width: w, half_height: w };
    let mut body = Fuse::default_pod();
    body.position = Vec3::ZERO;
    body.frames = vec![frame(0.0, 1e-3), frame(0.5, r), frame(1.5, r), frame(3.5, r), frame(5.5, r), frame(6.5, r), frame(7.0, 1e-3)];
    let segs = avl::body::slender_body_segments(std::slice::from_ref(&body));
    for x in [3.2, 3.5, 3.63, 3.8] {
        for d in [1.0, 1.5, 3.0] {
            for inside in [Inside::AsAtSide, Inside::Undisturbed] {
                let v = avl::body::slender_body_velocity(&segs, Vec3::ZERO, 1.0, None, Vec3::new(x, d * r, 0.0), Vec3::Z, Vec3::ZERO, inside);
                assert!((v.z - 1.0 / (d * d)).abs() < 0.05, "x {x} r/R {d}: {}", v.z);
            }
        }
        // inside, AVL's bodies keep the velocity at the side
        for (inside, upwash) in [(Inside::AsAtSide, 1.0), (Inside::Undisturbed, 0.0)] {
            let v = avl::body::slender_body_velocity(&segs, Vec3::ZERO, 1.0, None, Vec3::new(x, 0.6 * r, 0.0), Vec3::Z, Vec3::ZERO, inside);
            assert!((v.z - upwash).abs() < 0.05, "x {x}, {inside:?}: {}", v.z);
        }
    }
    // NURBS bodies keep the x of their first frame
    let mut moved = body.clone();
    moved.frames.iter_mut().for_each(|f| f.x += 2.0);
    moved.nurbs = moved.to_nurbs();
    moved.frames.clear();
    let nurbs = avl::body::slender_body_segments(&[moved]);
    assert!((nurbs[0].p1.x - 2.0).abs() < 1e-9, "{}", nurbs[0].p1.x);
    assert!(nurbs[8].radius1 > 0.8 * r);
}

/// A script written for AVL: file names with spaces, the `M` submenu closed
/// by a blank line, and a message for a command that does not exist.
#[test]
fn avl_scripts_run_as_in_avl() {
    let dir = std::env::temp_dir().join(format!("foiley avl script {}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let (geometry, forces) = (dir.join("my wing.avl"), dir.join("total forces.txt"));
    std::fs::write(&geometry, "W\n0\n0 0 0\n1 1 1\n0.25 0 0\nSURFACE\nW\n4 1 8 1\nYDUPLICATE\n0\nSECTION\n0 0 0 1 0\nSECTION\n0 2 0 1 0\n").unwrap();
    let script = format!("LOAD {}\nOPER\nA A 4\nM\nV 23.5\nMN 0.2\n\nX\nFT {}\nNOSUCH\n\nQUIT\n", geometry.display(), forces.display());
    let mut s = avl::AvlSession::default();
    let mut out = Vec::new();
    s.run_stream(script.as_bytes(), &mut out).unwrap();
    let out = String::from_utf8(out).unwrap();
    assert_eq!((s.cases[0].velocity, s.cases[0].mach), (23.5, 0.2));
    assert!((s.last_state.as_ref().unwrap().alpha_deg - 4.0).abs() < 1e-9);
    assert!(std::fs::read_to_string(&forces).unwrap().contains("CLtot"), "{out}");
    assert!(out.contains("NOSUCH command not recognized"), "{out}");
    std::fs::remove_dir_all(&dir).unwrap();
}

/// The trimmed glide couples the fuselage like every other polar type does.
#[test]
fn trimmed_glide_includes_the_fuselage() {
    let f = naca0012();
    let mut db = db_with(&f);
    let mut tail = naca0012();
    tail.name = "tail".into();
    tail.hinge = Some((0.7, 0.5));
    db.add_foil(&tail);
    for foil in [f.name.as_str(), "tail"] {
        for re in [1e3, 1e8] {
            for flap in [-20.0, 0.0, 20.0] {
                let mut polar = synth_polar(foil, &format!("Re{re} flap{flap}"), re, 9.0, 0.01);
                polar.flap_deg = flap;
                db.add_polar(&polar);
            }
        }
    }
    let mut p = Plane::default_plane(&f.name, "tail");
    p.fuses.push(Fuse::default_pod());
    let wing = p.wings.iter().position(|w| w.kind == WingKind::Elevator).unwrap();
    let def = |include_fuse: bool| PlanePolarDef {
        kind: PolarKind::TrimmedGlide,
        include_fuse,
        elevator_trim: Some(ElevatorTrim { wing, min_deg: -20.0, max_deg: 20.0 }),
        range: Range { from: 14.0, to: 14.0, step: 1.0 },
        ..Default::default()
    };
    let elevator = |include: bool| {
        let r = run_polar1(&p, &db, &def(include));
        assert!(r.failed.is_empty(), "{:?}", r.failed);
        r.points[0].elevator_deg.unwrap()
    };
    let (with, without) = (elevator(true), elevator(false));
    assert!((with - without).abs() > 0.05, "elevator {with} with and {without} without the body");
}
