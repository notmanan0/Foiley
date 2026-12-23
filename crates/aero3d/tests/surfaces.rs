//! How surfaces and bodies act on each other: wakes meeting a tail, wings
//! entered in pieces, bodies beside the centreline, wing roots inside a body.
use foiley_aero3d::analysis::*;
use foiley_aero3d::geom::*;
use foiley_aero3d::mesh::{build, MeshOptions};
use foiley_aero3d::{FoilDb, PlaneError};
use foiley_core::{Progress, Vec3};
use foiley_foil2d::Foil;

fn db() -> FoilDb {
    let mut db = FoilDb::new();
    for code in ["0012", "0009", "2412"] {
        let mut f = Foil::naca(code).unwrap();
        f.name = code.into();
        db.add_foil(&f);
    }
    let mut f = Foil::naca("0012").unwrap();
    f.name = "flap".into();
    f.hinge = Some((0.75, 0.5));
    db.add_foil(&f);
    db
}

fn sec(y: f64, chord: f64, foil: &str, nx: usize, ny: usize) -> WingSection {
    WingSection { nx, ny, ..WingSection::new(y, chord, 0.0, foil) }
}

fn wing(sections: Vec<WingSection>) -> Wing {
    Wing::new("wing", WingKind::Main, sections)
}

fn plane(wings: Vec<Wing>) -> Plane {
    Plane { name: "p".into(), description: String::new(), wings, fuses: vec![], point_masses: vec![] }
}

fn def(method: Method, alpha: f64) -> PlanePolarDef {
    PlanePolarDef { method, viscous: false, reference: RefDims::Custom { area: 8.0, span: 8.0, chord: 1.0 }, range: Range { from: alpha, to: alpha, step: 1.0 }, ..Default::default() }
}

fn polar(p: &Plane, d: &PlanePolarDef) -> Result<PlanePolar, PlaneError> {
    run_polar(p, &db(), d, &Progress::none(), &|_| {})
}

fn point(p: &Plane, d: &PlanePolarDef) -> PlaneOpp {
    let r = polar(p, d).unwrap();
    assert!(r.failed.is_empty(), "{:?}", r.failed);
    r.points[0].clone()
}

/// Wing of aspect ratio 8 and a tail four chords behind it at height `z`.
fn with_tail(z: f64, ny: (usize, usize)) -> Plane {
    let mut tail = wing(vec![sec(0.0, 0.5, "0012", 4, ny.1), sec(1.4, 0.5, "0012", 4, ny.1)]);
    tail.kind = WingKind::Elevator;
    tail.position = Vec3::new(4.0, 0.0, z);
    plane(vec![wing(vec![sec(0.0, 1.0, "0012", 4, ny.0), sec(4.0, 1.0, "0012", 4, ny.0)]), tail])
}

fn margin(p: &Plane, d: &PlanePolarDef) -> f64 {
    let r = polar(p, &PlanePolarDef { range: Range { from: 0.0, to: 4.0, step: 4.0 }, ..d.clone() }).unwrap();
    (r.points[1].cm - r.points[0].cm) / (r.points[1].cl - r.points[0].cl)
}

#[test]
fn vlm1_keeps_its_vortices_with_a_free_wake() {
    let p = with_tail(0.5, (8, 5));
    let free = |m| point(&p, &PlanePolarDef { free_wake: 40, ..def(m, 4.0) });
    let (h, r, rigid) = (free(Method::Vlm1), free(Method::Vlm2), point(&p, &def(Method::Vlm1, 4.0)));
    // it gave 40% more lift and three times the drag
    assert!((h.cl - r.cl).abs() < 1e-9 && (h.cdi - r.cdi).abs() < 1e-9 && (h.cm - r.cm).abs() < 1e-9, "VLM1 {} {} vs VLM2 {} {}", h.cl, h.cdi, r.cl, r.cdi);
    assert!((h.cl / rigid.cl - 1.0).abs() < 0.01 && (h.cdi / rigid.cdi - 1.0).abs() < 0.02, "free {} {} vs rigid {} {}", h.cl, h.cdi, rigid.cl, rigid.cdi);
}

#[test]
fn panel_tail_load_does_not_depend_on_the_wake_panels_or_height() {
    let tail_cl = |o: &PlaneOpp| {
        let s: Vec<f64> = o.strips.iter().filter(|s| s.wing == 1).map(|s| s.cl).collect();
        s.iter().sum::<f64>() / s.len() as f64
    };
    let at = |z, wake_panels| point(&with_tail(z, (7, 4)), &PlanePolarDef { wake_panels, ..def(Method::PanelP1, 5.0) });
    let base = at(0.5, 5);
    for n in [1, 20] {
        let o = at(0.5, n);
        assert!((o.cm - base.cm).abs() < 1e-3 * base.cm.abs(), "{n} wake panels: Cm {} vs {}", o.cm, base.cm);
    }
    let vlm = point(&with_tail(0.5, (7, 4)), &def(Method::Vlm2, 5.0));
    // the wing's downwash takes about 30% off the tail's lift; VLM2 is a thin wing
    assert!((tail_cl(&base) / tail_cl(&vlm) - 1.0).abs() < 0.08, "tail CL {} vs VLM2 {}", tail_cl(&base), tail_cl(&vlm));
    // the wing's wake runs through the inside of the tail at z = 0.013
    for z in [0.0, 0.013] {
        let (o, v) = (at(z, 5), point(&with_tail(z, (7, 4)), &def(Method::Vlm2, 5.0)));
        assert!((tail_cl(&o) / tail_cl(&v) - 1.0).abs() < 0.08, "z {z}: tail CL {} vs VLM2 {}", tail_cl(&o), tail_cl(&v));
    }
}

#[test]
fn static_margin_barely_changes_with_the_span_mesh() {
    let p = Plane::default_plane("2412", "0009");
    let mut fine = p.clone();
    for s in fine.wings.iter_mut().flat_map(|w| &mut w.sections) {
        s.ny *= 2;
    }
    let d = def(Method::Vlm2, 0.0);
    let (a, b) = (margin(&p, &d), margin(&fine, &d));
    // 25% apart when the cores were two strips wide
    assert!((a / b - 1.0).abs() < 0.12, "dCm/dCL {a} on the default mesh, {b} on twice the strips");
    let panels = margin(&p, &def(Method::PanelP1, 0.0));
    assert!((panels / b - 1.0).abs() < 0.15, "PanelP1 {panels} vs VLM2 {b}");
}

/// The flow follows the mean line at the control points, so that a coarse mesh
/// has the lift and moment of the camber.
#[test]
fn camber_does_not_depend_on_the_chordwise_mesh() {
    let mut db = db();
    for name in ["4412", "23012"] {
        let naca = Foil::naca(name).unwrap();
        db.add_foil(&naca);
        let foil = naca.name;
        for method in [Method::Vlm1, Method::Vlm2] {
            let at = |nx| {
                let p = plane(vec![wing(vec![sec(0.0, 1.0, &foil, nx, 10), sec(4.0, 1.0, &foil, nx, 10)])]);
                let o = run_polar(&p, &db, &def(method, 0.0), &Progress::none(), &|_| {}).unwrap().points.remove(0);
                (o.cl, o.cm)
            };
            let (coarse, fine) = (at(6), at(40));
            println!("{foil} {method:?}: CL {:.4} {:.4}, Cm {:.4} {:.4}", coarse.0, fine.0, coarse.1, fine.1);
            // with the mean slope of each panel CL was 16% and 10% low on 6 panels
            assert!((coarse.0 / fine.0 - 1.0).abs() < 0.03, "{foil} {method:?}: CL {} with 6 panels, {} with 40", coarse.0, fine.0);
            assert!((coarse.1 - fine.1).abs() < 0.006, "{foil} {method:?}: Cm {} with 6 panels, {} with 40", coarse.1, fine.1);
        }
    }
}

#[test]
fn a_wing_entered_in_two_pieces_is_one_surface() {
    let s = |y| sec(y, 1.0, "0012", 4, 8);
    let one = plane(vec![wing(vec![s(0.0), s(2.0), s(4.0)])]);
    let two = plane(vec![wing(vec![s(0.0), s(2.0)]), wing(vec![s(2.0), s(4.0)])]);
    for m in [Method::Vlm1, Method::Vlm2] {
        let (a, b) = (point(&one, &def(m, 5.0)), point(&two, &def(m, 5.0)));
        assert!((a.cl - b.cl).abs() < 1e-9 && (a.cdi - b.cdi).abs() < 1e-9, "{m:?}: CL {} vs {}, CDi {} vs {}", a.cl, b.cl, a.cdi, b.cdi);
    }
}

#[test]
fn induced_drag_has_no_spike_where_wakes_cross() {
    for tail in [8, 24] {
        let p = with_tail(0.3, (19, tail));
        let d = PlanePolarDef { range: Range { from: 3.0, to: 7.0, step: 0.5 }, ..def(Method::Vlm2, 0.0) };
        let e: Vec<f64> = polar(&p, &d).unwrap().points.iter().map(|o| o.cl * o.cl / o.cdi).collect();
        let (lo, hi) = e.iter().fold((f64::MAX, f64::MIN), |(l, h), x| (l.min(*x), h.max(*x)));
        assert!(hi / lo < 1.01, "CL^2/CDi from {lo} to {hi} with {tail} tail strips: {e:?}");
    }
}

#[test]
fn bodies_beside_the_centreline_keep_their_radius() {
    for y in [0.0, 0.8] {
        let mut pod = Fuse::default_pod();
        pod.position.y = y;
        let nurbs = Fuse { nurbs: pod.to_nurbs(), ..pod.clone() };
        let stl = Fuse::from_triangles("stl", pod.world_triangles(40, 12), 0.0);
        let r = |f: &Fuse| f.axis_stations(40).iter().map(|s| s.1).fold(0.0, f64::max);
        assert!((r(&stl) / r(&pod) - 1.0).abs() < 0.02 && (0.7..1.05).contains(&(r(&nurbs) / r(&pod))), "y {y}: radius {} elliptic, {} NURBS, {} STL", r(&pod), r(&nurbs), r(&stl));
        for f in [&pod, &nurbs, &stl] {
            assert!(f.axis_stations(10)[5].0.y == y || (f.axis_stations(10)[5].0.y - y).abs() < 1e-9);
        }
        let at = |f: &Fuse| {
            let mut p = plane(vec![wing(vec![sec(0.0, 0.3, "0012", 4, 8), sec(1.5, 0.3, "0012", 4, 8)])]);
            p.fuses.push(f.clone());
            point(&p, &def(Method::Vlm2, 4.0)).cl
        };
        assert!((at(&stl) / at(&pod) - 1.0).abs() < 1e-3 && (at(&nurbs) / at(&pod) - 1.0).abs() < 0.01);
    }
}

/// A round body of radius `r` on the axis, with four chords of cylinder.
fn long_body(r: f64, nh: usize) -> Fuse {
    let part = |k: i32| k as f64 / 6.0;
    let nose = (0..=6).map(part).map(|t| (1.2 * t, r * (1.0 - (1.0 - t).powi(2)).sqrt().max(0.02)));
    let tail = (0..=6).map(part).map(|t| (4.0 + 2.5 * t, r * (1.0 - t * t).max(0.02)));
    let frames = nose.chain([(2.0, r), (2.7, r), (3.4, r)]).chain(tail).map(|(x, r)| FuseFrame { x, z: 0.0, half_width: r, half_height: r }).collect();
    Fuse { position: Vec3::new(-2.0, 0.0, 0.0), frames, nx: 30, nh, mass: 0.0, ..Fuse::default_pod() }
}

/// Lift of a wing of span 8 and chord 1 with a body, over that of the wing alone.
fn body_lift(method: Method, r: f64, (nx, ny): (usize, usize), nh: usize) -> f64 {
    let mut p = plane(vec![wing(vec![sec(0.0, 1.0, "0012", nx, ny), sec(4.0, 1.0, "0012", nx, ny)])]);
    let alone = point(&p, &def(method, 2.0)).cl;
    p.fuses.push(long_body(r, nh));
    point(&p, &def(method, 2.0)).cl / alone
}

/// Against a lifting line with the image of its vortices in an infinite cylinder.
#[test]
fn a_body_adds_the_lift_of_the_cylinder_theory() {
    for (r, theory) in [(0.12, 1.025), (0.28, 1.056), (0.48, 1.087)] {
        // it was 1.07, 1.15 and 1.24, and moved with the strips' position on the body
        for ny in [9, 11, 16, 24] {
            let vlm = body_lift(Method::Vlm2, r, (4, ny), 8);
            println!("VLM2 radius {r}, {ny} strips: {vlm:.4} (theory {theory})");
            assert!((vlm - theory).abs() < 0.02, "radius {r}, {ny} strips: {vlm} vs {theory}");
        }
    }
    // 0.94 to 1.02 when the panels of wing and body did not share their edges
    for (r, theory, ny, nh) in [(0.12, 1.025, 12, 8), (0.28, 1.056, 9, 8), (0.28, 1.056, 14, 6), (0.28, 1.056, 14, 10), (0.48, 1.087, 12, 8)] {
        let p1 = body_lift(Method::PanelP1, r, (6, ny), nh);
        println!("PanelP1 radius {r}, {ny} strips, {nh} panels around: {p1:.4} (theory {theory})");
        assert!((p1 - theory).abs() < 0.03, "radius {r}, {ny} strips, {nh} panels around: {p1} vs {theory}");
    }
}

/// `PanelP1` cuts the wing at a body on the centre line but not at a nacelle.
#[test]
fn panels_inside_a_nacelle_are_reported() {
    let warned = |y: f64, method: Method| {
        let mut p = plane(vec![wing(vec![sec(0.0, 0.3, "0012", 4, 12), sec(1.5, 0.3, "0012", 4, 12)])]);
        let mut pod = Fuse { nx: 16, nh: 5, ..Fuse::default_pod() };
        pod.position.y = y;
        p.fuses.push(pod);
        point(&p, &def(method, 4.0)).warnings.iter().any(|w| w.contains("through 'Fuselage'"))
    };
    assert!(warned(0.8, Method::PanelP1));
    assert!(!warned(0.0, Method::PanelP1) && !warned(0.8, Method::Vlm2));
}

#[test]
fn a_section_break_inside_the_body_does_not_change_the_trimmed_wing() {
    let mut body = Fuse::default_pod();
    body.position = Vec3::new(-1.0, 0.0, 0.0);
    body.frames = [(0.0, 0.004), (0.2, 0.12), (0.6, 0.2), (1.0, 0.2), (1.6, 0.2), (2.2, 0.12), (3.0, 0.004)].into_iter().map(|(x, r)| FuseFrame { x, z: 0.0, half_width: r, half_height: r }).collect();
    let mesh = |ys: &[f64]| {
        let mut p = plane(vec![wing(ys.iter().map(|&y| sec(y, 0.6, "0012", 6, 6)).collect())]);
        p.fuses.push(body.clone());
        build(&p, &db(), &MeshOptions { thick: true, triangulate: true, include_fuse: true, ..Default::default() }).unwrap()
    };
    let one = mesh(&[0.0, 2.0]);
    for ys in [&[0.0, 0.1, 2.0][..], &[0.0, 0.19, 2.0], &[0.0, 0.0, 2.0]] {
        let m = mesh(ys);
        assert_eq!((m.strips.len(), m.carry.len()), (one.strips.len(), 1), "sections at {ys:?}");
        for (a, b) in m.strips.iter().zip(&one.strips) {
            assert!((a.te_a - b.te_a).norm() < 1e-9 && (a.le - b.le).norm() < 1e-9, "sections at {ys:?}: {:?} vs {:?}", a.te_a, b.te_a);
        }
    }
    // and one outside it leaves the root on the body
    let m = mesh(&[0.0, 0.25, 2.0]);
    let root = m.strips.iter().filter(|s| !s.left).map(|s| s.te_a.y).fold(f64::MAX, f64::min);
    // (on a facet of it, so a little inside the circle)
    assert!((0.198..0.2001).contains(&root), "wing starts at y = {root}");
}

#[test]
fn a_tiny_last_section_keeps_the_tip_closed() {
    let panels = |ys: &[f64]| build(&plane(vec![wing(ys.iter().map(|&y| sec(y, 1.0, "0012", 6, 5)).collect())]), &db(), &MeshOptions { thick: true, ..Default::default() }).unwrap().panels.len();
    assert_eq!(panels(&[0.0, 4.0]), panels(&[0.0, 4.0, 4.00005]));
}

#[test]
fn impossible_settings_are_refused() {
    let p = plane(vec![wing(vec![sec(0.0, 1.0, "flap", 5, 6), sec(4.0, 1.0, "flap", 5, 6)])]);
    let message = |p: &Plane, d: &PlanePolarDef| polar(p, d).unwrap_err().to_string();
    for m in [Method::Vlm1, Method::Vlm2, Method::PanelP1] {
        for h in [0.0, -1.0] {
            assert!(message(&p, &PlanePolarDef { ground_height: Some(h), ..def(m, 4.0) }).contains("above the ground"), "{m:?} at height {h}");
        }
    }
    let flap = |wing, index| PlanePolarDef { flaps: vec![((wing, index), 10.0)], ..def(Method::Vlm2, 3.0) };
    assert!(polar(&p, &flap(0, 1)).is_ok());
    assert!(message(&p, &flap(0, 7)).contains("2 flap(s)"));
    assert!(message(&p, &flap(5, 0)).contains("1 wing(s)"));
    let tilt = PlanePolarDef { kind: PolarKind::Control, ranges: vec![ControlRange { target: ControlTarget::Tilt { wing: 4 }, min: 0.0, max: 5.0 }], range: Range { from: 0.0, to: 1.0, step: 1.0 }, ..def(Method::Vlm2, 3.0) };
    assert!(message(&p, &tilt).contains("1 wing(s)"));
    let overlapping = plane(vec![wing(vec![sec(-1.0, 1.0, "0012", 4, 4), sec(4.0, 1.0, "0012", 4, 4)])]);
    assert!(message(&overlapping, &def(Method::Vlm2, 3.0)).contains("overlap"));
}

#[test]
fn speeds_past_the_compressibility_limit_say_so() {
    let p = plane(vec![wing(vec![sec(0.0, 1.0, "0012", 4, 6), sec(4.0, 1.0, "0012", 4, 6)])]);
    let at = |velocity| polar(&p, &PlanePolarDef { velocity, ..def(Method::Vlm2, 4.0) }).unwrap();
    assert!(at(280.0).points[0].warnings.is_empty());
    assert!(at(300.0).points[0].warnings.iter().any(|w| w.contains("Mach 0.88")));
    let fast = at(500.0);
    assert!(fast.points.is_empty() && fast.failed[0].contains("subsonic"), "{:?}", fast.failed);
}

#[test]
fn ranges_stop_at_their_end() {
    let v = |from, to, step| Range { from, to, step }.values();
    assert_eq!(v(0.0, 10.0, 4.0), [0.0, 4.0, 8.0]);
    assert_eq!(v(0.0, 1.0, 0.6), [0.0, 0.6]);
    assert_eq!(v(0.0, 1.0, 0.1).len(), 11);
    assert_eq!(v(-4.0, 10.0, 0.7).len(), 21);
    assert_eq!(v(5.0, -5.0, 2.5), [5.0, 2.5, 0.0, -2.5, -5.0]);
}
