//! Wings joined to bodies edge to edge (`PanelP1` meshes).
use foiley_aero3d::analysis::*;
use foiley_aero3d::geom::*;
use foiley_aero3d::mesh::{build, Mesh, PanelKind};
use foiley_aero3d::FoilDb;
use foiley_core::{Progress, Vec3};
use foiley_foil2d::Foil;
use std::collections::HashMap;

fn db() -> FoilDb {
    let mut db = FoilDb::new();
    let mut f = Foil::naca("2412").unwrap();
    f.name = "wing".into();
    f.hinge = Some((0.75, 0.5));
    db.add_foil(&f);
    db
}

fn section(y: f64, offset: f64) -> WingSection {
    WingSection { nx: 6, ny: 9, ..WingSection::new(y, 0.2, offset, "wing") }
}

/// A wing of span 1.6 and chord 0.2 with the default pod.
fn plane() -> Plane {
    let wing = Wing::new("wing", WingKind::Main, vec![section(0.0, 0.0), section(0.8, 0.0)]);
    Plane { name: "plane".into(), description: String::new(), wings: vec![wing], fuses: vec![Fuse::default_pod()], point_masses: vec![] }
}

fn def(method: Method, flap: f64) -> PlanePolarDef {
    let flaps = (0..4).map(|i| ((0, i), flap)).filter(|_| flap != 0.0).collect();
    let inertia = Inertia { mass: 1.0, cog: Vec3::new(0.05, 0.0, 0.0), ..Default::default() };
    PlanePolarDef { method, viscous: false, flaps, range: Range { from: 2.0, to: 2.0, step: 1.0 }, inertia: Some(inertia), ..Default::default() }
}

fn mesh(p: &Plane, flap: f64) -> Mesh {
    build(p, &db(), &mesh_options(&PlanePolarDef { flaps: (0..p.wings[0].sections.len() * 2 - 2).map(|i| ((0, i), flap)).collect(), ..def(Method::PanelP1, 0.0) }, &HashMap::new(), &HashMap::new())).unwrap()
}

fn point(p: &Plane, method: Method, flap: f64) -> PlaneOpp {
    let flaps = (0..p.wings[0].sections.len() * 2 - 2).map(|i| ((0, i), flap)).filter(|_| flap != 0.0).collect();
    run_polar(p, &db(), &PlanePolarDef { flaps, ..def(method, 0.0) }, &Progress::none(), &|_| {}).unwrap().points.remove(0)
}

/// Lift with the bodies over the lift of the wing alone.
fn ratio(p: &Plane, method: Method, flap: f64) -> f64 {
    point(p, method, flap).cl / point(&Plane { fuses: vec![], ..p.clone() }, method, flap).cl
}

/// Edges by their ends: (wing panels, body panels, sum of the directions of the body panels).
fn edges(m: &Mesh) -> HashMap<[[i64; 3]; 2], (usize, usize, i32)> {
    let key = |v: Vec3| [v.x, v.y, v.z].map(|c| (c * 1e7).round() as i64);
    let mut out = HashMap::new();
    for p in &m.panels {
        for k in 0..3 {
            let (a, b) = (key(p.nodes[k]), key(p.nodes[(k + 1) % 3]));
            if a == b {
                continue;
            }
            let e: &mut (usize, usize, i32) = out.entry(if a < b { [a, b] } else { [b, a] }).or_default();
            match p.kind {
                PanelKind::Fuse => (e.1, e.2) = (e.1 + 1, e.2 + if a < b { 1 } else { -1 }),
                _ => e.0 += 1,
            }
        }
    }
    out
}

type Change = fn(&mut Plane);

/// Shapes and places of the body, and the shape of the wing.
const CASES: [(&str, Change); 10] = [
    ("elliptic", |_| {}),
    ("nurbs", |p| p.fuses[0].nurbs = p.fuses[0].to_nurbs()),
    ("stl", |p| p.fuses[0] = Fuse::from_triangles("stl", p.fuses[0].world_triangles(30, 8), 0.0)),
    ("boxy", |p| p.fuses[0].exponent = 4.0),
    ("dihedral", |p| p.wings[0].sections[0].dihedral = 6.0),
    ("sweep", |p| p.wings[0].sections[1].offset = 0.4),
    ("break inside the body", |p| p.wings[0].sections.insert(1, section(0.02, 0.0))),
    // a part of the wing passes over or under the body
    ("high wing", |p| p.wings[0].position.z = 0.035),
    ("low wing", |p| p.wings[0].position.z = -0.04),
    ("at the thin end", |p| p.wings[0].position.x = 0.3),
];

#[test]
fn wings_and_bodies_share_their_edges() {
    for (name, change) in CASES {
        for flap in [0.0, 10.0] {
            let mut p = plane();
            change(&mut p);
            let m = mesh(&p, flap);
            assert!(m.loose_roots.is_empty(), "{name}, flap {flap}: not joined");
            let edges = edges(&m);
            // the wing is closed by the body, and the body by the root section
            let open = edges.values().filter(|e| e.0 == 1 && e.1 == 0).count();
            let joint = edges.values().filter(|e| e.0 == 1 && e.1 == 2).count();
            assert!(open == 0 && joint >= 14, "{name}, flap {flap}: {open} open and {joint} joined wing edges");
            let ends = edges.iter().filter(|(e, n)| n.1 % 2 == 1 && e.iter().any(|v| (v[1] as f64 * 1e-7).abs() > 0.01));
            assert_eq!(ends.count(), 0, "{name}, flap {flap}: hole in the body");
            assert!(edges.values().all(|e| e.1 != 2 || e.2 == 0), "{name}, flap {flap}: body panels face both ways");
            assert!(m.panels.iter().any(|p| p.covered) && m.panels.iter().all(|p| !p.covered || p.kind == PanelKind::Fuse));
        }
    }
}

/// Without the joint `PanelP1` gave 0.94 for most of these, -4.6 for the low
/// wing and 1.33 for the high one.
#[test]
fn a_body_changes_the_lift_as_in_the_vortex_lattice() {
    for (name, change) in CASES {
        let mut p = plane();
        change(&mut p);
        for flap in [0.0, 10.0] {
            let (panel, lattice) = (ratio(&p, Method::PanelP1, flap), ratio(&p, Method::Vlm2, flap));
            println!("{name}, flap {flap}: PanelP1 {panel:.3}, VLM2 {lattice:.3}");
            assert!((panel - lattice).abs() < 0.055, "{name}, flap {flap}: PanelP1 {panel}, VLM2 {lattice}");
        }
        let o = point(&p, Method::PanelP1, 0.0);
        assert!(o.cy.unwrap().abs() < 1e-7 && o.cr.unwrap().abs() < 1e-7, "{name}: CY {:?}, Cl {:?} without sideslip", o.cy, o.cr);
    }
}

/// The default pod ends inside the default tailplane, which is thicker.  The
/// body used to cut a notch into it.
#[test]
fn a_tail_swallows_the_end_of_a_thin_boom() {
    let mut p = Plane::default_plane("wing", "wing");
    let alone = point(&p, Method::PanelP1, 0.0);
    p.fuses.push(Fuse::default_pod());
    let m = mesh(&p, 0.0);
    assert!(m.loose_roots.is_empty() && m.carry.len() == 1);
    let body_end = m.panels.iter().filter(|q| q.kind == PanelKind::Fuse).map(|q| q.centre.x).fold(f64::MIN, f64::max);
    let tail = m.strips.iter().filter(|s| s.wing == 1).map(|s| (s.le.x, s.te_a.x)).fold((f64::MAX, f64::MIN), |a, b| (a.0.min(b.0), a.1.max(b.1)));
    assert!(body_end < tail.0 + 0.1 * (tail.1 - tail.0), "body panels to x = {body_end} in a tail from {} to {}", tail.0, tail.1);
    let with = point(&p, Method::PanelP1, 0.0);
    let root = |o: &PlaneOpp| o.strips.iter().filter(|s| s.wing == 1).map(|s| (s.span_pos.abs(), s.cl)).min_by(|a, b| a.0.total_cmp(&b.0)).unwrap().1;
    println!("CL {:.4} alone, {:.4} with the pod; tail root cl {:.4}, {:.4}", alone.cl, with.cl, root(&alone), root(&with));
    assert!((with.cl / alone.cl - 1.0).abs() < 0.03 && (root(&with) - root(&alone)).abs() < 0.03);
}

#[test]
fn a_root_beside_the_end_of_a_body_is_reported() {
    let mut p = plane();
    assert!(point(&p, Method::PanelP1, 0.0).warnings.iter().all(|w| !w.contains("could not join")));
    // the leading edge is ahead of the nose
    p.wings[0].position.x = -0.3;
    assert!(!mesh(&p, 0.0).loose_roots.is_empty());
    assert!(point(&p, Method::PanelP1, 0.0).warnings.iter().any(|w| w.contains("could not join 'wing' to 'Fuselage'")));
}

/// Flaps on hinges with sweep or dihedral moved apart at the centre line and at
/// section breaks, and each part shed a vortex there.
#[test]
fn deflected_flaps_stay_closed() {
    type Shape = fn(&mut Wing);
    let shapes: [(&str, Shape); 4] = [
        ("dihedral", |w| w.sections[0].dihedral = 6.0),
        ("sweep back", |w| w.sections[1].offset = 0.4),
        ("sweep forward", |w| w.sections[1].offset = -0.2),
        ("break", |w| {
            w.sections.insert(1, WingSection { dihedral: 8.0, ..section(0.4, 0.0) });
            w.sections[2].offset = 0.2;
        }),
    ];
    // the panels are on a thick section, so they give the flap more lift
    let gain = |p: &Plane| {
        let of = |method| point(p, method, 10.0).cl - point(p, method, 0.0).cl;
        of(Method::PanelP1) / of(Method::Vlm2)
    };
    let straight = gain(&Plane { fuses: vec![], ..plane() });
    for (name, change) in shapes {
        let mut p = Plane { fuses: vec![], ..plane() };
        change(&mut p.wings[0]);
        let m = mesh(&p, 10.0);
        for s in m.strips.windows(2) {
            assert!((s[0].te_b - s[1].te_a).norm() < 1e-9, "{name}: trailing edge open by {}", (s[0].te_b - s[1].te_a).norm());
        }
        let shaped = gain(&p);
        println!("{name}: flap lift over VLM2's {shaped:.3} (straight wing {straight:.3})");
        assert!((shaped / straight - 1.0).abs() < 0.03, "{name}: flap lift over VLM2's {shaped}, straight wing {straight}");
    }
}
