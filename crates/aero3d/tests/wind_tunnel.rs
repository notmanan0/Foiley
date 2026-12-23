//! NACA Report 530, Table VI (p. 444), full-scale rectangular wing.
//! https://ntrs.nasa.gov/citations/19930091603
//! Table VI gives tunnel-corrected finite-span alpha and CL and reports Cm
//! about the measured aerodynamic center. Figure 4 gives test 42-2's speed.

use foiley_core::{Progress, Vec3};
use foiley_foil2d::Foil;
use foiley_aero3d::analysis::{Range, RefDims};
use foiley_aero3d::geom::{Fuse, FuseFrame, Inertia};
use foiley_aero3d::{run_polar, FoilDb, Method, Plane, PlanePolarDef, PolarKind, Wing, WingKind, WingSection};

// (finite-wing alpha in degrees, CL, Cm about the reported aerodynamic center)
const MEASUREMENTS: [(f64, f64, f64); 5] = [
    (-2.6, -0.1, -0.005),
    (0.3, 0.1, -0.006),
    (3.1, 0.3, -0.006),
    (5.8, 0.5, -0.008),
    (8.4, 0.7, -0.008),
];

#[test]
fn naca_23012_full_scale_wing() {
    let foot = 0.3048;
    let chord = 6.0 * foot;
    let half_span = 18.0 * foot;
    let speed = 85.5 * foot;
    let foil = Foil::naca("23012").unwrap();
    let mut db = FoilDb::new();
    db.add_foil(&foil);
    let mut root = WingSection::new(0.0, chord, 0.0, &foil.name);
    root.nx = 12;
    root.ny = 18;
    let tip = WingSection::new(half_span, chord, 0.0, &foil.name);
    let wing = Wing::new("NACA tunnel model", WingKind::Main, vec![root, tip]);
    let plane = Plane { name: foil.name, description: String::new(), wings: vec![wing], fuses: vec![], point_masses: vec![] };

    // The report gives x forward and y upward from quarter chord (p. 438).
    // Foiley's origin is the root leading edge, with x aft and z upward.
    let reference = Vec3::new((0.25 - 0.0191) * chord, 0.0, 0.0887 * chord);
    let mut def = PlanePolarDef {
        kind: PolarKind::List,
        viscous: false,
        list: MEASUREMENTS.iter().map(|&(alpha, _, _)| (alpha, 0.0, speed)).collect(),
        // A positive placeholder mass selects this reference in a prescribed-speed run.
        inertia: Some(Inertia { mass: 1.0, cog: reference, ..Default::default() }),
        ..Default::default()
    };
    // Per-method absolute regression limits for this mesh and attached-flow range.
    // The experimental Cm precision is +/-0.003; the solvers have larger errors.
    for (method, cl_limit, cm_limit) in [
        (Method::Vlm2, 0.020, 0.013),
        (Method::PanelP1, 0.065, 0.020),
    ] {
        def.method = method;
        let polar = run_polar(&plane, &db, &def, &Progress::none(), &|_| {}).unwrap();
        assert_eq!(polar.points.len(), MEASUREMENTS.len(), "{method:?}: {:?}", polar.failed);
        for (point, (alpha, cl, cm)) in polar.points.iter().zip(MEASUREMENTS) {
            assert_eq!(point.alpha, alpha);
            println!("{method:?}, {alpha:5.1} deg: CL {:.4} (tunnel {cl:.3}), Cm {:.4} (tunnel {cm:.3})", point.cl, point.cm);
            assert!((point.cl - cl).abs() < cl_limit, "{method:?}, alpha {alpha}: CL {} vs {cl}", point.cl);
            assert!(point.cm < 0.0 && (point.cm - cm).abs() < cm_limit, "{method:?}, alpha {alpha}: Cm {} vs {cm}", point.cm);
        }
    }
}

/// NACA Report 540, Table V (p. 29): slope of the lift curve of a rectangular
/// NACA 0012 wing, 5 by 30 inches, with a round fuselage on its chord line.
/// https://ntrs.nasa.gov/citations/19930091613
///
/// The fuselage is 20.156 inches long with a section of 9.29 square inches (p. 4).
/// Its ordinates are not used here: the shape between the ends is a guess.
#[test]
fn naca_0012_wing_with_a_round_fuselage() {
    // per degree: wing alone, and with the quarter chord this far ahead of the
    // fuselage's quarter point, in chords (combinations 1, 3, 7, 11 and 13)
    const ALONE: f64 = 0.077;
    const TUNNEL: [(f64, f64); 5] = [(0.64, 0.078), (0.25, 0.079), (0.0, 0.080), (-0.25, 0.081), (-0.75, 0.082)];
    let foil = Foil::naca("0012").unwrap();
    let mut db = FoilDb::new();
    db.add_foil(&foil);
    let (length, radius) = (20.156 / 5.0, (9.29 / std::f64::consts::PI).sqrt() / 5.0);
    let plane = |ahead: Option<f64>, nx: usize, ny: usize| {
        let root = WingSection { nx, ny, ..WingSection::new(0.0, 1.0, 0.0, &foil.name) };
        let wing = Wing::new("wing", WingKind::Main, vec![root, WingSection::new(3.0, 1.0, 0.0, &foil.name)]);
        let fuses = ahead.map(|d| {
            let frames = (0..=24).map(|k| {
                let t = 0.5 * (1.0 - (std::f64::consts::PI * k as f64 / 24.0).cos());
                let w: f64 = if t < 0.4 { (1.0 - (1.0 - t / 0.4).powi(2)).sqrt() } else { 1.0 - ((t - 0.4) / 0.6).powi(2) };
                let r = radius * w.max(0.02);
                FuseFrame { x: t * length, z: 0.0, half_width: r, half_height: r }
            });
            Fuse { position: Vec3::new(0.25 + d - 0.25 * length, 0.0, 0.0), frames: frames.collect(), nx: 30, nh: 8, mass: 0.0, ..Fuse::default_pod() }
        });
        Plane { name: "NACA 540".into(), description: String::new(), wings: vec![wing], fuses: fuses.into_iter().collect(), point_masses: vec![] }
    };
    // Cylinder theory gives 1.07: potential flow has no boundary layer at the
    // junction.  VLM2 gave 1.21 when the body's upwash also reached the wing
    // inside it, and PanelP1 0.84 to 0.91 when the wing's circulation stopped at
    // the body.  PanelP1 still moves by some percent with the position of the
    // trailing edge on the body's panels, which do not meet the wing's edge to edge.
    for (method, (nx, ny), limit) in [(Method::Vlm2, (4, 11), 0.08), (Method::PanelP1, (6, 12), 0.11)] {
        let def = PlanePolarDef { method, viscous: false, range: Range { from: 2.0, to: 2.0, step: 1.0 }, reference: RefDims::Custom { area: 6.0, span: 6.0, chord: 1.0 }, ..Default::default() };
        let cl = |ahead| run_polar(&plane(ahead, nx, ny), &db, &def, &Progress::none(), &|_| {}).unwrap().points[0].cl;
        let alone = cl(None);
        for (ahead, slope) in TUNNEL {
            let (ratio, tunnel) = (cl(Some(ahead)) / alone, slope / ALONE);
            println!("{method:?}, wing {ahead:5.2} ahead: {ratio:.3} times the wing alone (tunnel {tunnel:.3})");
            assert!((ratio - tunnel).abs() < limit, "{method:?}, wing {ahead} ahead: {ratio} vs {tunnel}");
        }
    }
}
