//! Planes written for AVL behave in AVL (its port here) as they do in Foiley,
//! and AVL files that Foiley did not write import completely.
use foiley_aero3d::avl::{self, AvlLattice, AvlSolution, AvlState, AvlSystem};
use foiley_aero3d::export::{avl as write_avl, import_avl};
use foiley_aero3d::{FoilDb, Plane, Wing, WingKind, WingSection};
use foiley_core::{Progress, Vec3};
use foiley_foil2d::Foil;

fn db() -> FoilDb {
    let mut db = FoilDb::new();
    db.add_foil(&Foil::naca("0012").unwrap());
    db
}

fn plane(wings: Vec<Wing>) -> Plane {
    let mut p = Plane::default_plane("NACA 0012", "NACA 0012");
    p.wings = wings;
    p.fuses.clear();
    p
}

fn wing(name: &str, kind: WingKind, span: f64) -> Wing {
    let mut w = Wing::new(name, kind, vec![WingSection::new(0.0, 0.2, 0.0, "NACA 0012"), WingSection::new(span, 0.2, 0.0, "NACA 0012")]);
    for s in &mut w.sections {
        (s.nx, s.ny) = (5, 12);
    }
    w
}

fn solve(p: &Plane, alpha_deg: f64) -> AvlSolution {
    let text = write_avl(p, &db(), 0.0);
    let lat = AvlLattice::build(&avl::parse_avl(&text, None).unwrap(), None).unwrap();
    AvlSystem::build(lat, &Progress::none()).unwrap().evaluate(&AvlState { alpha_deg, ..Default::default() })
}

/// A wing that has to be written as two surfaces still is one wing.
#[test]
fn split_wings_stay_joined() {
    let whole = solve(&plane(vec![wing("w", WingKind::Main, 1.0)]), 5.0);
    let mut offset = wing("w", WingKind::Main, 1.0);
    offset.position.y = 0.3;
    let p = plane(vec![offset]);
    assert_eq!(write_avl(&p, &db(), 0.0).matches("SURFACE").count(), 2);
    let split = solve(&p, 5.0);
    assert!((split.cl / whole.cl - 1.0).abs() < 2e-3, "CL {} in halves, {} whole", split.cl, whole.cl);
}

/// The tilt of a vertical fin about y does not turn it out of the stream.
#[test]
fn a_tilted_fin_has_no_incidence() {
    let mut fin = wing("fin", WingKind::Fin, 0.3);
    (fin.two_sided, fin.rx, fin.ry) = (false, 90.0, 5.0);
    fin.position = Vec3::new(1.0, 0.0, 0.0);
    let cy = |fin: &Wing| solve(&plane(vec![wing("w", WingKind::Main, 1.0), fin.clone()]), 0.0).cy;
    assert!(cy(&fin).abs() < 1e-6, "CY {}", cy(&fin));
    // turning it about z does
    (fin.ry, fin.rz) = (0.0, 5.0);
    let turned = cy(&fin);
    assert!(turned.abs() > 5e-3, "CY {turned}");
    // the left half turned up is the same fin
    let mut left = fin.clone();
    (left.left_half, left.rx) = (true, -90.0);
    assert!((cy(&left) - turned).abs() < 1e-9, "{} vs {turned}", cy(&left));
}

/// Sections without an aerofoil, controls with gains and leading-edge devices.
#[test]
fn files_from_elsewhere_import_completely() {
    let text = "Order\n0.0\n0 0 0\n1 0.25 2\n0.1 0 0\nSURFACE\nWing\n8 1\nYDUPLICATE\n0.0\nSECTION\n0 0 0 0.3 0 10 1\nCONTROL\nslat 1 -0.2 0 0 0 1\nCONTROL\nail 2 0.7 0 0 0 -1\nSECTION\n0.05 1 0.1 0.2 0 10 1\nCONTROL\nslat 1 -0.2 0 0 0 1\nCONTROL\nail 2 0.7 0 0 0 -1\n";
    let imp = import_avl(text, &[]).unwrap();
    let r = &imp.report;
    let plate = imp.foils.iter().find(|f| f.name == "flat plate").expect("a foil for the sections");
    assert_eq!(plate.hinge, Some((0.7, 0.5)));
    assert!(imp.plane.foil_names().iter().all(|n| imp.foils.iter().any(|f| &f.name == n)));
    assert_eq!(r.approximated.iter().filter(|e| e.reason.contains("flat plates")).count(), 1, "{}", r.text());
    assert!(r.approximated.iter().any(|e| e.item == "CONTROL 'ail' gain -2") && r.approximated.iter().any(|e| e.item == "CONTROL 'ail' gain 2"), "{}", r.text());
    assert!(r.skipped.iter().any(|e| e.item.contains("slat") && e.reason.contains("leading-edge")), "{}", r.text());
    assert!(imp.mixing.iter().all(|m| m.0 == "ail"));
}
