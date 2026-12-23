//! Foil input, properties and geometry operations: what they accept, what
//! they refuse, and that the reported numbers describe the shape.

use foiley_core::Progress;
use foiley_foil2d::analysis::{analyze, AnalysisSettings, Sweep};
use foiley_foil2d::Foil;

fn foil(code: &str) -> Foil {
    Foil::naca(code).unwrap()
}

fn scaled(f: &Foil, k: f64) -> Foil {
    let mut g = f.clone();
    g.x.iter_mut().for_each(|x| *x *= k);
    g.y.iter_mut().for_each(|y| *y *= k);
    g
}

fn e387() -> Foil {
    Foil::load(&std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../tests/data/foils/e387.dat")).unwrap()
}

/// The surface at a station is on its own side, also next to the nose.
#[test]
fn surface_inversion_stays_on_its_side() {
    let mut foils = vec![e387()];
    for code in ["63-206", "65-412", "63(2)-415", "2412", "23012", "64A210"] {
        foils.push(foil(code));
    }
    for f in foils {
        let f = f.normalized();
        let (xs, _, t) = f.camber_thickness(120);
        for (i, w) in t.windows(2).enumerate().take(20) {
            assert!(w[1] > w[0], "{}: thickness falls at x = {}", f.name, xs[i + 1]);
        }
        let (u, l) = f.surface_y(2.5e-4);
        assert!(u > 1e-4 && l < -1e-4, "{}: {u} {l}", f.name);
    }
}

#[test]
fn a_blend_keeps_the_nose() {
    let e = e387();
    let same = Foil::interpolate(&e, &foil("0012"), 0.0, "m").unwrap();
    assert!((same.props().le_radius / e.props().le_radius - 1.0).abs() < 0.02);
    let (a, b) = (foil("65-412"), foil("63-412"));
    let r = Foil::interpolate(&a, &b, 0.5, "m").unwrap().props().le_radius;
    let (ra, rb) = (a.props().le_radius, b.props().le_radius);
    assert!(r > 0.85 * ra.min(rb) && r < 1.15 * ra.max(rb), "{ra} {r} {rb}");
    for t in [-0.5, 3.0, f64::NAN] {
        assert!(Foil::interpolate(&a, &b, t, "m").is_err(), "{t}");
    }
}

#[test]
fn trailing_edge_angle_is_in_degrees() {
    // slope of the 4-digit thickness at the trailing edge: 2 atan(1.16925 * 0.12)
    let a = foil("0012").props().te_angle;
    assert!((a - 15.97).abs() < 0.6, "{a}");
}

#[test]
fn impossible_geometry_operations_are_errors() {
    let f = foil("2412");
    assert!(f.with_high_points(0.3, 0.9).is_err());
    assert!(f.with_high_points(0.65, 0.05).is_err());
    assert!(f.with_high_points(1.5, 0.3).is_err());
    assert!(f.with_te_gap(-0.01, 0.8).is_err());
    assert!(f.with_le_radius(-1.0, 0.1).is_err());
    assert!(f.with_le_radius(0.0, 0.1).is_err());
    assert!(f.scaled_tc(0.0, 1.0).is_err());
    assert!(f.with_flap(0.7, 0.5, 180.0).is_err());
    assert!(f.with_flap(0.7, 0.5, f64::NAN).is_err());
    // ordinary ones still work and do what they say
    for (xt, xc) in [(0.35, 0.45), (0.25, 0.35), (0.3, 0.4)] {
        let p = f.with_high_points(xt, xc).unwrap().props();
        assert!((p.x_thickness - xt).abs() < 0.05 && (p.x_camber - xc).abs() < 0.08, "{p:?}");
    }
    for code in ["2412", "0012", "63-206", "23012"] {
        for deg in [-40.0, -10.0, 5.0, 20.0, 60.0] {
            for y in [0.0, 0.5, 1.0] {
                foil(code).with_flap(0.75, y, deg).unwrap_or_else(|e| panic!("{code} {deg} {y}: {e}"));
            }
        }
        assert!((foil(code).with_te_gap(0.01, 0.8).unwrap().props().te_gap - 0.01).abs() < 1e-3);
        foil(code).with_le_radius(1.5, 0.1).unwrap();
        foil(code).scaled_tc(1.2, 1.0).unwrap();
    }
}

/// The reported thickness and camber are those of the contour.
#[test]
fn properties_of_flapped_foils_are_plausible() {
    let p = foil("6409").with_flap(0.95, 0.5, -30.0).unwrap().props();
    assert!((p.thickness - 0.09).abs() < 0.02 && p.camber.abs() < 0.1, "{p:?}");
}

#[test]
fn chords_near_one_are_scaled() {
    for code in ["2412", "2421", "0006", "4415"] {
        let f = foil(code);
        for k in [0.90, 0.93, 0.95, 0.96, 0.98, 1.02, 1.025, 1.035] {
            let g = Foil::from_dat(&scaled(&f, k).to_dat(), "x").unwrap();
            assert!((g.props().chord - 1.0).abs() < 2e-3, "{code} x{k}: {}", g.props().chord);
        }
        // deflected flaps shorten the chord, not the foil
        for deg in [-60.0, -30.0, -15.0, 8.0, 12.0, 25.0, 45.0] {
            for xh in [0.6, 0.75, 0.85] {
                let g = f.with_flap(xh, 0.5, deg).unwrap();
                let h = Foil::from_dat(&g.to_dat(), "x").unwrap();
                let hinge = (h.surface_y(0.5).0 - g.surface_y(0.5).0).abs();
                assert!(hinge < 4e-4, "{code} flap {deg} at {xh}: rescaled ({hinge})");
            }
        }
    }
}

#[test]
fn coordinate_files_that_are_not_foils_are_refused_and_variants_read() {
    let f = foil("2412");
    let pts: Vec<(f64, f64)> = f.x.iter().cloned().zip(f.y.iter().cloned()).collect();
    let close = |text: &str| {
        let g = Foil::from_dat(text, "x").unwrap_or_else(|e| panic!("{e}: {}", &text[..60]));
        let (a, b) = (g.props(), f.props());
        assert!((a.thickness - b.thickness).abs() < 1e-3 && (a.camber - b.camber).abs() < 1e-3, "{a:?}");
        g.name
    };
    let list = |sep: &str| pts.iter().map(|(x, y)| format!("{x:.6}{sep}{y:.6}\n")).collect::<String>();
    assert_eq!(close(&format!("\u{feff}Byte mark\n{}", list(" "))), "Byte mark");
    assert_eq!(close(&format!("! a comment\nName\n{}", list(", "))), "Name");
    // decimal commas
    close(&format!("Komma\n{}", list(" ").replace('.', ",")));
    close(&format!("Komma\n{}", list(";").replace('.', ",")));
    // a counting column
    close(&format!("Indexed\n{}", pts.iter().enumerate().map(|(i, (x, y))| format!("{} {x:.6} {y:.6}\n", i + 1)).collect::<String>()));
    // upper and lower surface from the leading edge, with and without counts
    let ile = f.le_index();
    let line = |p: &(f64, f64)| format!("{:.6} {:.6}\n", p.0, p.1);
    let up: String = pts[..=ile].iter().rev().map(line).collect();
    let lo: String = pts[ile..].iter().map(line).collect();
    close(&format!("Lednicer\n{}. {}.\n\n{up}\n{lo}", ile + 1, pts.len() - ile));
    close(&format!("No counts\n{up}\n{lo}"));
    // percent of chord, first point with integer coordinates
    let mut pc = scaled(&f, 100.0);
    (pc.x[0], pc.y[0]) = (100.0, 2.0);
    let g = Foil::from_dat(&pc.to_dat(), "x").unwrap();
    assert_eq!(g.n(), f.n());
    // shuffled points are not a contour
    let mut mixed = pts.clone();
    for i in (0..mixed.len() - 7).step_by(7) {
        mixed.swap(i, i + 7);
    }
    let text: String = mixed.iter().map(line).collect();
    assert!(Foil::from_dat(&format!("Shuffled\n{text}"), "x").is_err());
    // a plate without thickness is still a shape for the lattice methods
    let flat: String = (0..30).map(|i| format!("{} 0\n", 1.0 - i as f64 / 29.0)).chain((1..30).map(|i| format!("{} 0\n", i as f64 / 29.0))).collect();
    assert!(Foil::from_dat(&format!("Flat\n{flat}"), "x").is_ok());
}

/// Points XFoil converges at low Reynolds numbers are not given up early.
#[test]
fn low_reynolds_polar_keeps_the_stalled_points() {
    let st = AnalysisSettings { re: 5e4, ..Default::default() };
    let (p, _) = analyze(&foil("0012"), &st, &Sweep::Alpha { from: 0.0, to: 16.0, step: 1.0 }, &Progress::none()).unwrap();
    assert!(p.points.len() >= 16, "not converged: {:?}", p.failed);
}
