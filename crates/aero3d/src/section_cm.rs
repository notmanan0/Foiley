//! Pitching moment of an airfoil section in potential flow.
//!
//! The lattice and the panels already carry the moment of the camber and of a
//! deflected flap.  A 2D polar's Cm holds that moment too, so only the
//! difference between the two, the effect of the boundary layer, may be added
//! to the potential loads.

use crate::foildb::{FamilyKey, FoilDb, FoilShape};
use crate::FamilyId;
use foiley_core::interp::lerp_table;
use foiley_core::{Progress, DEG};
use foiley_foil2d::analysis::{analyze_points, AnalysisSettings};
use foiley_foil2d::{Foil, FoilPoint};

/// Cm about the quarter chord against CL.
#[derive(Clone, Debug, Default)]
pub struct PotentialCm {
    cl: Vec<f64>,
    cm: Vec<f64>,
}

impl PotentialCm {
    /// The section of a polar family at its flap angle and Mach number: its
    /// contour for the panel method (`thick`), its mean line for the lattices.
    /// A foil that is not loaded is a flat plate, as in the mesh.
    pub fn of(db: &FoilDb, id: FamilyId, thick: bool) -> PotentialCm {
        let family = db.family(id);
        let Some(shape) = db.shape(&family.foil) else { return PotentialCm::default() };
        let contour = if thick { of_contour(&shape, &family.key) } else { None };
        contour.unwrap_or_else(|| PotentialCm { cl: vec![0.0], cm: vec![mean_line_cm(&shape, family.key.flap_deg) / (1.0 - family.key.mach.powi(2)).max(0.01).sqrt()] })
    }

    pub fn at(&self, cl: f64) -> f64 {
        lerp_table(&self.cl, &self.cm, cl)
    }
}

/// Cm of a polar point about the quarter chord, from the family's own reference.
pub fn about_quarter_chord(p: &FoilPoint, key: &FamilyKey) -> f64 {
    p.cm - p.cl * (key.mom_ref_x - 0.25)
}

/// Thin-airfoil theory: Cm = -1/2 int s (cos t - cos 2t) dt, with s the mean
/// line's slope at x = (1 - cos t) / 2.  A flap turns the slope as it turns
/// the normals of the lattice's flap panels.
fn mean_line_cm(shape: &FoilShape, flap_deg: f64) -> f64 {
    let hinge = shape.hinge.map(|h| h.0).filter(|_| flap_deg != 0.0);
    let mut xs = shape.xs.clone();
    if let Some(h) = hinge {
        xs.insert(xs.partition_point(|&x| x < h), h);
    }
    let integral = |x: f64| {
        let t = (1.0 - 2.0 * x).clamp(-1.0, 1.0).acos();
        t.sin() - 0.5 * (2.0 * t).sin()
    };
    let part = |w: &[f64]| {
        let (a, b) = (w[0], w[1]);
        if b - a < 1e-12 {
            return 0.0;
        }
        let turn = if hinge.is_some_and(|h| a >= h) { flap_deg * DEG } else { 0.0 };
        let slope = (((shape.camber_at(b) - shape.camber_at(a)) / (b - a)).atan() - turn).sin();
        slope * (integral(b) - integral(a))
    };
    -0.5 * xs.windows(2).map(part).sum::<f64>()
}

/// Inviscid XFOIL solutions of the contour over the angles of a 2D polar.
fn of_contour(shape: &FoilShape, key: &FamilyKey) -> Option<PotentialCm> {
    let n = shape.xs.len();
    let upper = (0..n).rev().map(|i| (shape.xs[i], shape.upper[i]));
    let lower = (1..n).map(|i| (shape.xs[i], shape.lower[i]));
    let (x, y) = upper.chain(lower).unzip();
    let mut foil = Foil::new("section", x, y).ok()?;
    if let (Some((xh, yh)), true) = (shape.hinge, key.flap_deg != 0.0) {
        foil = foil.with_flap(xh, yh, key.flap_deg).ok()?;
    }
    let settings = AnalysisSettings { viscous: false, mach: key.mach, ..Default::default() };
    let specs: Vec<(f64, f64, bool)> = (-4..=5).map(|k| (1e6, 4.0 * k as f64, true)).collect();
    let points = analyze_points(&foil, &settings, &specs, &Progress::none()).ok()?;
    let (cl, cm): (Vec<f64>, Vec<f64>) = points.into_iter().flatten().map(|p| (p.cl, p.cm)).unzip();
    (cl.len() > 1 && cl.windows(2).all(|w| w[0] < w[1])).then_some(PotentialCm { cl, cm })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn mean_lines_match_thin_airfoil_theory() {
        // NACA 4-digit mean line m = 0.02, p = 0.4: Cm = -0.0531 (Abbott and von Doenhoff)
        let mut shape = FoilShape::from_foil(&Foil::naca("2412").unwrap());
        assert!((mean_line_cm(&shape, 0.0) + 0.0531).abs() < 5e-4, "{}", mean_line_cm(&shape, 0.0));
        // plain flap (Glauert): dCm/d(delta) = -1/2 sin th (1 - cos th), th the hinge's angle from the nose
        shape = FoilShape::from_foil(&Foil::naca("0012").unwrap());
        shape.hinge = Some((0.75, 0.5));
        let th = (1.0f64 - 1.5).acos();
        let want = -0.5 * th.sin() * (1.0 - th.cos()) * (5.0 * DEG).sin();
        assert!((mean_line_cm(&shape, 5.0) - want).abs() < 1e-5, "{} vs {want}", mean_line_cm(&shape, 5.0));
        assert!((mean_line_cm(&shape, -5.0) + want).abs() < 1e-5);
    }

    #[test]
    fn contour_cm_is_xfoils() {
        let mut db = FoilDb::new();
        let foil = Foil::naca("4412").unwrap();
        db.add_foil(&foil);
        let key = FamilyKey { foil_geom_hash: foil.geom_hash(), polar_type: 1, mach: 0.0, ncrit: 9.0, ncrit_bot: None, xtr_top: 1.0, xtr_bot: 1.0, flap_deg: 0.0, mom_ref_x: 0.25 };
        let table = of_contour(&db.shape(&foil.name).unwrap(), &key).unwrap();
        let settings = AnalysisSettings { viscous: false, ..Default::default() };
        for p in analyze_points(&foil, &settings, &[(1e6, 1.0, true), (1e6, 6.0, true)], &Progress::none()).unwrap() {
            let p = p.unwrap();
            assert!((table.at(p.cl) - p.cm).abs() < 5e-4, "CL {}: {} vs {}", p.cl, table.at(p.cl), p.cm);
        }
        // a polar with its Cm about mid-chord
        let about = |x: f64| analyze_points(&foil, &AnalysisSettings { cm_ref: (x, 0.0), ..settings.clone() }, &[(1e6, 6.0, true)], &Progress::none()).unwrap()[0].unwrap();
        let (mid, quarter) = (about(0.5), about(0.25));
        let moved = about_quarter_chord(&mid, &FamilyKey { mom_ref_x: 0.5, ..key });
        // (lift is normal to the wind, not to the chord)
        assert!((moved - quarter.cm).abs() < 0.01 * quarter.cl * 0.25, "{moved} vs {}", quarter.cm);
        assert!((mid.cm - quarter.cm).abs() > 0.1);
    }
}
