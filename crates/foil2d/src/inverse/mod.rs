//! Inverse design (XFoil QDES mixed-inverse and MDES full-inverse) as plain
//! functions: get the surface-speed distribution, modify it, and solve for
//! the airfoil that produces it.  Runs the XFoil engine's own routines.

mod circle;
pub mod mdes;
pub mod qdes;

use crate::foil::{Foil, Paneling};
use crate::xfoil::{XFoil, DTOR};
use crate::FoilError;
use serde::{Deserialize, Serialize};
use std::panic::{catch_unwind, AssertUnwindSafe};

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize, Default)]
pub enum InverseMode {
    /// QDES: modify a segment of the surface; the rest is kept
    #[default]
    Mixed,
    /// MDES: conformal-mapping full inverse over the whole surface
    Full,
}

impl InverseMode {
    pub fn label(self) -> &'static str {
        match self {
            InverseMode::Mixed => "Mixed inverse (QDES): change one segment",
            InverseMode::Full => "Full inverse (MDES): whole surface",
        }
    }
}

/// Inviscid surface speed Q/Vinf at the design points.
#[derive(Clone, Debug, Default, Serialize, Deserialize)]
pub struct SpeedDist {
    /// chordwise position of each point (x/c)
    pub x: Vec<f64>,
    /// normalised arc length (0 upper TE .. 1 lower TE)
    pub s: Vec<f64>,
    /// speed (positive on the upper surface in XFoil's convention)
    pub q: Vec<f64>,
    /// arc position of the leading edge
    pub s_le: f64,
    pub alpha: f64,
    pub cl: f64,
}

impl SpeedDist {
    pub fn is_upper(&self, i: usize) -> bool {
        self.s[i] < self.s_le
    }
}

/// A change to the target speed distribution.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
pub struct Modification {
    pub x_from: f64,
    pub x_to: f64,
    pub upper: bool,
    pub kind: ModKind,
}

#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
pub enum ModKind {
    /// multiply the speed by a factor (blended at the segment ends)
    Scale(f64),
    /// add a smooth bump of `amplitude` (Q/Vinf) centred in the segment
    Bump(f64),
    /// smooth the speed in the segment (moving average)
    Smooth,
}

/// The engine state of an inverse design: XFoil and the QDES / MDES arrays.
struct Design {
    xf: XFoil,
    q: qdes::QdesState,
    m: mdes::MdesState,
}

/// Run `f` on the design, turning a numerical panic into an error.
fn guarded(d: &mut Design, f: impl FnOnce(&mut Design)) -> Result<(), FoilError> {
    let _q = crate::quiet_scope();
    catch_unwind(AssertUnwindSafe(|| f(d))).map_err(|_| FoilError::Geometry("the inverse solver failed for this target (try a gentler modification)".into()))
}

/// The inviscid point at `alpha`, then QDES or MDES entered on it.
fn enter(foil: &Foil, alpha: f64, mode: InverseMode, pan: &Paneling) -> Result<Design, FoilError> {
    let mut xf = foil.engine(pan)?;
    xf.verbose = false;
    let mut d = Design { xf, q: Default::default(), m: Default::default() };
    guarded(&mut d, |d| {
        let xf = &mut d.xf;
        // OPER ALFA
        xf.adeg = alpha;
        xf.alfa = DTOR * alpha;
        xf.lalfa = true;
        xf.qinf = 1.0;
        xf.specal();
        if (xf.alfa - xf.awake).abs() > 1.0e-5 {
            xf.lwake = false;
        }
        if (xf.alfa - xf.avisc).abs() > 1.0e-5 || (xf.minf - xf.mvisc).abs() > 1.0e-5 {
            xf.lvconv = false;
        }
        xf.fcpmin();
        match mode {
            InverseMode::Mixed => qdes::enter(&mut d.xf, &mut d.q),
            InverseMode::Full => mdes::enter(&mut d.xf, &mut d.q, &mut d.m),
        }
    })?;
    if d.q.nsp < 10 {
        return Err(FoilError::Geometry("could not initialise the speed distribution".into()));
    }
    Ok(d)
}

fn dist_of(d: &Design, alpha: f64) -> SpeedDist {
    let q = &d.q;
    let n = q.nsp;
    SpeedDist { x: q.xspoc[1..=n].to_vec(), s: q.sspec[1..=n].to_vec(), q: q.qspec[1][1..=n].to_vec(), s_le: q.ssple, alpha, cl: d.xf.cl }
}

/// Current inviscid speed distribution of `foil` at `alpha` (degrees).
pub fn speed_distribution(foil: &Foil, alpha: f64, mode: InverseMode, pan: &Paneling) -> Result<SpeedDist, FoilError> {
    let d = enter(foil, alpha, mode, pan)?;
    Ok(dist_of(&d, alpha))
}

/// Apply a modification; returns the new target and the modified index range.
pub fn modify(d: &SpeedDist, m: &Modification) -> (Vec<f64>, Option<(usize, usize)>) {
    let (lo, hi) = (m.x_from.min(m.x_to), m.x_from.max(m.x_to));
    let idx: Vec<usize> = (0..d.q.len()).filter(|&i| d.is_upper(i) == m.upper && d.x[i] >= lo && d.x[i] <= hi).collect();
    let mut q = d.q.clone();
    if idx.len() < 2 {
        return (q, None);
    }
    let (i1, i2) = (*idx.first().unwrap(), *idx.last().unwrap());
    let w = |x: f64| {
        // smooth window: 0 at the ends, 1 in the middle
        let t = ((x - lo) / (hi - lo).max(1e-12)).clamp(0.0, 1.0);
        (std::f64::consts::PI * t).sin().powi(2)
    };
    match m.kind {
        ModKind::Scale(f) => {
            for &i in &idx {
                q[i] *= 1.0 + (f - 1.0) * w(d.x[i]);
            }
        }
        ModKind::Bump(a) => {
            for &i in &idx {
                q[i] += a * w(d.x[i]) * q[i].signum();
            }
        }
        ModKind::Smooth => {
            for _ in 0..3 {
                let cur = q.clone();
                for &i in &idx[1..idx.len() - 1] {
                    q[i] = 0.25 * cur[i - 1] + 0.5 * cur[i] + 0.25 * cur[i + 1];
                }
            }
        }
    }
    (q, Some((i1.min(i2) + 1, i1.max(i2) + 1)))
}

/// Solve for the airfoil producing `target` (same points as the
/// distribution).  Mixed mode only changes the segment `seg` (1-based
/// indices from [`modify`]).  Returns the foil and the speeds it achieves.
pub fn solve(foil: &Foil, alpha: f64, mode: InverseMode, pan: &Paneling, target: &[f64], seg: Option<(usize, usize)>, iterations: usize) -> Result<(Foil, SpeedDist), FoilError> {
    let mut d = enter(foil, alpha, mode, pan)?;
    let n = d.q.nsp;
    if target.len() != n {
        return Err(FoilError::Geometry(format!("target has {} points, expected {n}", target.len())));
    }
    if target.iter().any(|v| !v.is_finite()) {
        return Err(FoilError::Geometry("target speed contains NaN".into()));
    }
    d.q.qspec[1][1..=n].copy_from_slice(&target[..n]);
    match mode {
        InverseMode::Mixed => {
            let (i1, i2) = seg.ok_or_else(|| FoilError::Geometry("mixed inverse needs a modified segment".into()))?;
            let mut r = Ok(false);
            guarded(&mut d, |d| {
                // QDES re-entered, MARK i1 i2, EXEC n
                qdes::enter(&mut d.xf, &mut d.q);
                qdes::iqsget(&mut d.q, &[i1 as i64, i2 as i64]);
                r = qdes::exec(&mut d.xf, &mut d.q, iterations.max(1) as i64);
            })?;
            if !r.map_err(|e| FoilError::Geometry(e.into()))? {
                return Err(FoilError::Geometry(format!("the mixed inverse did not converge in {} iterations: use more iterations, a gentler change, or a segment that ends before the trailing edge", iterations.max(1))));
            }
        }
        InverseMode::Full => guarded(&mut d, |d| {
            // the mapping coefficients of the target, EXEC, then PANE to
            // make the new buffer foil the current one
            d.m.cncalc(&d.q.qspec[1], false);
            mdes::exec(&mut d.xf, &mut d.m);
            d.xf.pangen(false);
        })?,
    }
    let xf = &d.xf;
    let nn = xf.n;
    let x: Vec<f64> = xf.x[1..=nn].to_vec();
    let y: Vec<f64> = xf.y[1..=nn].to_vec();
    if x.iter().chain(&y).any(|v| !v.is_finite()) {
        return Err(FoilError::Geometry("inverse design diverged".into()));
    }
    let mut f = Foil::new(format!("{} inv", foil.name), x, y)?;
    crate::gen::check_contour(&f, "inverse design")?;
    f.note = format!("{} at alpha {alpha:.2}", mode.label());
    let q = match mode {
        InverseMode::Mixed => SpeedDist { q: d.q.qspec[0][1..=n].to_vec(), ..dist_of(&d, alpha) },
        InverseMode::Full => speed_distribution(&f, alpha, mode, pan)?,
    };
    Ok((f, q))
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn mixed_inverse_changes_segment() {
        let f = Foil::naca("0012").unwrap();
        let pan = Paneling::default();
        let d = speed_distribution(&f, 2.0, InverseMode::Mixed, &pan).unwrap();
        assert!(d.q.len() > 100);
        let m = Modification { x_from: 0.3, x_to: 0.8, upper: true, kind: ModKind::Scale(0.95) };
        let (t, seg) = modify(&d, &m);
        let (g, _) = solve(&f, 2.0, InverseMode::Mixed, &pan, &t, seg, 10).unwrap();
        // slower upper surface in the segment -> foil changes there
        let (yu0, _) = f.surface_y(0.55);
        let (yu1, _) = g.surface_y(0.55);
        assert!((yu1 - yu0).abs() > 1e-4, "{yu0} -> {yu1}");
        let (_, yl0) = f.surface_y(0.5);
        let (_, yl1) = g.surface_y(0.5);
        assert!((yl1 - yl0).abs() < 2e-3, "lower surface should be nearly unchanged");
    }
    #[test]
    fn full_inverse_runs() {
        let f = Foil::naca("2412").unwrap();
        let pan = Paneling::default();
        let d = speed_distribution(&f, 3.0, InverseMode::Full, &pan).unwrap();
        let m = Modification { x_from: 0.2, x_to: 0.7, upper: false, kind: ModKind::Bump(0.03) };
        let (t, _) = modify(&d, &m);
        let (g, got) = solve(&f, 3.0, InverseMode::Full, &pan, &t, None, 1).unwrap();
        // the lower surface moves, and the new foil has the target speeds
        assert!((g.surface_y(0.45).1 - f.surface_y(0.45).1).abs() > 2e-3);
        assert_eq!(got.q.len(), t.len());
        let worst = |q: &[f64]| (0..t.len()).filter(|&i| (0.05..0.95).contains(&d.x[i])).map(|i| (q[i] - t[i]).abs()).fold(0.0, f64::max);
        assert!(worst(&d.q) > 0.029 && worst(&got.q) < 0.01, "{} {}", worst(&d.q), worst(&got.q));
        // an unchanged target gives the foil back
        let (same, _) = solve(&f, 3.0, InverseMode::Full, &pan, &d.q, None, 1).unwrap();
        for x in [0.1, 0.3, 0.6, 0.9] {
            let (a, b) = (same.surface_y(x), f.surface_y(x));
            assert!((a.0 - b.0).abs() < 1e-3 && (a.1 - b.1).abs() < 1e-3, "{x}: {a:?} {b:?}");
        }
    }
    #[test]
    fn mixed_inverse_that_diverges_is_an_error() {
        let f = Foil::naca("63-206").unwrap();
        let pan = Paneling::default();
        let d = speed_distribution(&f, 2.0, InverseMode::Mixed, &pan).unwrap();
        let (t, seg) = modify(&d, &Modification { x_from: 0.5, x_to: 1.0, upper: true, kind: ModKind::Scale(0.95) });
        assert!(solve(&f, 2.0, InverseMode::Mixed, &pan, &t, seg, 10).is_err());
        let (t, seg) = modify(&d, &Modification { x_from: 0.2, x_to: 0.7, upper: true, kind: ModKind::Scale(0.95) });
        assert!(solve(&f, 2.0, InverseMode::Mixed, &pan, &t, seg, 1).is_err());
        assert!(solve(&f, 2.0, InverseMode::Mixed, &pan, &t, seg, 10).is_ok());
    }
}
