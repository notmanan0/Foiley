//! NACA 6- and 6A-series thickness forms from the tabulated epsilon and
//! psi conformal-mapping functions (NACA456).

use super::naca6_data;
use super::spline;
use crate::FoilError;
use std::f64::consts::PI;

/// The eight NACA 6- and 6A-series thickness families.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum SixFamily {
    S63,
    S64,
    S65,
    S66,
    S67,
    A63,
    A64,
    A65,
}

impl SixFamily {
    pub const ALL: [SixFamily; 8] = [SixFamily::S63, SixFamily::S64, SixFamily::S65, SixFamily::S66, SixFamily::S67, SixFamily::A63, SixFamily::A64, SixFamily::A65];

    pub(super) fn index(self) -> usize {
        self as usize
    }
    /// "63", "64A", ...
    pub fn label(self) -> &'static str {
        ["63", "64", "65", "66", "67", "63A", "64A", "65A"][self.index()]
    }
    /// A-series (straight aft surfaces, used with the modified a=0.8 mean line).
    pub fn is_a(self) -> bool {
        self.index() >= 5
    }
    pub(super) fn from_digit(d: u32, a_series: bool) -> Option<SixFamily> {
        use SixFamily::*;
        Some(match (d, a_series) {
            (3, false) => S63,
            (4, false) => S64,
            (5, false) => S65,
            (6, false) => S66,
            (7, false) => S67,
            (3, true) => A63,
            (4, true) => A64,
            (5, true) => A65,
            _ => return None,
        })
    }
    /// NACA456 `ScaleFactor`: polynomial in t/c giving the starting scale of
    /// the epsilon and psi functions.
    pub(super) fn scale_guess(self, t: f64) -> f64 {
        const C: [[f64; 5]; 8] = [
            [0.0, 8.1827699, 1.3776209, -0.092851684, 7.5942563],
            [0.0, 4.6535511, 1.038063, -1.5041794, 4.7882784],
            [0.0, 6.5718716, 0.49376292, 0.7319794, 1.9491474],
            [0.0, 6.7581414, 0.19253769, 0.81282621, 0.85202897],
            [0.0, 6.627289, 0.098965859, 0.96759774, 0.90537584],
            [0.0, 8.1845925, 1.0492569, 1.31150930, 4.4515579],
            [0.0, 8.2125018, 0.76855961, 1.4922345, 3.6130133],
            [0.0, 8.2514822, 0.46569361, 1.50113018, 2.0908904],
        ];
        C[self.index()].iter().rev().fold(0.0, |acc, c| acc * t + c)
    }
}

/// A 6-series thickness form: the conformal map of a circle through the
/// scaled epsilon and psi functions, splined around the contour.
pub(super) struct SixForm {
    pub(super) s: Vec<f64>,
    pub(super) x: Vec<f64>,
    pub(super) y: Vec<f64>,
    pub(super) xp: Vec<f64>,
    pub(super) yp: Vec<f64>,
}

/// (x, half-thickness) of the 201 mapped points (leading to trailing edge)
/// for epsilon and psi scaled by `sf` (NACA456 `SetSixDigitPoints`).
pub(super) fn six_points(family: SixFamily, sf: f64) -> (Vec<f64>, Vec<f64>) {
    let eps = naca6_data::eps(family.index());
    let psi = naca6_data::psi(family.index());
    let zeta = |i: usize| {
        let phi = PI * i as f64 / 200.0;
        let r = (sf * psi[i]).exp();
        let th = phi - sf * eps[i];
        ((r + 1.0 / r) * th.cos(), (r - 1.0 / r) * th.sin())
    };
    let z0 = zeta(0);
    let zn = zeta(200);
    let d = ((zn.0 - z0.0).powi(2) + (zn.1 - z0.1).powi(2)).sqrt();
    (0..201)
        .map(|i| {
            let z = zeta(i);
            ((z0.0 - z.0) / d, (z.1 - z0.1) / d)
        })
        .unzip()
}

/// Maximum of the tabulated half-thickness, refined by a parabola through
/// the three points around the peak.
pub(super) fn peak(y: &[f64]) -> f64 {
    let (i, _) = y.iter().enumerate().fold((0, f64::MIN), |b, (i, &v)| if v > b.1 { (i, v) } else { b });
    if i == 0 || i + 1 >= y.len() {
        return y[i];
    }
    let (a, b, c) = (y[i - 1], y[i], y[i + 1]);
    let den = a - 2.0 * b + c;
    if den >= 0.0 {
        return b;
    }
    let d = 0.5 * (a - c) / den;
    b - 0.25 * (a - c) * d
}

impl SixForm {
    pub(super) fn new(family: SixFamily, t: f64) -> Result<SixForm, FoilError> {
        // NACA456 starts from a fitted scale factor; like NASA's NACA6 we
        // then iterate the scale until the maximum thickness is t exactly.
        let mut sf = family.scale_guess(t);
        let (mut xt, mut yt) = six_points(family, sf);
        for _ in 0..50 {
            let ratio = t / (2.0 * peak(&yt));
            if !ratio.is_finite() || ratio <= 0.0 {
                return Err(FoilError::Geometry(format!("NACA {} thickness form does not reach t/c {t}", family.label())));
            }
            if (ratio - 1.0).abs() < 1e-12 {
                break;
            }
            sf *= ratio;
            (xt, yt) = six_points(family, sf);
        }
        if (2.0 * peak(&yt) - t).abs() > 1e-9 || xt.windows(2).any(|w| w[1] <= w[0]) {
            return Err(FoilError::Geometry(format!("NACA {} thickness form could not be scaled to t/c {t}", family.label())));
        }
        // contour from the trailing edge over the upper side to the leading
        // edge and back along the lower side (NACA456 ParametrizeAirfoil)
        let mut x: Vec<f64> = xt.iter().rev().cloned().collect();
        let mut y: Vec<f64> = yt.iter().rev().cloned().collect();
        x.extend_from_slice(&xt[1..]);
        y.extend(yt[1..].iter().map(|v| -v));
        let mut s = vec![0.0; x.len()];
        for k in 1..x.len() {
            s[k] = s[k - 1] + ((x[k] - x[k - 1]).powi(2) + (y[k] - y[k - 1]).powi(2)).sqrt();
        }
        let xp = spline::fmm_slopes(&s, &x);
        let yp = spline::fmm_slopes(&s, &y);
        Ok(SixForm { s, x, y, xp, yp })
    }

    pub(super) fn half_thickness(&self, xs: &[f64]) -> Result<Vec<f64>, FoilError> {
        let lo = 200;
        let (s, x, xp) = (&self.s[lo..], &self.x[lo..], &self.xp[lo..]);
        xs.iter()
            .map(|&xc| {
                let xc = xc.clamp(0.0, 1.0);
                let u = spline::solve(s, x, xp, xc).ok_or_else(|| FoilError::Geometry(format!("6-series thickness: no point at x/c {xc}")))?;
                // the closed trailing edge can come out as -1e-12
                Ok((-spline::eval(&self.s, &self.y, &self.yp, u).0).max(0.0))
            })
            .collect()
    }
}
