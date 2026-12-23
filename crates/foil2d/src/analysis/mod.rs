//! 2D analysis: XFoil operating points and polars with progress reporting,
//! cancellation, panic isolation and automatic convergence recovery.
//!
//! Recovery strategy for a point that fails to converge (or produces NaN,
//! or panics inside the engine):
//!
//! 1. re-initialise the boundary layer from the inviscid solution and
//!    retry with twice the iteration limit;
//! 2. march to the target from the last converged point (or from the
//!    nearest easy point) in 2, then 4 sub-steps;
//! 3. give up on this point, record it in `FoilPolar::failed`, rebuild a
//!    clean engine state and carry on with the next point.
//!
//! Sweeps start at the point nearest zero lift and march outwards in both
//! directions, so every point warm-starts from a converged neighbour on the
//! attached-flow branch.  Long sweeps are split into independent chunks that
//! run on separate threads (each chunk again marching away from zero).

mod run;

pub use run::*;

use crate::foil::{node_hash, Foil, NodeInput};
use crate::polar::{FoilPoint, FoilPolar};
use crate::FoilError;
use crate::sweep::{polar_point, solve_point};
use crate::xfoil::{XFoil, DTOR};
use foiley_core::Progress;
use rayon::prelude::*;
use serde::{Deserialize, Serialize};
use std::panic::{catch_unwind, AssertUnwindSafe};

/// One swept value and its converged point (with detail), if any.
type SweepValue = (f64, Option<(FoilPoint, Option<PointDetail>)>);

/// How Re and Mach vary along a polar (XFoil polar types plus xflr5's
/// type 4 fixed-alpha and type 6 flap-sweep polars).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Default, Serialize, Deserialize)]
pub enum PolarType {
    /// Type 1: fixed Re and Mach (fixed chord and speed).
    #[default]
    FixedSpeed,
    /// Type 2: Re*sqrt(CL) and M*sqrt(CL) fixed (fixed wing loading).
    FixedLift,
    /// Type 3: Re*CL fixed (rubber chord).
    RubberChord,
    /// Type 4: fixed alpha, sweep Re.
    FixedAlpha,
    /// Type 6: fixed alpha and Re, sweep trailing-edge flap deflection.
    FlapSweep,
}

impl PolarType {
    pub fn number(self) -> u8 {
        match self {
            PolarType::FixedSpeed => 1,
            PolarType::FixedLift => 2,
            PolarType::RubberChord => 3,
            PolarType::FixedAlpha => 4,
            PolarType::FlapSweep => 6,
        }
    }
    pub fn label(self) -> &'static str {
        match self {
            PolarType::FixedSpeed => "Type 1 - fixed speed (Re, M constant)",
            PolarType::FixedLift => "Type 2 - fixed lift (Re*sqrt(CL) constant)",
            PolarType::RubberChord => "Type 3 - rubber chord (Re*CL constant)",
            PolarType::FixedAlpha => "Type 4 - fixed alpha, sweep Re",
            PolarType::FlapSweep => "Type 6 - fixed alpha, sweep flap angle",
        }
    }
    pub const ALL: [PolarType; 5] = [PolarType::FixedSpeed, PolarType::FixedLift, PolarType::RubberChord, PolarType::FixedAlpha, PolarType::FlapSweep];
}

/// What to sweep.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub enum Sweep {
    /// angle of attack, degrees (first, last, step)
    Alpha { from: f64, to: f64, step: f64 },
    /// lift coefficient
    Cl { from: f64, to: f64, step: f64 },
    /// Reynolds number at fixed alpha (type 4)
    Re { from: f64, to: f64, step: f64 },
    /// flap deflection in degrees at fixed alpha (type 6)
    Flap { from: f64, to: f64, step: f64 },
    /// explicit list of angles of attack
    AlphaList(Vec<f64>),
}

impl Sweep {
    /// The spec values, in sweep order.
    pub fn values(&self) -> Vec<f64> {
        let range = |a: f64, b: f64, s: f64| -> Vec<f64> {
            let s = if s == 0.0 { 1.0 } else { s.abs() };
            let n = ((b - a).abs() / s + 0.5).floor() as usize;
            let dir = if b >= a { 1.0 } else { -1.0 };
            (0..=n.min(100_000)).map(|i| a + dir * s * i as f64).collect()
        };
        match self {
            Sweep::Alpha { from, to, step } | Sweep::Cl { from, to, step } | Sweep::Re { from, to, step } | Sweep::Flap { from, to, step } => range(*from, *to, *step),
            Sweep::AlphaList(v) => v.clone(),
        }
    }
    /// Refuse values no solver can take and lists that `values` would cut.
    pub fn validate(&self) -> Result<(), String> {
        match self {
            Sweep::Alpha { from, to, step } | Sweep::Cl { from, to, step } | Sweep::Re { from, to, step } | Sweep::Flap { from, to, step } => {
                if !(from.is_finite() && to.is_finite() && step.is_finite()) {
                    return Err(format!("the sweep {from}:{to}:{step} must be made of finite numbers"));
                }
                if *step == 0.0 && from != to {
                    return Err(format!("the sweep {from}:{to} needs a step other than 0"));
                }
                if *step != 0.0 && ((to - from) / step).abs() > 100_000.0 {
                    return Err(format!("the sweep {from}:{to}:{step} has more than 100000 points"));
                }
            }
            Sweep::AlphaList(v) => {
                if let Some(a) = v.iter().find(|a| !a.is_finite()) {
                    return Err(format!("{a} is not an angle of attack"));
                }
            }
        }
        Ok(())
    }
    pub fn is_alpha(&self) -> bool {
        matches!(self, Sweep::Alpha { .. } | Sweep::AlphaList(_))
    }
}

/// All 2D analysis parameters.  Stored with every polar so results are
/// reproducible from the polar alone.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct AnalysisSettings {
    pub polar_type: PolarType,
    /// Reynolds number (type 1); Re*sqrt(CL) (type 2); Re*CL (type 3)
    pub re: f64,
    /// Mach number (or M*sqrt(CL) for type 2)
    pub mach: f64,
    /// e^N transition criterion (9 = average wind tunnel, 11-12 = quiet free air, 4-6 = turbulent)
    pub ncrit: f64,
    /// bottom-surface Ncrit (XFoil 6.99 VPAR NB); None: `ncrit` on both
    /// surfaces.  The three 6.99 controls below are left out of the JSON at
    /// their defaults, so older settings (and their hashes) are unchanged.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub ncrit_bot: Option<f64>,
    /// wake length behind the trailing edge, chords (XFoil 6.99 VPAR WAKE)
    #[serde(skip_serializing_if = "is_default_wake_length")]
    pub wake_length: f64,
    /// wake inverse dissipation-length factor (XFoil 6.99 VPAR LAG, third constant)
    #[serde(skip_serializing_if = "is_default_wake_dissipation")]
    pub wake_dissipation: f64,
    /// forced transition (trip) location x/c, upper surface (1 = free)
    pub xtr_top: f64,
    /// forced transition location x/c, lower surface (1 = free)
    pub xtr_bot: f64,
    /// viscous (boundary layer) or inviscid analysis
    pub viscous: bool,
    /// fixed alpha for type 4 / type 6 polars, degrees
    pub alpha_fixed: f64,
    /// flap hinge for type 6 polars (x/c, y/t)
    pub flap_hinge: (f64, f64),
    /// Newton iteration limit per point (XFoil ITER, default 100)
    pub max_iter: usize,
    /// viscous acceleration parameter (XFoil VACC, default 0.01)
    pub vaccel: f64,
    /// panel nodes: PANGEN repaneling (XFoil PANE) or the input
    /// coordinates as they are (XFoil LOAD + PCOP)
    pub paneling: NodeInput,
    /// recover unconverged points (re-init BL, sub-stepping)
    pub recover: bool,
    /// start sweeps from the point nearest zero lift and march outwards
    pub from_zero: bool,
    /// run long sweeps in parallel chunks (results then agree with the
    /// sequential sweep to the Newton tolerance, not bit-for-bit)
    pub parallel: bool,
    /// discard converged points with CD below this value (0 = keep all)
    pub min_cd: f64,
    /// moment reference point (x/c, y/c)
    pub cm_ref: (f64, f64),
    /// store Cp and boundary-layer distributions for every point
    pub keep_details: bool,
}

impl Default for AnalysisSettings {
    fn default() -> Self {
        AnalysisSettings {
            polar_type: PolarType::FixedSpeed,
            re: 1.0e6,
            mach: 0.0,
            ncrit: 9.0,
            ncrit_bot: None,
            wake_length: DEFAULT_WAKE_LENGTH,
            wake_dissipation: DEFAULT_WAKE_DISSIPATION,
            xtr_top: 1.0,
            xtr_bot: 1.0,
            viscous: true,
            alpha_fixed: 0.0,
            flap_hinge: (0.75, 0.5),
            max_iter: 100,
            vaccel: 0.01,
            paneling: NodeInput::default(),
            recover: true,
            from_zero: true,
            parallel: true,
            min_cd: 0.0,
            cm_ref: (0.25, 0.0),
            keep_details: false,
        }
    }
}

const DEFAULT_WAKE_LENGTH: f64 = 1.0;
const DEFAULT_WAKE_DISSIPATION: f64 = 0.9;
fn is_default_wake_length(v: &f64) -> bool {
    *v == DEFAULT_WAKE_LENGTH
}
fn is_default_wake_dissipation(v: &f64) -> bool {
    *v == DEFAULT_WAKE_DISSIPATION
}

impl AnalysisSettings {
    /// The bottom Ncrit when it differs from `ncrit`: a bottom value equal
    /// to the top one is the same analysis as none.
    pub fn bottom_ncrit(&self) -> Option<f64> {
        self.ncrit_bot.filter(|&n| n != self.ncrit)
    }

    /// Check inputs and explain problems in plain words.
    pub fn validate(&self) -> Result<(), String> {
        if self.viscous && !(self.re > 1.0e3 && self.re < 1.0e10) {
            return Err(format!("Reynolds number {} is out of the supported range 1e3..1e10", self.re));
        }
        // unused without a boundary layer, but stored with the polar
        if !(self.re >= 0.0 && self.re.is_finite()) {
            return Err(format!("{} is not a Reynolds number", self.re));
        }
        if !(0.0..0.95).contains(&self.mach) {
            return Err(format!("Mach {} must be in 0..0.95 (XFoil is a subsonic code)", self.mach));
        }
        if !(0.1..=20.0).contains(&self.ncrit) {
            return Err(format!("Ncrit {} should be between 0.1 and 20 (9 is the usual value)", self.ncrit));
        }
        if let Some(n) = self.ncrit_bot.filter(|n| !(0.1..=20.0).contains(n)) {
            return Err(format!("bottom Ncrit {n} should be between 0.1 and 20"));
        }
        if !(1.0..=20.0).contains(&self.wake_length) {
            return Err(format!("wake length {} must be 1..20 chords", self.wake_length));
        }
        if !(0.01..=10.0).contains(&self.wake_dissipation) {
            return Err(format!("wake dissipation factor {} must be 0.01..10 (XFoil default 0.9)", self.wake_dissipation));
        }
        for (n, v) in [("top", self.xtr_top), ("bottom", self.xtr_bot)] {
            if !(0.0..=1.0).contains(&v) {
                return Err(format!("forced transition {n} x/c = {v} must be between 0 and 1"));
            }
        }
        if self.max_iter == 0 || self.max_iter > 10_000 {
            return Err("iteration limit must be 1..10000".into());
        }
        Ok(())
    }

    /// A descriptive name like "T1_Re1.000_M0.00_N9.0".
    pub fn polar_name(&self) -> String {
        let t = self.polar_type.number();
        let mut s = match self.polar_type {
            PolarType::FixedAlpha => format!("T4_a{:.2}_M{:.2}", self.alpha_fixed, self.mach),
            PolarType::FlapSweep => format!("T6_a{:.2}_Re{:.3}", self.alpha_fixed, self.re / 1e6),
            _ => format!("T{t}_Re{:.3}_M{:.2}", self.re / 1e6, self.mach),
        };
        if self.viscous {
            s.push_str(&format!("_N{:.1}", self.ncrit));
            if let Some(n) = self.bottom_ncrit() {
                s.push_str(&format!("_NB{n:.1}"));
            }
            if self.xtr_top < 1.0 || self.xtr_bot < 1.0 {
                s.push_str(&format!("_trip{:.2}-{:.2}", self.xtr_top, self.xtr_bot));
            }
        } else {
            s.push_str("_inviscid");
        }
        s
    }
}

/// Surface distributions of one solved operating point.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct PointDetail {
    pub point: FoilPoint,
    /// panel node x, y
    pub x: Vec<f64>,
    pub y: Vec<f64>,
    /// inviscid and viscous Cp at the nodes
    pub cp_inv: Vec<f64>,
    pub cp_visc: Vec<f64>,
    /// boundary layers: upper, lower, wake
    pub top: BlSide,
    pub bot: BlSide,
    pub wake: BlSide,
}

/// Boundary-layer quantities along one side, from the stagnation point.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct BlSide {
    pub x: Vec<f64>,
    /// arc length from stagnation point
    pub s: Vec<f64>,
    /// edge velocity Ue/Vinf
    pub ue: Vec<f64>,
    /// displacement thickness / c
    pub dstar: Vec<f64>,
    /// momentum thickness / c
    pub theta: Vec<f64>,
    /// shape factor H = d*/theta
    pub h: Vec<f64>,
    /// skin friction coefficient
    pub cf: Vec<f64>,
    /// amplification ratio N (laminar) / sqrt(max shear coeff) (turbulent)
    pub n_or_ctau: Vec<f64>,
}

fn extract_detail(xf: &XFoil, p: FoilPoint) -> PointDetail {
    let n = xf.n;
    let mut d = PointDetail { point: p, x: xf.x[1..=n].to_vec(), y: xf.y[1..=n].to_vec(), cp_inv: xf.cpi[1..=n].to_vec(), ..Default::default() };
    d.cp_visc = if xf.lvisc { xf.cpv[1..=n].to_vec() } else { d.cp_inv.clone() };
    if xf.lvisc && xf.lvconv {
        let qinf2 = 0.5 * xf.qinf * xf.qinf;
        let side = |is: usize, from: usize, to: usize| -> BlSide {
            let mut b = BlSide::default();
            for ibl in from..=to {
                let ip = xf.ipan[is][ibl];
                if ip == 0 || ip > n + xf.nw {
                    continue;
                }
                b.x.push(xf.x[ip]);
                b.s.push(xf.xssi[is][ibl]);
                b.ue.push(xf.uedg[is][ibl] / xf.qinf);
                b.dstar.push(xf.dstr[is][ibl]);
                b.theta.push(xf.thet[is][ibl]);
                let th = xf.thet[is][ibl];
                b.h.push(if th > 0.0 { xf.dstr[is][ibl] / th } else { 0.0 });
                b.cf.push(xf.tau[is][ibl] / qinf2);
                b.n_or_ctau.push(xf.ctau[is][ibl]);
            }
            b
        };
        d.top = side(1, 2, xf.iblte[1]);
        d.bot = side(2, 2, xf.iblte[2]);
        if xf.nbl[2] > xf.iblte[2] {
            d.wake = side(2, xf.iblte[2] + 1, xf.nbl[2]);
        }
    }
    d
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn naca0012_polar() {
        let f = Foil::naca("0012").unwrap();
        let st = AnalysisSettings { re: 1e6, ..Default::default() };
        let p = Progress::new();
        let (pol, _) = analyze(&f, &st, &Sweep::Alpha { from: -4.0, to: 10.0, step: 1.0 }, &p).unwrap();
        assert!(pol.points.len() >= 14, "{} points, failed {:?}", pol.points.len(), pol.failed);
        let p0 = pol.at_alpha(0.0).unwrap().0;
        assert!(p0.cl.abs() < 1e-3);
        assert!((p0.cd - 0.0054).abs() < 0.0008, "cd0 = {}", p0.cd);
        let p5 = pol.at_alpha(5.0).unwrap().0;
        assert!((p5.cl - 0.55).abs() < 0.05, "cl5 = {}", p5.cl);
        assert!((p.fraction() - 1.0).abs() < 1e-9);
        assert!((pol.cl_alpha().unwrap() - 0.11).abs() < 0.01);
    }
    #[test]
    fn hard_sweep_recovers_and_cancels() {
        let f = Foil::naca("4412").unwrap();
        let st = AnalysisSettings { re: 2e5, ..Default::default() };
        let p = Progress::new();
        let (pol, _) = analyze(&f, &st, &Sweep::Alpha { from: -6.0, to: 18.0, step: 0.5 }, &p).unwrap();
        assert!(pol.points.len() > 40, "{} ok, failed {:?}", pol.points.len(), pol.failed);
        let c = Progress::new();
        c.cancel();
        assert!(matches!(analyze(&f, &st, &Sweep::Alpha { from: 0.0, to: 5.0, step: 1.0 }, &c), Err(FoilError::Cancelled)));
    }
    #[test]
    fn cl_sweep_and_type2_and_type4() {
        let f = Foil::naca("2412").unwrap();
        let st = AnalysisSettings { re: 5e5, ..Default::default() };
        let (pol, _) = analyze(&f, &st, &Sweep::Cl { from: 0.2, to: 1.0, step: 0.2 }, &Progress::none()).unwrap();
        assert_eq!(pol.points.len(), 5, "{:?}", pol.failed);
        assert!((pol.points[2].cl - 0.6).abs() < 1e-3);
        let st2 = AnalysisSettings { polar_type: PolarType::FixedLift, re: 3e5, ..Default::default() };
        let (pol2, _) = analyze(&f, &st2, &Sweep::Alpha { from: 1.0, to: 6.0, step: 1.0 }, &Progress::none()).unwrap();
        // Re = Re*sqrt(CL) / sqrt(CL)
        let q = pol2.points.last().unwrap();
        assert!((q.re - 3e5 / q.cl.sqrt()).abs() / q.re < 0.01, "{q:?}");
        let st4 = AnalysisSettings { polar_type: PolarType::FixedAlpha, alpha_fixed: 3.0, ..Default::default() };
        let (pol4, _) = analyze(&f, &st4, &Sweep::Re { from: 2e5, to: 1e6, step: 2e5 }, &Progress::none()).unwrap();
        assert_eq!(pol4.points.len(), 5);
        assert!(pol4.points[0].cd > pol4.points[4].cd);
    }
    #[test]
    fn detail_and_inviscid() {
        let f = Foil::naca("0012").unwrap();
        let d = analyze_point(&f, &AnalysisSettings::default(), 4.0, true, &Progress::none()).unwrap().unwrap();
        assert!(d.top.x.len() > 20 && d.bot.x.len() > 20 && !d.wake.x.is_empty());
        assert!(d.point.xtr_top < d.point.xtr_bot);
        let cl = inviscid_cl(&f, 5.0).unwrap();
        assert!((cl - 0.6).abs() < 0.05, "{cl}");
    }
    #[test]
    fn analyze_points_matches_analyze_point() {
        let f = Foil::naca("2412").unwrap();
        let st = AnalysisSettings::default();
        let specs = [(1.1e5, 0.9, false), (1.8e5, 0.5, false), (2.8e5, 0.2, false), (3.0e4, 12.0, true)];
        let pts = analyze_points(&f, &st, &specs, &Progress::none()).unwrap();
        assert_eq!(pts.len(), specs.len());
        for (&(re, val, is_alpha), got) in specs.iter().zip(&pts) {
            let single = analyze_point(&f, &AnalysisSettings { re, ..st.clone() }, val, is_alpha, &Progress::none()).unwrap().map(|d| d.point);
            assert_eq!(got.is_some(), single.is_some(), "parity mismatch at Re {re} val {val} is_alpha {is_alpha}");
            if let (Some(got), Some(single)) = (got, single) {
                assert!((got.cd - single.cd).abs() < 1e-8, "cd {} vs {}", got.cd, single.cd);
                assert!((got.alpha - single.alpha).abs() < 1e-7, "alpha {} vs {}", got.alpha, single.alpha);
            }
        }
        // Order independence (reversed specs yield the same results)
        let mut rev = specs;
        rev.reverse();
        let rev_pts = analyze_points(&f, &st, &rev, &Progress::none()).unwrap();
        for (a, b) in pts.iter().zip(rev_pts.iter().rev()) {
            assert_eq!(a.is_some(), b.is_some());
            if let (Some(a), Some(b)) = (a, b) {
                assert!((a.cd - b.cd).abs() < 1e-12);
            }
        }
        // Prompt cancellation
        let c = Progress::new();
        c.cancel();
        assert!(matches!(analyze_points(&f, &st, &specs, &c), Err(FoilError::Cancelled)));
    }
}
