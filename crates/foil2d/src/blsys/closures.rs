//! Boundary-layer closure relations (BLKIN/BLVAR helpers of xblsys.f):
//! shape parameters, skin friction, dissipation, and the transition
//! amplification rate DAMPL / DAMPL2.


// ---------------------------------------------------------------------------
// Correlations (pure functions)
// ---------------------------------------------------------------------------

/// Kinematic shape parameter (Whitfield). Returns (hk, hk_h, hk_msq).
#[inline]
pub fn hkin(h: f64, msq: f64) -> (f64, f64, f64) {
    let den = 1.0 + 0.113 * msq;
    let hk = (h - 0.29 * msq) / den;
    let hk_h = 1.0 / den;
    let hk_msq = (-0.29 - 0.113 * hk) / den;
    (hk, hk_h, hk_msq)
}

/// Laminar dissipation function. Returns (di, di_hk, di_rt).
#[inline]
pub fn dil(hk: f64, rt: f64) -> (f64, f64, f64) {
    let (di, di_hk);
    if hk < 4.0 {
        di = (0.00205 * (4.0 - hk).powf(5.5) + 0.207) / rt;
        di_hk = (-0.00205 * 5.5 * (4.0 - hk).powf(4.5)) / rt;
    } else {
        let hkb = hk - 4.0;
        let den = 1.0 + 0.02 * hkb * hkb;
        di = (-0.0016 * hkb * hkb / den + 0.207) / rt;
        di_hk = (-0.0016 * 2.0 * hkb * (1.0 / den - 0.02 * hkb * hkb / (den * den))) / rt;
    }
    (di, di_hk, -di / rt)
}

/// Laminar wake dissipation function.
#[inline]
pub fn dilw(hk: f64, rt: f64) -> (f64, f64, f64) {
    let (hs, hs_hk, hs_rt, _) = hsl(hk, rt, 0.0);
    let rcd = 1.10 * (1.0 - 1.0 / hk).powi(2) / hk;
    let rcd_hk = -1.10 * (1.0 - 1.0 / hk) * 2.0 / (hk * hk * hk) - rcd / hk;
    let di = 2.0 * rcd / (hs * rt);
    let di_hk = 2.0 * rcd_hk / (hs * rt) - (di / hs) * hs_hk;
    let di_rt = -di / rt - (di / hs) * hs_rt;
    (di, di_hk, di_rt)
}

/// Laminar H* correlation. Returns (hs, hs_hk, hs_rt, hs_msq).
#[inline]
pub fn hsl(hk: f64, _rt: f64, _msq: f64) -> (f64, f64, f64, f64) {
    let (hs, hs_hk);
    if hk < 4.35 {
        let tmp = hk - 4.35;
        let hp1 = hk + 1.0;
        hs = 0.0111 * tmp * tmp / hp1 - 0.0278 * tmp * tmp * tmp / hp1 + 1.528
            - 0.0002 * (tmp * hk) * (tmp * hk);
        hs_hk = 0.0111 * (2.0 * tmp - tmp * tmp / hp1) / hp1
            - 0.0278 * (3.0 * tmp * tmp - tmp * tmp * tmp / hp1) / hp1
            - 0.0002 * 2.0 * tmp * hk * (tmp + hk);
    } else {
        hs = 0.015 * (hk - 4.35).powi(2) / hk + 1.528;
        hs_hk = 0.015 * 2.0 * (hk - 4.35) / hk - 0.015 * (hk - 4.35).powi(2) / (hk * hk);
    }
    (hs, hs_hk, 0.0, 0.0)
}

/// Laminar skin friction (Falkner-Skan). Returns (cf, cf_hk, cf_rt, cf_msq).
#[inline]
pub fn cfl(hk: f64, rt: f64, _msq: f64) -> (f64, f64, f64, f64) {
    let (cf, cf_hk);
    if hk < 5.5 {
        let tmp = (5.5 - hk).powi(3) / (hk + 1.0);
        cf = (0.0727 * tmp - 0.07) / rt;
        cf_hk = (-0.0727 * tmp * 3.0 / (5.5 - hk) - 0.0727 * tmp / (hk + 1.0)) / rt;
    } else {
        let tmp = 1.0 - 1.0 / (hk - 4.5);
        cf = (0.015 * tmp * tmp - 0.07) / rt;
        cf_hk = (0.015 * tmp * 2.0 / (hk - 4.5).powi(2)) / rt;
    }
    (cf, cf_hk, -cf / rt, 0.0)
}

/// Turbulent H* correlation. Returns (hs, hs_hk, hs_rt, hs_msq).
#[inline]
pub fn hst(hk: f64, rt: f64, msq: f64) -> (f64, f64, f64, f64) {
    const HSMIN: f64 = 1.500;
    const DHSINF: f64 = 0.015;
    let (ho, ho_rt) = if rt > 400.0 {
        (3.0 + 400.0 / rt, -400.0 / (rt * rt))
    } else {
        (4.0, 0.0)
    };
    let (rtz, rtz_rt) = if rt > 200.0 { (rt, 1.0) } else { (200.0, 0.0) };
    let (mut hs, mut hs_hk, mut hs_rt);
    if hk < ho {
        let hr = (ho - hk) / (ho - 1.0);
        let hr_hk = -1.0 / (ho - 1.0);
        let hr_rt = (1.0 - hr) / (ho - 1.0) * ho_rt;
        let a = 2.0 - HSMIN - 4.0 / rtz;
        hs = a * hr * hr * 1.5 / (hk + 0.5) + HSMIN + 4.0 / rtz;
        hs_hk = -a * hr * hr * 1.5 / ((hk + 0.5) * (hk + 0.5)) + a * hr * 2.0 * 1.5 / (hk + 0.5) * hr_hk;
        hs_rt = a * hr * 2.0 * 1.5 / (hk + 0.5) * hr_rt
            + (hr * hr * 1.5 / (hk + 0.5) - 1.0) * 4.0 / (rtz * rtz) * rtz_rt;
    } else {
        let grt = rtz.ln();
        let hdif = hk - ho;
        let rtmp = hk - ho + 4.0 / grt;
        let htmp = 0.007 * grt / (rtmp * rtmp) + DHSINF / hk;
        let htmp_hk = -0.014 * grt / (rtmp * rtmp * rtmp) - DHSINF / (hk * hk);
        let htmp_rt = -0.014 * grt / (rtmp * rtmp * rtmp) * (-ho_rt - 4.0 / (grt * grt) / rtz * rtz_rt)
            + 0.007 / (rtmp * rtmp) / rtz * rtz_rt;
        hs = hdif * hdif * htmp + HSMIN + 4.0 / rtz;
        hs_hk = hdif * 2.0 * htmp + hdif * hdif * htmp_hk;
        hs_rt = hdif * hdif * htmp_rt - 4.0 / (rtz * rtz) * rtz_rt + hdif * 2.0 * htmp * (-ho_rt);
    }
    let fm = 1.0 + 0.014 * msq;
    hs = (hs + 0.028 * msq) / fm;
    hs_hk /= fm;
    hs_rt /= fm;
    let hs_msq = 0.028 / fm - 0.014 * hs / fm;
    (hs, hs_hk, hs_rt, hs_msq)
}

/// Turbulent skin friction (Coles). Returns (cf, cf_hk, cf_rt, cf_msq).
#[inline]
// 2.3026 is the Fortran literal; LN_10 would change the result bits
#[allow(clippy::approx_constant)]
pub fn cft(hk: f64, rt: f64, msq: f64, cffac: f64) -> (f64, f64, f64, f64) {
    const GAM: f64 = 1.4;
    let gm1 = GAM - 1.0;
    let fc = (1.0 + 0.5 * gm1 * msq).sqrt();
    let grt = (rt / fc).ln().max(3.0);
    let gex = -1.74 - 0.31 * hk;
    let arg = (-1.33 * hk).max(-20.0);
    let thk = (4.0 - hk / 0.875).tanh();
    let cfo = cffac * 0.3 * arg.exp() * (grt / 2.3026).powf(gex);
    let cf = (cfo + 1.1e-4 * (thk - 1.0)) / fc;
    let cf_hk = (-1.33 * cfo - 0.31 * (grt / 2.3026).ln() * cfo - 1.1e-4 * (1.0 - thk * thk) / 0.875) / fc;
    let cf_rt = gex * cfo / (fc * grt) / rt;
    let cf_msq = gex * cfo / (fc * grt) * (-0.25 * gm1 / (fc * fc)) - 0.25 * gm1 * cf / (fc * fc);
    (cf, cf_hk, cf_rt, cf_msq)
}

/// Density shape parameter (Whitfield). Returns (hc, hc_hk, hc_msq).
#[inline]
pub fn hct(hk: f64, msq: f64) -> (f64, f64, f64) {
    let hc = msq * (0.064 / (hk - 0.8) + 0.251);
    let hc_hk = msq * (-0.064 / ((hk - 0.8) * (hk - 0.8)));
    let hc_msq = 0.064 / (hk - 0.8) + 0.251;
    (hc, hc_hk, hc_msq)
}

/// Envelope e^n amplification rate. Returns (ax, ax_hk, ax_th, ax_rt).
#[inline]
// 2.3025851 is the Fortran literal; LN_10 would change the result bits
#[allow(clippy::approx_constant)]
pub fn dampl(hk: f64, th: f64, rt: f64) -> (f64, f64, f64, f64) {
    const DGR: f64 = 0.08;
    let hmi = 1.0 / (hk - 1.0);
    let hmi_hk = -hmi * hmi;
    let aa = 2.492 * hmi.powf(0.43);
    let aa_hk = (aa / hmi) * 0.43 * hmi_hk;
    let bb = (14.0 * hmi - 9.24).tanh();
    let bb_hk = (1.0 - bb * bb) * 14.0 * hmi_hk;
    let grcrit = aa + 0.7 * (bb + 1.0);
    let grc_hk = aa_hk + 0.7 * bb_hk;
    let gr = rt.log10();
    let gr_rt = 1.0 / (2.3025851 * rt);
    if gr < grcrit - DGR {
        return (0.0, 0.0, 0.0, 0.0);
    }
    let rnorm = (gr - (grcrit - DGR)) / (2.0 * DGR);
    let rn_hk = -grc_hk / (2.0 * DGR);
    let rn_rt = gr_rt / (2.0 * DGR);
    let (rfac, rfac_hk, rfac_rt) = if rnorm >= 1.0 {
        (1.0, 0.0, 0.0)
    } else {
        let rfac = 3.0 * rnorm * rnorm - 2.0 * rnorm * rnorm * rnorm;
        let rfac_rn = 6.0 * rnorm - 6.0 * rnorm * rnorm;
        (rfac, rfac_rn * rn_hk, rfac_rn * rn_rt)
    };
    let arg = 3.87 * hmi - 2.52;
    let arg_hk = 3.87 * hmi_hk;
    let ex = (-arg * arg).exp();
    let ex_hk = ex * (-2.0 * arg * arg_hk);
    let dadr = 0.028 * (hk - 1.0) - 0.0345 * ex;
    let dadr_hk = 0.028 - 0.0345 * ex_hk;
    let af = -0.05 + 2.7 * hmi - 5.5 * hmi * hmi + 3.0 * hmi * hmi * hmi;
    let af_hmi = 2.7 - 11.0 * hmi + 9.0 * hmi * hmi;
    let af_hk = af_hmi * hmi_hk;
    let ax = (af * dadr / th) * rfac;
    let ax_hk = (af_hk * dadr / th + af * dadr_hk / th) * rfac + (af * dadr / th) * rfac_hk;
    let ax_th = -ax / th;
    let ax_rt = (af * dadr / th) * rfac_rt;
    (ax, ax_hk, ax_th, ax_rt)
}

/// Modified envelope e^n amplification rate (with separated-profile correction).
#[inline]
// 2.3025851 is the Fortran literal; LN_10 would change the result bits
#[allow(clippy::approx_constant)]
pub fn dampl2(hk: f64, th: f64, rt: f64) -> (f64, f64, f64, f64) {
    const DGR: f64 = 0.08;
    const HK1: f64 = 3.5;
    const HK2: f64 = 4.0;
    let hmi = 1.0 / (hk - 1.0);
    let hmi_hk = -hmi * hmi;
    let aa = 2.492 * hmi.powf(0.43);
    let aa_hk = (aa / hmi) * 0.43 * hmi_hk;
    let bb = (14.0 * hmi - 9.24).tanh();
    let bb_hk = (1.0 - bb * bb) * 14.0 * hmi_hk;
    let grc = aa + 0.7 * (bb + 1.0);
    let grc_hk = aa_hk + 0.7 * bb_hk;
    let gr = rt.log10();
    let gr_rt = 1.0 / (2.3025851 * rt);
    let (mut ax, mut ax_hk, mut ax_th, mut ax_rt);
    if gr < grc - DGR {
        ax = 0.0;
        ax_hk = 0.0;
        ax_th = 0.0;
        ax_rt = 0.0;
    } else {
        let rnorm = (gr - (grc - DGR)) / (2.0 * DGR);
        let rn_hk = -grc_hk / (2.0 * DGR);
        let rn_rt = gr_rt / (2.0 * DGR);
        let (rfac, rfac_hk, rfac_rt) = if rnorm >= 1.0 {
            (1.0, 0.0, 0.0)
        } else {
            let rfac = 3.0 * rnorm * rnorm - 2.0 * rnorm * rnorm * rnorm;
            let rfac_rn = 6.0 * rnorm - 6.0 * rnorm * rnorm;
            (rfac, rfac_rn * rn_hk, rfac_rn * rn_rt)
        };
        let arg = 3.87 * hmi - 2.52;
        let arg_hk = 3.87 * hmi_hk;
        let ex = (-arg * arg).exp();
        let ex_hk = ex * (-2.0 * arg * arg_hk);
        let dadr = 0.028 * (hk - 1.0) - 0.0345 * ex;
        let dadr_hk = 0.028 - 0.0345 * ex_hk;
        let brg = -20.0 * hmi;
        let af = -0.05 + 2.7 * hmi - 5.5 * hmi * hmi + 3.0 * hmi * hmi * hmi + 0.1 * brg.exp();
        let af_hmi = 2.7 - 11.0 * hmi + 9.0 * hmi * hmi - 2.0 * brg.exp();
        let af_hk = af_hmi * hmi_hk;
        ax = (af * dadr / th) * rfac;
        ax_hk = (af_hk * dadr / th + af * dadr_hk / th) * rfac + (af * dadr / th) * rfac_hk;
        ax_th = -ax / th;
        ax_rt = (af * dadr / th) * rfac_rt;
    }
    if hk < HK1 {
        return (ax, ax_hk, ax_th, ax_rt);
    }
    let hnorm = (hk - HK1) / (HK2 - HK1);
    let hn_hk = 1.0 / (HK2 - HK1);
    let (hfac, hf_hk) = if hnorm >= 1.0 {
        (1.0, 0.0)
    } else {
        (3.0 * hnorm * hnorm - 2.0 * hnorm * hnorm * hnorm, (6.0 * hnorm - 6.0 * hnorm * hnorm) * hn_hk)
    };
    let (ax1, ax1_hk, ax1_th, ax1_rt) = (ax, ax_hk, ax_th, ax_rt);
    let gr0 = 0.30 + 0.35 * (-0.15 * (hk - 5.0)).exp();
    let gr0_hk = -0.35 * (-0.15 * (hk - 5.0)).exp() * 0.15;
    let tnr = (1.2 * (gr - gr0)).tanh();
    let tnr_rt = (1.0 - tnr * tnr) * 1.2 * gr_rt;
    let tnr_hk = -(1.0 - tnr * tnr) * 1.2 * gr0_hk;
    let mut ax2 = (0.086 * tnr - 0.25 / (hk - 1.0).powf(1.5)) / th;
    let mut ax2_hk = (0.086 * tnr_hk + 1.5 * 0.25 / (hk - 1.0).powf(2.5)) / th;
    let mut ax2_rt = (0.086 * tnr_rt) / th;
    let mut ax2_th = -ax2 / th;
    if ax2 < 0.0 {
        ax2 = 0.0;
        ax2_hk = 0.0;
        ax2_rt = 0.0;
        ax2_th = 0.0;
    }
    ax = hfac * ax2 + (1.0 - hfac) * ax1;
    ax_hk = hfac * ax2_hk + (1.0 - hfac) * ax1_hk + hf_hk * (ax2 - ax1);
    ax_rt = hfac * ax2_rt + (1.0 - hfac) * ax1_rt;
    ax_th = hfac * ax2_th + (1.0 - hfac) * ax1_th;
    (ax, ax_hk, ax_th, ax_rt)
}

/// Result of AXSET.
#[derive(Clone, Copy, Default)]
pub(crate) struct Ax {
    pub(crate) ax: f64,
    pub(crate) ax_hk1: f64,
    pub(crate) ax_t1: f64,
    pub(crate) ax_rt1: f64,
    pub(crate) ax_a1: f64,
    pub(crate) ax_hk2: f64,
    pub(crate) ax_t2: f64,
    pub(crate) ax_rt2: f64,
    pub(crate) ax_a2: f64,
}

/// Average amplification rate over interval 1..2.
#[allow(clippy::too_many_arguments)]
#[inline]
pub(crate) fn axset(hk1: f64, t1: f64, rt1: f64, a1: f64, hk2: f64, t2: f64, rt2: f64, a2: f64, acrit: f64, idampv: i32) -> Ax {
    let (ax1, ax1_hk1, ax1_t1, ax1_rt1, ax2, ax2_hk2, ax2_t2, ax2_rt2);
    if idampv == 0 {
        (ax1, ax1_hk1, ax1_t1, ax1_rt1) = dampl(hk1, t1, rt1);
        (ax2, ax2_hk2, ax2_t2, ax2_rt2) = dampl(hk2, t2, rt2);
    } else {
        (ax1, ax1_hk1, ax1_t1, ax1_rt1) = dampl2(hk1, t1, rt1);
        (ax2, ax2_hk2, ax2_t2, ax2_rt2) = dampl2(hk2, t2, rt2);
    }
    let axsq = 0.5 * (ax1 * ax1 + ax2 * ax2);
    let (axa, axa_ax1, axa_ax2) = if axsq <= 0.0 {
        (0.0, 0.0, 0.0)
    } else {
        let axa = axsq.sqrt();
        (axa, 0.5 * ax1 / axa, 0.5 * ax2 / axa)
    };
    let arg = (20.0 * (acrit - 0.5 * (a1 + a2))).min(20.0);
    let (exn, exn_a1, exn_a2) = if arg <= 0.0 {
        (1.0, 0.0, 0.0)
    } else {
        let exn = (-arg).exp();
        (exn, 20.0 * 0.5 * exn, 20.0 * 0.5 * exn)
    };
    let dax = exn * 0.002 / (t1 + t2);
    let dax_a1 = exn_a1 * 0.002 / (t1 + t2);
    let dax_a2 = exn_a2 * 0.002 / (t1 + t2);
    let dax_t1 = -dax / (t1 + t2);
    let dax_t2 = -dax / (t1 + t2);
    Ax {
        ax: axa + dax,
        ax_hk1: axa_ax1 * ax1_hk1,
        ax_t1: axa_ax1 * ax1_t1 + dax_t1,
        ax_rt1: axa_ax1 * ax1_rt1,
        ax_a1: dax_a1,
        ax_hk2: axa_ax2 * ax2_hk2,
        ax_t2: axa_ax2 * ax2_t2 + dax_t2,
        ax_rt2: axa_ax2 * ax2_rt2,
        ax_a2: dax_a2,
    }
}
