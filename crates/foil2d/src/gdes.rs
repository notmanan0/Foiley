//! Geometry design operations on the buffer airfoil (port of the GDES
//! commands of xgdes.f / xtcam.f): [`flap`], [`te_gap`], [`le_radius`],
//! [`scale_thickness_camber`], [`move_high_points`], [`derotate`].  Each
//! respline the buffer; `XFoil::abcopy` makes it the current airfoil.

use crate::gdes_geom::*;
use crate::geom::{geopar, lefind, sopps};
use crate::spline::{deval, scalc, segspl, seval, sinvrt, splina};
use crate::xfoil::{XFoil, IBX, PI};

/// The thickness and camber lines of the buffer airfoil (XCM, YCM, XTK,
/// YTK in /CR14/), used by the thickness / camber operations.
#[derive(Clone, Debug)]
pub struct GdesState {
    pub xcm: Vec<f64>,
    pub ycm: Vec<f64>,
    pub ycmp: Vec<f64>,
    pub xtk: Vec<f64>,
    pub ytk: Vec<f64>,
    pub ytkp: Vec<f64>,
    pub ncm: usize,
    pub ntk: usize,
}

impl Default for GdesState {
    fn default() -> Self {
        let v = |n: usize| vec![0.0; n + 2];
        GdesState { xcm: v(2 * IBX), ycm: v(2 * IBX), ycmp: v(2 * IBX), xtk: v(2 * IBX), ytk: v(2 * IBX), ytkp: v(2 * IBX), ncm: 0, ntk: 0 }
    }
}

/// Entering GDES: the camber and thickness lines of the buffer (GOFINI).
pub fn begin(xf: &XFoil, st: &mut GdesState) {
    getcam_b(st, xf);
}

/// Spline the buffer airfoil (SCALC + SEGSPL x,y).
fn bspline(xf: &mut XFoil) {
    let nb = xf.nb;
    scalc(&xf.xb, &xf.yb, &mut xf.sb, nb);
    segspl(&xf.xb, &mut xf.xbp, &xf.sb, nb);
    segspl(&xf.yb, &mut xf.ybp, &xf.sb, nb);
}

/// GEOPAR on the buffer airfoil, setting the /CR14/ buffer parameters.
fn bgeopar(xf: &mut XFoil) {
    let g = geopar(&xf.xb, &xf.xbp, &xf.yb, &xf.ybp, &xf.sb, xf.nb, true);
    xf.sble = g.sle;
    xf.chordb = g.chord;
    xf.areab = g.area;
    xf.radble = g.radle;
    xf.angbte = g.angte;
    xf.ei11ba = g.ei11a;
    xf.ei22ba = g.ei22a;
    xf.apx1ba = g.apx1a;
    xf.apx2ba = g.apx2a;
    xf.ei11bt = g.ei11t;
    xf.ei22bt = g.ei22t;
    xf.apx1bt = g.apx1t;
    xf.apx2bt = g.apx2t;
    xf.thickb = g.thick;
    xf.cambrb = g.cambr;
}

/// Respline buffer and recompute its geometric parameters.
fn bupdate(xf: &mut XFoil) {
    bspline(xf);
    bgeopar(xf);
}

/// GETCAM on the buffer airfoil into the persistent camber/thickness arrays.
fn getcam_b(st: &mut GdesState, xf: &XFoil) {
    let GdesState { xcm, ycm, ncm, xtk, ytk, ntk, .. } = st;
    getcam(xcm, ycm, ncm, xtk, ytk, ntk, &xf.xb, &xf.xbp, &xf.yb, &xf.ybp, &xf.sb, xf.nb);
}

/// GETMAX for camber and thickness.  Returns (cxmax, cymax, txmax, tymax).
fn getmax_ct(st: &mut GdesState) -> (f64, f64, f64, f64) {
    let (cx, cy) = getmax(&st.xcm, &st.ycm, &mut st.ycmp, st.ncm);
    let (tx, ty) = getmax(&st.xtk, &st.ytk, &mut st.ytkp, st.ntk);
    (cx, cy, tx, ty)
}


/// TFAC: scale thickness by `tfac` and camber by `cfac`.
pub fn scale_thickness_camber(xf: &mut XFoil, st: &mut GdesState, tfac: f64, cfac: f64) {
    // TFAC enables thickness/camber plotting first (GOFINI, PLTCAM)
    getcam_b(st, xf);
    getcam_b(st, xf);
    tcscal(xf, st, tfac, cfac);
    getcam_b(st, xf);
    xf.lgsame = false;
}

/// HIGH: move the thickness and camber high points to `x_thick`, `x_camber`
/// (a value <= 0 keeps that high point).
pub fn move_high_points(xf: &mut XFoil, st: &mut GdesState, x_thick: f64, x_camber: f64) {
    getcam_b(st, xf);
    getcam_b(st, xf);
    hipnt(xf, st, x_thick, x_camber);
    getcam_b(st, xf);
    xf.lgsame = false;
}

/// DERO: rotate the buffer so that its chord line is level.
pub fn derotate(xf: &mut XFoil) {
    let nb = xf.nb;
    xf.sble = lefind(&xf.xb, &xf.xbp, &xf.yb, &xf.ybp, &xf.sb, nb);
    let xle = seval(xf.sble, &xf.xb, &xf.xbp, &xf.sb, nb);
    let yle = seval(xf.sble, &xf.yb, &xf.ybp, &xf.sb, nb);
    let xte = 0.5 * (xf.xb[1] + xf.xb[nb]);
    let yte = 0.5 * (xf.yb[1] + xf.yb[nb]);
    let arad = (yte - yle).atan2(xte - xle);
    rotate(&mut xf.xb, &mut xf.yb, nb, arad);
    bupdate(xf);
    xf.lgsame = false;
}

/// GETXYF: the flap hinge at `x` and relative height `y_rel` (0 lower
/// surface, 1 upper).  Returns (xbf, ybf, tops, bots).
pub(crate) fn hinge(xf: &XFoil, x: f64, y_rel: f64) -> (f64, f64, f64, f64) {
    let n = xf.nb;
    let (xb, xp, y, yp, sb) = (&xf.xb, &xf.xbp, &xf.yb, &xf.ybp, &xf.sb);
    let mut tops = sb[1] + (xb[1] - x);
    let mut bots = sb[n] - (xb[n] - x);
    sinvrt(&mut tops, x, xb, xp, sb, n);
    sinvrt(&mut bots, x, xb, xp, sb, n);
    let topy = seval(tops, y, yp, sb, n);
    let boty = seval(bots, y, yp, sb, n);
    (x, topy * y_rel + boty * (1.0 - y_rel), tops, bots)
}

/// FLAP: deflect a trailing-edge flap `ddef` degrees (+ down) about the
/// hinge at x = `x_hinge` and relative height `y_rel` (0 lower surface, 1
/// upper) of the buffer airfoil.
pub fn flap(xf: &mut XFoil, x_hinge: f64, y_rel: f64, ddef: f64) {
    let (xbf, ybf, tops, bots) = hinge(xf, x_hinge, y_rel);
    xf.xbf = xbf;
    xf.ybf = ybf;
    let insid = inside(&xf.xb, &xf.yb, xf.nb, xbf, ybf);

    let rdef = ddef * PI / 180.0;
    if rdef == 0.0 {
        return;
    }

    let mut nb = xf.nb;
    let (atop, abot);
    if insid {
        atop = (-rdef).max(0.0);
        abot = rdef.max(0.0);
    } else {
        let (xb, xbp, yb, ybp, sb) = (&xf.xb, &xf.xbp, &xf.yb, &xf.ybp, &xf.sb);
        let chx = deval(bots, xb, xbp, sb, nb) - deval(tops, xb, xbp, sb, nb);
        let chy = deval(bots, yb, ybp, sb, nb) - deval(tops, yb, ybp, sb, nb);
        let fvx = seval(bots, xb, xbp, sb, nb) + seval(tops, xb, xbp, sb, nb);
        let fvy = seval(bots, yb, ybp, sb, nb) + seval(tops, yb, ybp, sb, nb);
        let crsp = chx * (ybf - 0.5 * fvy) - chy * (xbf - 0.5 * fvx);
        if crsp > 0.0 {
            atop = rdef.max(0.0);
            abot = rdef.max(0.0);
        } else {
            atop = (-rdef).max(0.0);
            abot = (-rdef).max(0.0);
        }
    }

    let (st1, st2, sb1, sb2, xt1, yt1, xb1, yb1);
    {
        let (xb, xbp, yb, ybp, sb) = (&xf.xb, &xf.xbp, &xf.yb, &xf.ybp, &xf.sb);
        let r = sss(tops, atop, xbf, ybf, xb, xbp, yb, ybp, sb, nb, 1);
        st1 = r.0;
        st2 = r.1;
        let r = sss(bots, abot, xbf, ybf, xb, xbp, yb, ybp, sb, nb, 2);
        sb1 = r.0;
        sb2 = r.1;
        xt1 = seval(st1, xb, xbp, sb, nb);
        yt1 = seval(st1, yb, ybp, sb, nb);
        xb1 = seval(sb1, xb, xbp, sb, nb);
        yb1 = seval(sb1, yb, ybp, sb, nb);
    }

    // find points adjacent to breaks
    let (mut it1, mut it2, mut ib1, mut ib2) = (0usize, 0usize, 0usize, 0usize);
    for i in 1..nb {
        let (si, sip) = (xf.sb[i], xf.sb[i + 1]);
        if si <= st1 && sip > st1 {
            it1 = i + 1;
        }
        if si < st2 && sip >= st2 {
            it2 = i;
        }
        if si <= sb1 && sip > sb1 {
            ib1 = i;
        }
        if si < sb2 && sip >= sb2 {
            ib2 = i + 1;
        }
    }

    let dsavg = (xf.sb[nb] - xf.sb[1]) / (nb - 1) as f64;
    let sfrac = 0.33333;

    let (mut xt1new, mut yt1new, mut xt2new, mut yt2new) = (0.0, 0.0, 0.0, 0.0);
    let (mut xb1new, mut yb1new, mut xb2new, mut yb2new) = (0.0, 0.0, 0.0, 0.0);
    let (mut lt1new, mut lt2new, mut lb1new, mut lb2new) = (false, false, false, false);
    {
        let (xb, xbp, yb, ybp, sb) = (&xf.xb, &xf.xbp, &xf.yb, &xf.ybp, &xf.sb);
        if atop != 0.0 {
            let st1p = st1 + sfrac * (sb[it1] - st1);
            let st1q = st1 + sfrac * (sb[it1 + 1] - st1);
            if sb[it1] < st1q {
                xt1new = seval(st1q, xb, xbp, sb, nb);
                yt1new = seval(st1q, yb, ybp, sb, nb);
                lt1new = false;
            } else {
                xt1new = seval(st1p, xb, xbp, sb, nb);
                yt1new = seval(st1p, yb, ybp, sb, nb);
                lt1new = true;
            }
            let st2p = st2 + sfrac * (sb[it2] - st2);
            let it2q = it2.saturating_sub(1).max(1);
            let st2q = st2 + sfrac * (sb[it2q] - st2);
            if sb[it2] > st2q {
                xt2new = seval(st2q, xb, xbp, sb, nb);
                yt2new = seval(st2q, yb, ybp, sb, nb);
                lt2new = false;
            } else {
                xt2new = seval(st2p, xb, xbp, sb, nb);
                yt2new = seval(st2p, yb, ybp, sb, nb);
                lt2new = true;
            }
        }
        if abot != 0.0 {
            let sb1p = sb1 + sfrac * (sb[ib1] - sb1);
            let sb1q = sb1 + sfrac * (sb[ib1 - 1] - sb1);
            if sb[ib1] > sb1q {
                xb1new = seval(sb1q, xb, xbp, sb, nb);
                yb1new = seval(sb1q, yb, ybp, sb, nb);
                lb1new = false;
            } else {
                xb1new = seval(sb1p, xb, xbp, sb, nb);
                yb1new = seval(sb1p, yb, ybp, sb, nb);
                lb1new = true;
            }
            let sb2p = sb2 + sfrac * (sb[ib2] - sb2);
            let ib2q = (ib2 + 1).min(nb);
            let sb2q = sb2 + sfrac * (sb[ib2q] - sb2);
            if sb[ib2] < sb2q {
                xb2new = seval(sb2q, xb, xbp, sb, nb);
                yb2new = seval(sb2q, yb, ybp, sb, nb);
                lb2new = false;
            } else {
                xb2new = seval(sb2p, xb, xbp, sb, nb);
                yb2new = seval(sb2p, yb, ybp, sb, nb);
                lb2new = true;
            }
        }
    }

    let sind = rdef.sin();
    let cosd = rdef.cos();

    // rotate flap points about the hinge point
    for i in 1..=nb {
        if i >= it1 && i <= ib1 {
            continue;
        }
        let xbar = xf.xb[i] - xbf;
        let ybar = xf.yb[i] - ybf;
        xf.xb[i] = xbf + xbar * cosd + ybar * sind;
        xf.yb[i] = ybf - xbar * sind + ybar * cosd;
    }

    let idif = it1 as i64 - it2 as i64 - 1;
    if idif > 0 {
        let idif = idif as usize;
        nb -= idif;
        it1 -= idif;
        ib1 -= idif;
        ib2 -= idif;
        for i in it2 + 1..=nb {
            xf.sb[i] = xf.sb[i + idif];
            xf.xb[i] = xf.xb[i + idif];
            xf.yb[i] = xf.yb[i + idif];
        }
    }

    let idif = ib2 as i64 - ib1 as i64 - 1;
    if idif > 0 {
        let idif = idif as usize;
        nb -= idif;
        ib2 -= idif;
        for i in ib1 + 1..=nb {
            xf.sb[i] = xf.sb[i + idif];
            xf.xb[i] = xf.xb[i + idif];
            xf.yb[i] = xf.yb[i + idif];
        }
    }

    if atop == 0.0 {
        let dsnew = rdef.abs() * ((xt1 - xbf).powi(2) + (yt1 - ybf).powi(2)).sqrt();
        let npadd = (1.5 * dsnew / dsavg + 1.0) as i64 as usize;
        if npadd != 0 {
            nb += npadd;
            it1 += npadd;
            ib1 += npadd;
            ib2 += npadd;
            let mut i = nb;
            while i >= it1 {
                xf.xb[i] = xf.xb[i - npadd];
                xf.yb[i] = xf.yb[i - npadd];
                i -= 1;
            }
            let dang = rdef / npadd as f64;
            let xbar = xt1 - xbf;
            let ybar = yt1 - ybf;
            for ip in 1..=npadd {
                let ang = dang * (ip as f64 - 0.5);
                let ca = ang.cos();
                let sa = ang.sin();
                xf.xb[it1 - ip] = xbf + xbar * ca + ybar * sa;
                xf.yb[it1 - ip] = ybf - xbar * sa + ybar * ca;
            }
        }
    } else {
        let mut npadd = 1;
        if lt2new {
            npadd += 1;
        }
        if lt1new {
            npadd += 1;
        }
        nb += npadd;
        it1 += npadd;
        ib1 += npadd;
        ib2 += npadd;
        let mut i = nb;
        while i >= it1 {
            xf.xb[i] = xf.xb[i - npadd];
            xf.yb[i] = xf.yb[i - npadd];
            i -= 1;
        }
        if lt1new {
            xf.xb[it1 - 1] = xt1new;
            xf.yb[it1 - 1] = yt1new;
            xf.xb[it1 - 2] = xt1;
            xf.yb[it1 - 2] = yt1;
        } else {
            xf.xb[it1] = xt1new;
            xf.yb[it1] = yt1new;
            xf.xb[it1 - 1] = xt1;
            xf.yb[it1 - 1] = yt1;
        }
        let xbar = xt2new - xbf;
        let ybar = yt2new - ybf;
        if lt2new {
            xf.xb[it2 + 1] = xbf + xbar * cosd + ybar * sind;
            xf.yb[it2 + 1] = ybf - xbar * sind + ybar * cosd;
        } else {
            xf.xb[it2] = xbf + xbar * cosd + ybar * sind;
            xf.yb[it2] = ybf - xbar * sind + ybar * cosd;
        }
    }

    if abot == 0.0 {
        let dsnew = rdef.abs() * ((xb1 - xbf).powi(2) + (yb1 - ybf).powi(2)).sqrt();
        let npadd = (1.5 * dsnew / dsavg + 1.0) as i64 as usize;
        if npadd != 0 {
            nb += npadd;
            ib2 += npadd;
            let mut i = nb;
            while i >= ib2 {
                xf.xb[i] = xf.xb[i - npadd];
                xf.yb[i] = xf.yb[i - npadd];
                i -= 1;
            }
            let dang = rdef / npadd as f64;
            let xbar = xb1 - xbf;
            let ybar = yb1 - ybf;
            for ip in 1..=npadd {
                let ang = dang * (ip as f64 - 0.5);
                let ca = ang.cos();
                let sa = ang.sin();
                xf.xb[ib1 + ip] = xbf + xbar * ca + ybar * sa;
                xf.yb[ib1 + ip] = ybf - xbar * sa + ybar * ca;
            }
        }
    } else {
        let mut npadd = 1;
        if lb2new {
            npadd += 1;
        }
        if lb1new {
            npadd += 1;
        }
        nb += npadd;
        ib2 += npadd;
        let mut i = nb;
        while i >= ib2 {
            xf.xb[i] = xf.xb[i - npadd];
            xf.yb[i] = xf.yb[i - npadd];
            i -= 1;
        }
        if lb1new {
            xf.xb[ib1 + 1] = xb1new;
            xf.yb[ib1 + 1] = yb1new;
            xf.xb[ib1 + 2] = xb1;
            xf.yb[ib1 + 2] = yb1;
        } else {
            xf.xb[ib1] = xb1new;
            xf.yb[ib1] = yb1new;
            xf.xb[ib1 + 1] = xb1;
            xf.yb[ib1 + 1] = yb1;
        }
        let xbar = xb2new - xbf;
        let ybar = yb2new - ybf;
        if lb2new {
            xf.xb[ib2 - 1] = xbf + xbar * cosd + ybar * sind;
            xf.yb[ib2 - 1] = ybf - xbar * sind + ybar * cosd;
        } else {
            xf.xb[ib2] = xbf + xbar * cosd + ybar * sind;
            xf.yb[ib2] = ybf - xbar * sind + ybar * cosd;
        }
    }

    xf.lgsame = false;

    // check new geometry for splinter segments
    let stol = 0.2;
    scheck(&mut xf.xb, &mut xf.yb, &mut nb, stol);
    xf.nb = nb;

    bupdate(xf);
    xf.lbflap = true;
}


// MIN(MAX(..)) as in the Fortran; f64::clamp differs for NaN
#[allow(clippy::manual_clamp)]
/// TGAP: set the trailing-edge gap to `gapnew`, blended over `doc` (x/c).
pub fn te_gap(xf: &mut XFoil, gapnew: f64, doc: f64) {
    let (sble, xble, yble, xbte, ybte, chbsq, gap, dxu, dyu);
    {
        let nb = xf.nb;
        xf.sble = lefind(&xf.xb, &xf.xbp, &xf.yb, &xf.ybp, &xf.sb, nb);
        sble = xf.sble;
        xble = seval(sble, &xf.xb, &xf.xbp, &xf.sb, nb);
        yble = seval(sble, &xf.yb, &xf.ybp, &xf.sb, nb);
        xbte = 0.5 * (xf.xb[1] + xf.xb[nb]);
        ybte = 0.5 * (xf.yb[1] + xf.yb[nb]);
        chbsq = (xbte - xble).powi(2) + (ybte - yble).powi(2);
        let dxn = xf.xb[1] - xf.xb[nb];
        let dyn_ = xf.yb[1] - xf.yb[nb];
        gap = (dxn * dxn + dyn_ * dyn_).sqrt();
        if gap > 0.0 {
            dxu = dxn / gap;
            dyu = dyn_ / gap;
        } else {
            dxu = -0.5 * (xf.ybp[nb] - xf.ybp[1]);
            dyu = 0.5 * (xf.xbp[nb] - xf.xbp[1]);
        }
    }
    let doc = doc.max(0.0).min(1.0);
    let dgap = gapnew - gap;
    let nb = xf.nb;
    for i in 1..=nb {
        let xoc = ((xf.xb[i] - xble) * (xbte - xble) + (xf.yb[i] - yble) * (ybte - yble)) / chbsq;
        let tfac = if doc == 0.0 {
            if i == 1 || i == nb { 1.0 } else { 0.0 }
        } else {
            let arg = ((1.0 - xoc) * (1.0 / doc - 1.0)).min(15.0);
            (-arg).exp()
        };
        if xf.sb[i] <= sble {
            xf.xb[i] += 0.5 * dgap * xoc * tfac * dxu;
            xf.yb[i] += 0.5 * dgap * xoc * tfac * dyu;
        } else {
            xf.xb[i] -= 0.5 * dgap * xoc * tfac * dxu;
            xf.yb[i] -= 0.5 * dgap * xoc * tfac * dyu;
        }
    }
    xf.lgsame = false;
    bupdate(xf);
}

/// LERA: scale the leading-edge radius by about `rfac`, blended over `doc`
/// (x/c from the LE).
pub fn le_radius(xf: &mut XFoil, rfac: f64, doc: f64) {
    let doc = doc.max(0.001);
    let nb = xf.nb;
    let mut w1 = vec![0.0; nb + 2];
    let mut w2 = vec![0.0; nb + 2];
    lerscl(&xf.xb, &xf.xbp, &xf.yb, &xf.ybp, &xf.sb, nb, doc, rfac, &mut w1, &mut w2);
    for i in 1..=nb {
        xf.xb[i] = w1[i];
        xf.yb[i] = w2[i];
    }
    xf.lgsame = false;
    bupdate(xf);
}

/// TCSCAL: scale thickness and camber by factors.
fn tcscal(xf: &mut XFoil, st: &mut GdesState, tfac: f64, cfac: f64) {
    getcam_b(st, xf);
    getmax_ct(st);
    thkcam(xf, tfac, cfac);
    getcam_b(st, xf);
}

/// THKCAM: change buffer airfoil thickness and camber.
fn thkcam(xf: &mut XFoil, tfac: f64, cfac: f64) {
    let nb = xf.nb;
    xf.sble = lefind(&xf.xb, &xf.xbp, &xf.yb, &xf.ybp, &xf.sb, nb);
    let sble = xf.sble;
    let xle = seval(sble, &xf.xb, &xf.xbp, &xf.sb, nb);
    let yle = seval(sble, &xf.yb, &xf.ybp, &xf.sb, nb);
    let xte = 0.5 * (xf.xb[1] + xf.xb[nb]);
    let yte = 0.5 * (xf.yb[1] + xf.yb[nb]);
    let chord = ((xte - xle).powi(2) + (yte - yle).powi(2)).sqrt();
    let dxc = (xte - xle) / chord;
    let dyc = (yte - yle) / chord;
    let mut w1 = vec![0.0; nb + 2];
    let mut w2 = vec![0.0; nb + 2];
    {
        let (xb, xbp, yb, ybp, sb) = (&xf.xb, &xf.xbp, &xf.yb, &xf.ybp, &xf.sb);
        for i in 1..=nb {
            let sbopp = sopps(sb[i], xb, xbp, yb, ybp, sb, nb, sble);
            let xbopp = seval(sbopp, xb, xbp, sb, nb);
            let ybopp = seval(sbopp, yb, ybp, sb, nb);
            let xcavg = 0.5 * (xb[i] + xbopp) * dxc + 0.5 * (yb[i] + ybopp) * dyc;
            let ycavg = cfac * (0.5 * (yb[i] + ybopp) * dxc - 0.5 * (xb[i] + xbopp) * dyc);
            let xcdel = 0.5 * (xb[i] - xbopp) * dxc + 0.5 * (yb[i] - ybopp) * dyc;
            let ycdel = tfac * (0.5 * (yb[i] - ybopp) * dxc - 0.5 * (xb[i] - xbopp) * dyc);
            w1[i] = (xcavg + xcdel) * dxc - (ycavg + ycdel) * dyc;
            w2[i] = (ycavg + ycdel) * dxc + (xcavg + xcdel) * dyc;
        }
    }
    for i in 1..=nb {
        xf.xb[i] = w1[i];
        xf.yb[i] = w2[i];
    }
    xf.lgsame = false;
    bupdate(xf);
}

/// HIPNT: move thickness and camber highpoints.
fn hipnt(xf: &mut XFoil, st: &mut GdesState, thpnt: f64, chpnt: f64) {
    let (sbl, ybl);
    {
        sbl = xlfind(&xf.xb, &xf.xbp, &xf.yb, &xf.ybp, &xf.sb, xf.nb);
        ybl = seval(sbl, &xf.yb, &xf.ybp, &xf.sb, xf.nb);
    }
    getcam_b(st, xf);
    let (cxmax, _, txmax, _) = getmax_ct(st);

    let (mut thpnt, mut chpnt) = (thpnt, chpnt);
    if thpnt <= 0.0 {
        thpnt = txmax;
    }
    if chpnt <= 0.0 {
        chpnt = cxmax;
    }

    let mut xfn = [0.0f64; 6];
    let mut yfn = [0.0f64; 6];
    let mut yfnp = [0.0f64; 6];
    if thpnt > 0.0 {
        let ntk = st.ntk;
        xfn[1] = st.xtk[1];
        xfn[2] = txmax;
        xfn[3] = st.xtk[ntk];
        yfn[1] = st.xtk[1];
        yfn[2] = thpnt;
        yfn[3] = st.xtk[ntk];
        splina(&yfn, &mut yfnp, &xfn, 3);
        for i in 1..=ntk {
            st.xtk[i] = seval(st.xtk[i], &yfn, &yfnp, &xfn, 3);
        }
    }
    if chpnt > 0.0 {
        let ncm = st.ncm;
        xfn[1] = st.xcm[1];
        xfn[2] = cxmax;
        xfn[3] = st.xcm[ncm];
        yfn[1] = st.xcm[1];
        yfn[2] = chpnt;
        yfn[3] = st.xcm[ncm];
        splina(&yfn, &mut yfnp, &xfn, 3);
        for i in 1..=ncm {
            st.xcm[i] = seval(st.xcm[i], &yfn, &yfnp, &xfn, 3);
        }
    }
    segspl(&st.ytk, &mut st.ytkp, &st.xtk, st.ntk);
    segspl(&st.ycm, &mut st.ycmp, &st.xcm, st.ncm);

    for i in 1..=xf.nb {
        let ycc = seval(xf.xb[i], &st.ycm, &st.ycmp, &st.xcm, st.ncm);
        let ytt = seval(xf.xb[i], &st.ytk, &st.ytkp, &st.xtk, st.ntk);
        xf.yb[i] = if xf.sb[i] <= sbl { ycc + ytt } else { ycc - ytt };
        xf.yb[i] += ybl;
    }
    xf.lgsame = false;
    bupdate(xf);
}

