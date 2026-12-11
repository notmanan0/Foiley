//! MDES complex-mapping full inverse (port of xmdes.f and the circle-plane
//! machinery of CIRCLE.INC) as functions: [`enter`], [`qset`], [`filt`],
//! [`exec`].
//!
//! The Qspec arrays and other design variables shared with QDES live in
//! [`QdesState`]; the circle-plane (CIRCLE.INC) arrays live in `MdesState`.

pub use super::circle::{MdesState, ICX, IMX};

use super::qdes::QdesState;
use crate::fmt::f_fmt;
use crate::geom::geopar;
use crate::spline::{scalc, seval, splind};
use crate::xfoil::{XFoil, DTOR};



// ---------------------------------------------------------------------------
// routines touching both the design state and the circle-plane state
// ---------------------------------------------------------------------------

/// MAPGAM: mapped Q for the current airfoil (IAC=1: alpha, 2: CL).
fn mapgam(m: &MdesState, q: &mut QdesState, xf: &XFoil, iac: i32) {
    let mut w1 = vec![0.0; ICX + 1];
    let mut w2 = vec![0.0; ICX + 1];
    let mut w5 = vec![0.0; ICX + 1];
    let mut w6 = vec![0.0; ICX + 1];
    let (mut alg, mut clg, mut cmg) = (q.algam, q.clgam, q.cmgam);
    q.nsp = m.qccalc(iac, &mut alg, &mut clg, &mut cmg, xf.minf, xf.qinf, &mut w1, &mut w2, &mut w5, &mut w6);
    q.algam = alg;
    q.clgam = clg;
    q.cmgam = cmg;

    let n = xf.n;
    let chx = xf.xte - xf.xle;
    let chy = xf.yte - xf.yle;
    let chsq = chx * chx + chy * chy;
    for i in 1..=q.nsp {
        q.qspec[0][i] = w6[i];
        q.sspec[i] = w5[i];
        let xic = seval(xf.s[n] * q.sspec[i], &xf.x, &xf.xp, &xf.s, n);
        let yic = seval(xf.s[n] * q.sspec[i], &xf.y, &xf.yp, &xf.s, n);
        q.xspoc[i] = ((xic - xf.xle) * chx + (yic - xf.yle) * chy) / chsq;
        q.yspoc[i] = ((yic - xf.yle) * chx - (xic - xf.xle) * chy) / chsq;
    }
    q.ssple = xf.sle / xf.s[n];
}

/// QSPCIR: Qspec arrays for all design alphas or CLs.
fn qspcir(m: &MdesState, q: &mut QdesState, xf: &mut XFoil) {
    let mut w1 = vec![0.0; ICX + 1];
    let mut w2 = vec![0.0; ICX + 1];
    let mut w5 = vec![0.0; ICX + 1];
    for k in 1..=q.nqsp {
        let iacqsp = q.iacqsp;
        let QdesState { alqsp, clqsp, cmqsp, qspec, .. } = &mut *q;
        let nsp = m.qccalc(
            iacqsp,
            &mut alqsp[k],
            &mut clqsp[k],
            &mut cmqsp[k],
            xf.minf,
            xf.qinf,
            &mut w1,
            &mut w2,
            &mut w5,
            &mut qspec[k],
        );
        q.nsp = nsp;
        q.splqsp(k);
    }
    xf.lqspec = true;
}

/// MDES EXEC: generate new buffer airfoil from the mapping.
pub fn exec(xf: &mut XFoil, m: &mut MdesState) {
    let nb = m.mapgen(&mut xf.xb, &mut xf.yb);
    xf.nb = nb;

    scalc(&xf.xb, &xf.yb, &mut xf.sb, nb);
    splind(&xf.xb, &mut xf.xbp, &xf.sb, nb, -999.0, -999.0);
    splind(&xf.yb, &mut xf.ybp, &xf.sb, nb, -999.0, -999.0);

    let g = geopar(&xf.xb, &xf.xbp, &xf.yb, &xf.ybp, &xf.sb, nb, true);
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

    // (Cp / Qspec plotting omitted)
    xf.lgsame = false;

    crate::outln!("\n\n New buffer airfoil generated\n Execute PANE at Top Level to set new current airfoil\n");
}

/// Print current / Qspec alpha, CL, CM after a Qspec change (formats 1200/1210).
fn print_qspec_forces(m: &MdesState, q: &mut QdesState, xf: &XFoil) {
    crate::outln!(
        "\n Current :  alpha ={}    CL ={}    CM ={}",
        f_fmt(q.algam / DTOR, 9, 4),
        f_fmt(q.clgam, 11, 6),
        f_fmt(q.cmgam, 11, 6)
    );
    for k in 1..=q.nqsp {
        let (clq, cmq) = m.qspint(q.alqsp[k], &q.qspec[k], xf.qinf, xf.minf);
        q.cmqsp[k] = cmq;
        if q.iacqsp == 1 {
            q.clqsp[k] = clq;
        }
        crate::outln!(
            " Qspec{:2} :  alpha ={}    CL ={}    CM ={}",
            k,
            f_fmt(q.alqsp[k] / DTOR, 9, 4),
            f_fmt(q.clqsp[k], 11, 6),
            f_fmt(q.cmqsp[k], 11, 6)
        );
    }
}

/// Enter MDES: set up the circle-plane mapping of the current airfoil and,
/// unless one exists, Qspec from the current speed.
pub fn enter(xf: &mut XFoil, q: &mut QdesState, m: &mut MdesState) {
    if q.nsp != m.nc1 {
        xf.lqspec = false;
        q.iq1 = 1;
        q.iq2 = m.nc1;
    }

    if !m.leiw {
        let nc1 = m.nc1;
        m.eiwset(nc1);
    }
    m.leiw = true;

    if q.nqsp == 0 {
        q.iacqsp = 1;
        q.alqsp[1] = xf.alfa;
        q.nqsp = 1;
    }

    if !xf.lscini {
        let n = xf.n;
        m.scinit(n, &xf.x, &xf.xp, &xf.y, &xf.yp, &xf.s, xf.sle);
        xf.lscini = true;
        xf.lqspec = false;
    }

    q.algam = xf.alfa;
    mapgam(m, q, xf, 1);
    crate::outln!("\n Current Q operating condition:   alpha = {}     CL = {}", f_fmt(q.algam / DTOR, 7, 3), f_fmt(q.clgam, 8, 4));

    if !xf.lqspec {
        let qg = q.qspec[0].clone();
        m.cncalc(&qg, false);
        qspcir(m, q, xf);
        crate::outln!("\n Qspec initialized to current Q");
    }
}

/// QSET: reset Qspec to the current speed.
pub fn qset(xf: &mut XFoil, q: &mut QdesState, m: &mut MdesState) {
    let qg = q.qspec[0].clone();
    m.cncalc(&qg, false);
    if q.lqsym {
        m.cnsymm();
    }
    qspcir(m, q, xf);
}

/// FILT: Hanning filter of strength `cfilt` over the whole Qspec.
pub fn filt(xf: &mut XFoil, q: &mut QdesState, m: &mut MdesState, cfilt: f64) {
    m.cnfilt(cfilt);
    m.piqsum();
    qspcir(m, q, xf);
    print_qspec_forces(m, q, xf);
}
