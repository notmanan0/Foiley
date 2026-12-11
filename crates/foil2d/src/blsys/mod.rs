//! Boundary-layer equation system: correlations, secondary variables and
//! the local 2-station Newton system (port of XFoil xblsys.f).
//!
//! The Fortran COMMON blocks V_VAR1/V_VAR2 ("1" and "2" station variables
//! with all their sensitivities) are represented by [`Station`]; the rest of
//! XBL.INC lives in [`BlSys`].  The VS1/VS2/... matrices use 0-based
//! indices: `vs1[k][l]` == `VS1(K+1,L+1)`.

mod closures;
mod diff;
mod vars;

pub use closures::*;

/// BL calibration constants (BLPAR.INC).
#[derive(Clone, Copy, Debug)]
pub struct BlPar {
    pub sccon: f64,
    pub gacon: f64,
    pub gbcon: f64,
    pub gccon: f64,
    pub dlcon: f64,
    pub ctrcon: f64,
    pub ctrcex: f64,
    pub duxcon: f64,
    pub ctcon: f64,
    pub cffac: f64,
}

impl Default for BlPar {
    fn default() -> Self {
        let gacon = 6.70;
        let gbcon = 0.75;
        BlPar {
            sccon: 5.6,
            gacon,
            gbcon,
            gccon: 18.0,
            dlcon: 0.9,
            ctrcon: 1.8,
            ctrcex: 3.3,
            duxcon: 1.0,
            ctcon: 0.5 / (gacon * gacon * gbcon),
            cffac: 1.0,
        }
    }
}

/// Primary and secondary BL variables at one station, with sensitivities.
#[derive(Clone, Copy, Debug, Default)]
pub struct Station {
    pub x: f64,
    pub u: f64,
    pub t: f64,
    pub d: f64,
    pub s: f64,
    pub ampl: f64,
    pub u_uei: f64,
    pub u_ms: f64,
    pub dw: f64,
    pub h: f64,
    pub h_t: f64,
    pub h_d: f64,
    pub m: f64,
    pub m_u: f64,
    pub m_ms: f64,
    pub r: f64,
    pub r_u: f64,
    pub r_ms: f64,
    pub v: f64,
    pub v_u: f64,
    pub v_ms: f64,
    pub v_re: f64,
    pub hk: f64,
    pub hk_u: f64,
    pub hk_t: f64,
    pub hk_d: f64,
    pub hk_ms: f64,
    pub hs: f64,
    pub hs_u: f64,
    pub hs_t: f64,
    pub hs_d: f64,
    pub hs_ms: f64,
    pub hs_re: f64,
    pub hc: f64,
    pub hc_u: f64,
    pub hc_t: f64,
    pub hc_d: f64,
    pub hc_ms: f64,
    pub rt: f64,
    pub rt_u: f64,
    pub rt_t: f64,
    pub rt_ms: f64,
    pub rt_re: f64,
    pub cf: f64,
    pub cf_u: f64,
    pub cf_t: f64,
    pub cf_d: f64,
    pub cf_ms: f64,
    pub cf_re: f64,
    pub di: f64,
    pub di_u: f64,
    pub di_t: f64,
    pub di_d: f64,
    pub di_s: f64,
    pub di_ms: f64,
    pub di_re: f64,
    pub us: f64,
    pub us_u: f64,
    pub us_t: f64,
    pub us_d: f64,
    pub us_ms: f64,
    pub us_re: f64,
    pub cq: f64,
    pub cq_u: f64,
    pub cq_t: f64,
    pub cq_d: f64,
    pub cq_ms: f64,
    pub cq_re: f64,
    pub de: f64,
    pub de_u: f64,
    pub de_t: f64,
    pub de_d: f64,
    pub de_ms: f64,
}

/// Global BL state (XBL.INC) and the local 2-station system.
#[derive(Clone, Debug, Default)]
pub struct BlSys {
    pub c1: Station,
    pub c2: Station,
    c1sav: Station,
    c2sav: Station,

    // V_VARA
    pub cfm: f64,
    pub cfm_ms: f64,
    pub cfm_re: f64,
    pub cfm_u1: f64,
    pub cfm_t1: f64,
    pub cfm_d1: f64,
    pub cfm_u2: f64,
    pub cfm_t2: f64,
    pub cfm_d2: f64,
    pub xt: f64,
    pub xt_a1: f64,
    pub xt_ms: f64,
    pub xt_re: f64,
    pub xt_xf: f64,
    pub xt_x1: f64,
    pub xt_t1: f64,
    pub xt_d1: f64,
    pub xt_u1: f64,
    pub xt_x2: f64,
    pub xt_t2: f64,
    pub xt_d2: f64,
    pub xt_u2: f64,

    // V_VAR
    pub dwte: f64,
    pub qinfbl: f64,
    pub tkbl: f64,
    pub tkbl_ms: f64,
    pub rstbl: f64,
    pub rstbl_ms: f64,
    pub hstinv: f64,
    pub hstinv_ms: f64,
    pub reybl: f64,
    pub reybl_ms: f64,
    pub reybl_re: f64,
    pub gambl: f64,
    pub gm1bl: f64,
    pub hvrat: f64,
    pub bule: f64,
    pub xiforc: f64,
    pub amcrit: f64,

    // V_INT
    pub simi: bool,
    pub tran: bool,
    pub turb: bool,
    pub wake: bool,
    pub trforc: bool,
    pub trfree: bool,
    pub idampv: i32,

    // V_SYS
    pub vs1: [[f64; 5]; 4],
    pub vs2: [[f64; 5]; 4],
    pub vsrez: [f64; 4],
    pub vsr: [f64; 4],
    pub vsm: [f64; 4],
    pub vsx: [f64; 4],

    pub par: BlPar,
}

// ---------------------------------------------------------------------------
// Station-level routines
// ---------------------------------------------------------------------------

impl BlSys {
    pub fn new() -> Self {
        BlSys { par: BlPar::default(), ..Default::default() }
    }

    #[inline]
    fn zero_sys(&mut self) {
        self.vs1 = [[0.0; 5]; 4];
        self.vs2 = [[0.0; 5]; 4];
        self.vsrez = [0.0; 4];
        self.vsm = [0.0; 4];
        self.vsr = [0.0; 4];
        self.vsx = [0.0; 4];
    }

    /// Set primary "2" variables (BLPRV).
    #[allow(clippy::too_many_arguments)]
    pub fn blprv(&mut self, xsi: f64, ami: f64, cti: f64, thi: f64, dsi: f64, dswaki: f64, uei: f64) {
        let tk = self.tkbl;
        let q = self.qinfbl;
        let c2 = &mut self.c2;
        c2.x = xsi;
        c2.ampl = ami;
        c2.s = cti;
        c2.t = thi;
        c2.d = dsi - dswaki;
        c2.dw = dswaki;
        let uq2 = (uei / q) * (uei / q);
        c2.u = uei * (1.0 - tk) / (1.0 - tk * uq2);
        c2.u_uei = (1.0 + tk * (2.0 * c2.u * uei / (q * q) - 1.0)) / (1.0 - tk * uq2);
        c2.u_ms = (c2.u * uq2 - uei) * self.tkbl_ms / (1.0 - tk * uq2);
    }

    /// Turbulence-independent secondary "2" variables (BLKIN).
    pub fn blkin(&mut self) {
        let hstinv = self.hstinv;
        let hstinv_ms = self.hstinv_ms;
        let gm1 = self.gm1bl;
        let c = &mut self.c2;
        let u2 = c.u;
        c.m = u2 * u2 * hstinv / (gm1 * (1.0 - 0.5 * u2 * u2 * hstinv));
        let tr2 = 1.0 + 0.5 * gm1 * c.m;
        c.m_u = 2.0 * c.m * tr2 / u2;
        c.m_ms = u2 * u2 * tr2 / (gm1 * (1.0 - 0.5 * u2 * u2 * hstinv)) * hstinv_ms;

        let trp = if tr2 == 1.0 { 1.0 } else { tr2.powf(-1.0 / gm1) };
        c.r = self.rstbl * trp;
        c.r_u = -c.r / tr2 * 0.5 * c.m_u;
        c.r_ms = -c.r / tr2 * 0.5 * c.m_ms + self.rstbl_ms * trp;

        c.h = c.d / c.t;
        c.h_d = 1.0 / c.t;
        c.h_t = -c.h / c.t;

        let herat = 1.0 - 0.5 * u2 * u2 * hstinv;
        let he_u2 = -u2 * hstinv;
        let he_ms = -0.5 * u2 * u2 * hstinv_ms;

        let hvrat = self.hvrat;
        c.v = (herat * herat * herat).sqrt() * (1.0 + hvrat) / (herat + hvrat) / self.reybl;
        let v2_he = c.v * (1.5 / herat - 1.0 / (herat + hvrat));
        c.v_u = v2_he * he_u2;
        c.v_ms = -c.v / self.reybl * self.reybl_ms + v2_he * he_ms;
        c.v_re = -c.v / self.reybl * self.reybl_re;

        let (hk, hk_h2, hk_m2) = hkin(c.h, c.m);
        c.hk = hk;
        c.hk_u = hk_m2 * c.m_u;
        c.hk_t = hk_h2 * c.h_t;
        c.hk_d = hk_h2 * c.h_d;
        c.hk_ms = hk_m2 * c.m_ms;

        c.rt = c.r * u2 * c.t / c.v;
        c.rt_u = c.rt * (1.0 / u2 + c.r_u / c.r - c.v_u / c.v);
        c.rt_t = c.rt / c.t;
        c.rt_ms = c.rt * (c.r_ms / c.r - c.v_ms / c.v);
        c.rt_re = c.rt * (-c.v_re / c.v);
    }

    /// Set up BL Newton system for the current interval (BLSYS).
    pub fn blsys(&mut self) {
        if self.wake {
            self.blvar(3);
            self.blmid(3);
        } else if self.turb || self.tran {
            self.blvar(2);
            self.blmid(2);
        } else {
            self.blvar(1);
            self.blmid(1);
        }
        if self.simi {
            self.c1 = self.c2;
        }
        if self.tran {
            self.trdif();
        } else if self.simi {
            self.bldif(0);
        } else if !self.turb {
            self.bldif(1);
        } else if self.wake {
            self.bldif(3);
        } else {
            self.bldif(2);
        }
        if self.simi {
            for k in 0..4 {
                for l in 0..5 {
                    self.vs2[k][l] += self.vs1[k][l];
                    self.vs1[k][l] = 0.0;
                }
            }
        }
        // change system over into incompressible Uei and Mach
        let (u1_uei, u1_ms, u2_uei, u2_ms) = (self.c1.u_uei, self.c1.u_ms, self.c2.u_uei, self.c2.u_ms);
        for k in 0..4 {
            let res_u1 = self.vs1[k][3];
            let res_u2 = self.vs2[k][3];
            let res_ms = self.vsm[k];
            self.vs1[k][3] = res_u1 * u1_uei;
            self.vs2[k][3] = res_u2 * u2_uei;
            self.vsm[k] = res_u1 * u1_ms + res_u2 * u2_ms + res_ms;
        }
    }

    /// Dummy system between TE and first wake point (TESYS).
    pub fn tesys(&mut self, cte: f64, tte: f64, dte: f64) {
        self.zero_sys();
        self.blvar(3);
        self.vs1[0][0] = -1.0;
        self.vs2[0][0] = 1.0;
        self.vsrez[0] = cte - self.c2.s;
        self.vs1[1][1] = -1.0;
        self.vs2[1][1] = 1.0;
        self.vsrez[1] = tte - self.c2.t;
        self.vs1[2][2] = -1.0;
        self.vs2[2][2] = 1.0;
        self.vsrez[2] = dte - self.c2.d - self.c2.dw;
    }
}

/// Solve small dense system in place (GAUSS with NRHS=1). z is n x n, r length n.
pub fn gauss4(z: &mut [[f64; 5]; 4], r: &mut [f64; 4]) {
    let nn = 4;
    for np in 0..nn - 1 {
        let np1 = np + 1;
        let mut nx = np;
        for n in np1..nn {
            if z[n][np].abs() - z[nx][np].abs() > 0.0 {
                nx = n;
            }
        }
        let pivot = 1.0 / z[nx][np];
        z[nx][np] = z[np][np];
        for l in np1..nn {
            let temp = z[nx][l] * pivot;
            z[nx][l] = z[np][l];
            z[np][l] = temp;
        }
        let temp = r[nx] * pivot;
        r[nx] = r[np];
        r[np] = temp;
        for k in np1..nn {
            let ztmp = z[k][np];
            for l in np1..nn {
                z[k][l] -= ztmp * z[np][l];
            }
            r[k] -= ztmp * r[np];
        }
    }
    r[nn - 1] /= z[nn - 1][nn - 1];
    for np in (0..nn - 1).rev() {
        for k in np + 1..nn {
            r[np] -= z[np][k] * r[k];
        }
    }
}
