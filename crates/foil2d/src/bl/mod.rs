//! Viscous/inviscid coupling: BL marching, global Newton system setup,
//! block solver and update (port of XFoil xbl.f and BLSOLV from xsolve.f).

mod march;
mod newton;

use crate::blsys::{gauss4, hkin};
use crate::spline::{seval, sinvrt, splind};
use crate::xfoil::{XFoil, DTOR};

/// Limit DSTR so that Hk >= HKLIM (DSLIM).
#[inline]
pub fn dslim(dstr: &mut f64, thet: f64, msq: f64, hklim: f64) {
    let h = *dstr / thet;
    let (hk, hk_h, _) = hkin(h, msq);
    let dh = (hklim - hk).max(0.0) / hk_h;
    *dstr += dh * thet;
}

/// How the "1"-station D sensitivities D1_M are formed for a station.
#[derive(Clone, Copy, Debug, Default)]
pub enum D1Kind {
    #[default]
    Zero,
    Prev { row: usize, d_u: f64, d_m: f64 },
    Te { ute1: f64, ute2: f64, mte1: f64, mte2: f64 },
}

/// Per-station coefficients of the VM rows (filled by SETBL's sequential pass).
#[derive(Clone, Copy, Debug, Default)]
pub struct StCoef {
    pub co: [[f64; 5]; 3],
    pub xi1: f64,
    pub xi2: f64,
    pub d2_u2: f64,
    pub d2_m2: f64,
    pub d1: D1Kind,
    pub u1row: usize,
}

/// out[k][iv] = sum_{jv=1..nsys} M[iv][jv] * v[k][jv], accumulated left to
/// right from 0.0 exactly like the Fortran loops, with 4 rows interleaved so
/// the independent accumulation chains overlap.
fn matvec_rows(m: &[f64], ld: usize, nsys: usize, v: &[&[f64]], out: &mut [&mut [f64]]) {
    let nv = v.len();
    let mut iv = 1;
    while iv + 3 <= nsys {
        let r: [&[f64]; 4] = [&m[iv * ld..], &m[(iv + 1) * ld..], &m[(iv + 2) * ld..], &m[(iv + 3) * ld..]];
        for k in 0..nv {
            let vk = v[k];
            let mut a = [0.0f64; 4];
            for jv in 1..=nsys {
                let x = vk[jv];
                a[0] += r[0][jv] * x;
                a[1] += r[1][jv] * x;
                a[2] += r[2][jv] * x;
                a[3] += r[3][jv] * x;
            }
            for j in 0..4 {
                out[k][iv + j] = a[j];
            }
        }
        iv += 4;
    }
    while iv <= nsys {
        let r = &m[iv * ld..];
        for k in 0..nv {
            let mut a = 0.0;
            for jv in 1..=nsys {
                a += r[jv] * v[k][jv];
            }
            out[k][iv] = a;
        }
        iv += 1;
    }
}

impl XFoil {
    /// BL station -> Newton system line pointers (IBLSYS).
    pub fn iblsys(&mut self) {
        let mut iv = 0;
        for is in 1..=2 {
            for ibl in 2..=self.nbl[is] {
                iv += 1;
                self.isys[is][ibl] = iv;
            }
        }
        self.nsys = iv;
        let nsys = self.nsys;
        if self.va.len() < nsys + 2 {
            self.va = vec![[[0.0; 2]; 3]; nsys + 2];
            self.vb = vec![[[0.0; 2]; 3]; nsys + 2];
            self.vdel = vec![[[0.0; 2]; 3]; nsys + 2];
        }
        // two extra columns (nsys+1, nsys+2) carry VDEL in the blocked solver
        let ldm = (nsys + 3 + 7) & !7;
        if self.ldm != ldm {
            self.ldm = ldm;
            self.vm = vec![0.0; (nsys + 2) * 3 * ldm];
        }
    }

    /// Forced transition arc length location on side `is` (XIFSET).
    pub fn xifset(&mut self, is: usize) {
        if self.xstrip[is] >= 1.0 {
            self.bl.xiforc = self.xssi[is][self.iblte[is]];
            return;
        }
        let n = self.n;
        let chx = self.xte - self.xle;
        let chy = self.yte - self.yle;
        let chsq = chx * chx + chy * chy;
        let mut w1 = vec![0.0; n + 1];
        let mut w2 = vec![0.0; n + 1];
        let mut w3 = vec![0.0; n + 1];
        let mut w4 = vec![0.0; n + 1];
        for i in 1..=n {
            w1[i] = ((self.x[i] - self.xle) * chx + (self.y[i] - self.yle) * chy) / chsq;
            w2[i] = ((self.y[i] - self.yle) * chx - (self.x[i] - self.xle) * chy) / chsq;
        }
        splind(&w1, &mut w3, &self.s, n, -999.0, -999.0);
        splind(&w2, &mut w4, &self.s, n, -999.0, -999.0);
        if is == 1 {
            let mut str_ = self.sle + (self.s[1] - self.sle) * self.xstrip[is];
            sinvrt(&mut str_, self.xstrip[is], &w1, &w3, &self.s, n);
            self.bl.xiforc = (self.sst - str_).min(self.xssi[is][self.iblte[is]]);
        } else {
            let mut str_ = self.sle + (self.s[n] - self.sle) * self.xstrip[is];
            sinvrt(&mut str_, self.xstrip[is], &w1, &w3, &self.s, n);
            self.bl.xiforc = (str_ - self.sst).min(self.xssi[is][self.iblte[is]]);
        }
        if self.bl.xiforc < 0.0 {
            if self.verbose {
                crate::outln!("\n ***  Stagnation point is past trip on side{:2}  ***", is);
            }
            self.bl.xiforc = self.xssi[is][self.iblte[is]];
        }
    }

    /// Store station results into BL arrays (shared tail of MRCHUE/MRCHDU).
    fn store_station(&mut self, is: usize, ibl: usize, ami: f64, cti: f64, thi: f64, dsi: f64, uei: f64) {
        if ibl < self.itran[is] {
            self.ctau[is][ibl] = ami;
        }
        if ibl >= self.itran[is] {
            self.ctau[is][ibl] = cti;
        }
        self.thet[is][ibl] = thi;
        self.dstr[is][ibl] = dsi;
        self.uedg[is][ibl] = uei;
        self.mass[is][ibl] = dsi * uei;
        let c2 = &self.bl.c2;
        self.tau[is][ibl] = 0.5 * c2.r * c2.u * c2.u * c2.cf;
        self.dis[is][ibl] = c2.r * c2.u * c2.u * c2.u * c2.di * c2.hs * 0.5;
        self.ctq[is][ibl] = c2.cq;
        self.delt[is][ibl] = c2.de;
        self.tstr[is][ibl] = c2.hs * c2.t;
    }

    fn te_quantities(&self) -> (f64, f64, f64) {
        let (i1, i2) = (self.iblte[1], self.iblte[2]);
        let tte = self.thet[1][i1] + self.thet[2][i2];
        let dte = self.dstr[1][i1] + self.dstr[2][i2] + self.ante;
        let cte = (self.ctau[1][i1] * self.thet[1][i1] + self.ctau[2][i2] * self.thet[2][i2]) / tte;
        (cte, tte, dte)
    }

    /// Fallback extrapolation & secondary vars when station Newton fails badly.
    #[allow(clippy::too_many_arguments)]
    fn station_recover(
        &mut self,
        is: usize,
        ibl: usize,
        dmax: f64,
        xsi: f64,
        ami: &mut f64,
        cti: &mut f64,
        thi: &mut f64,
        dsi: &mut f64,
        uei: &mut f64,
        dswaki: f64,
        cte: f64,
        tte: f64,
        dte: f64,
        mrchdu: bool,
    ) {
        let ibm = ibl - 1;
        // a NaN residual counts as a failure, as in the Fortran
        if (dmax > 0.1 || dmax.is_nan()) && ibl > 3 {
            if ibl <= self.iblte[is] {
                *thi = self.thet[is][ibm] * (self.xssi[is][ibl] / self.xssi[is][ibm]).sqrt();
                *dsi = self.dstr[is][ibm] * (self.xssi[is][ibl] / self.xssi[is][ibm]).sqrt();
                if mrchdu {
                    *uei = self.uedg[is][ibm];
                }
            } else if ibl == self.iblte[is] + 1 {
                *cti = cte;
                *thi = tte;
                *dsi = dte;
                if mrchdu {
                    *uei = self.uedg[is][ibm];
                }
            } else {
                *thi = self.thet[is][ibm];
                let ratlen = (self.xssi[is][ibl] - self.xssi[is][ibm]) / (10.0 * self.dstr[is][ibm]);
                *dsi = (self.dstr[is][ibm] + *thi * ratlen) / (1.0 + ratlen);
                if mrchdu {
                    *uei = self.uedg[is][ibm];
                }
            }
            if ibl == self.itran[is] {
                *cti = 0.05;
            }
            if ibl > self.itran[is] {
                *cti = self.ctau[is][ibm];
            }
            if !mrchdu {
                *uei = self.uedg[is][ibl];
                if ibl > 2 && ibl < self.nbl[is] {
                    *uei = 0.5 * (self.uedg[is][ibl - 1] + self.uedg[is][ibl + 1]);
                }
            }
        }
        // label 109
        self.bl.blprv(xsi, *ami, *cti, *thi, *dsi, dswaki, *uei);
        self.bl.blkin();
        if !self.bl.simi && !self.bl.turb {
            self.bl.trchek();
            *ami = self.bl.c2.ampl;
            if self.bl.tran {
                self.itran[is] = ibl;
            } else {
                self.itran[is] = ibl + 2;
            }
        }
        if ibl < self.itran[is] {
            self.bl.blvar(1);
        }
        if ibl >= self.itran[is] {
            self.bl.blvar(2);
        }
        if self.bl.wake {
            self.bl.blvar(3);
        }
        if ibl < self.itran[is] {
            self.bl.blmid(1);
        }
        if ibl >= self.itran[is] {
            self.bl.blmid(2);
        }
        if self.bl.wake {
            self.bl.blmid(3);
        }
    }

    /// Custom block solver for the coupled Newton system (BLSOLV).
    /// Uses the cache-blocked, bit-exact reformulation in `blsolv.rs`.
    pub fn blsolv(&mut self) {
        #[cfg(feature = "phase-timing")]
        let _timer = crate::phase_timing::enter(crate::phase_timing::Phase::Solve);
        let nsys = self.nsys;
        let ivte1 = self.isys[1][self.iblte[1]];
        let ivz = self.isys[2][self.iblte[2] + 1];
        let n = self.n;
        let vacc = [self.vaccel, self.vaccel * 2.0 / (self.s[n] - self.s[1]), self.vaccel * 2.0 / (self.s[n] - self.s[1])];
        crate::blsolv::blsolv_blocked(&mut self.vm, self.ldm, &mut self.va, &self.vb, &self.vz, &mut self.vdel, nsys, ivte1, ivz, vacc);
    }
}
