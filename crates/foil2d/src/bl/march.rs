//! Boundary-layer marches: inverse-mode initialisation (MRCHUE) and the
//! direct march with the current Ue (MRCHDU).

use super::*;

impl XFoil {

    /// Direct-mode BL march with Ue, inverse at separation (MRCHUE).
    // MAX(MIN(..)) as in the Fortran; f64::clamp differs for NaN
    #[allow(clippy::manual_clamp)]
    pub fn mrchue(&mut self) {
        #[cfg(feature = "phase-timing")]
        let _timer = crate::phase_timing::enter(crate::phase_timing::Phase::MarchUe);
        let hlmax = 3.8;
        let htmax = 2.5;
        for is in 1..=2 {
            self.bl.amcrit = self.ncrit(is);
            if self.verbose {
                crate::outln!("    side  {} ...", is);
            }
            self.xifset(is);
            let ibl = 2;
            let mut xsi = self.xssi[is][ibl];
            let mut uei = self.uedg[is][ibl];
            // stagnation-point similarity station (BULE is in COMMON in XFoil:
            // the similarity equations read it)
            let bule = 1.0;
            self.bl.bule = bule;
            let ucon = uei / xsi.powf(bule);
            let tsq = 0.45 / (ucon * (5.0 * bule + 1.0) * self.bl.reybl) * xsi.powf(1.0 - bule);
            let mut thi = tsq.sqrt();
            let mut dsi = 2.2 * thi;
            let mut ami = 0.0;
            let mut cti = 0.03;
            self.bl.tran = false;
            self.bl.turb = false;
            self.itran[is] = self.iblte[is];

            let (mut cte, mut tte, mut dte) = (0.0, 0.0, 0.0);
            for ibl in 2..=self.nbl[is] {
                self.bl.simi = ibl == 2;
                self.bl.wake = ibl > self.iblte[is];
                xsi = self.xssi[is][ibl];
                uei = self.uedg[is][ibl];
                let dswaki = if self.bl.wake { self.wgap[ibl - self.iblte[is]] } else { 0.0 };
                let mut direct = true;
                let mut dmax = 0.0;
                let mut htarg = 0.0;
                let mut hmax = 0.0;
                let mut converged = false;
                for _itbl in 1..=25 {
                    self.bl.blprv(xsi, ami, cti, thi, dsi, dswaki, uei);
                    self.bl.blkin();
                    if !self.bl.simi && !self.bl.turb {
                        self.bl.trchek();
                        ami = self.bl.c2.ampl;
                        if self.bl.tran {
                            self.itran[is] = ibl;
                            if cti <= 0.0 {
                                cti = 0.03;
                                self.bl.c2.s = cti;
                            }
                        } else {
                            self.itran[is] = ibl + 2;
                        }
                    }
                    if ibl == self.iblte[is] + 1 {
                        (cte, tte, dte) = self.te_quantities();
                        self.bl.tesys(cte, tte, dte);
                    } else {
                        self.bl.blsys();
                    }

                    if direct {
                        self.bl.vs2[3] = [0.0, 0.0, 0.0, 1.0, self.bl.vs2[3][4]];
                        self.bl.vsrez[3] = 0.0;
                        let mut z = self.bl.vs2;
                        let mut r = self.bl.vsrez;
                        gauss4(&mut z, &mut r);
                        self.bl.vsrez = r;
                        let vr = r;
                        dmax = (vr[1] / thi).abs().max((vr[2] / dsi).abs());
                        if ibl < self.itran[is] {
                            dmax = dmax.max((vr[0] / 10.0).abs());
                        }
                        if ibl >= self.itran[is] {
                            dmax = dmax.max((vr[0] / cti).abs());
                        }
                        let mut rlx = 1.0;
                        if dmax > 0.3 {
                            rlx = 0.3 / dmax;
                        }
                        if ibl != self.iblte[is] + 1 {
                            let msq = uei * uei * self.bl.hstinv / (self.bl.gm1bl * (1.0 - 0.5 * uei * uei * self.bl.hstinv));
                            let htest = (dsi + rlx * vr[2]) / (thi + rlx * vr[1]);
                            let (hktest, _, _) = hkin(htest, msq);
                            if ibl < self.itran[is] {
                                hmax = hlmax;
                            }
                            if ibl >= self.itran[is] {
                                hmax = htmax;
                            }
                            direct = hktest < hmax;
                        }
                        if direct {
                            if ibl >= self.itran[is] {
                                cti += rlx * vr[0];
                            }
                            thi += rlx * vr[1];
                            dsi += rlx * vr[2];
                        } else {
                            let c1 = &self.bl.c1;
                            let (x1, x2, t1, hk1) = (c1.x, self.bl.c2.x, c1.t, c1.hk);
                            if ibl < self.itran[is] {
                                htarg = hk1 + 0.03 * (x2 - x1) / t1;
                            } else if ibl == self.itran[is] {
                                htarg = hk1 + (0.03 * (self.bl.xt - x1) - 0.15 * (x2 - self.bl.xt)) / t1;
                            } else if self.bl.wake {
                                let cnst = 0.03 * (x2 - x1) / t1;
                                let mut hk2 = hk1;
                                for _ in 0..3 {
                                    hk2 -= (hk2 + cnst * (hk2 - 1.0).powi(3) - hk1) / (1.0 + 3.0 * cnst * (hk2 - 1.0).powi(2));
                                }
                                htarg = hk2;
                            } else {
                                htarg = hk1 - 0.15 * (x2 - x1) / t1;
                            }
                            if self.bl.wake {
                                htarg = htarg.max(1.01);
                            } else {
                                htarg = htarg.max(hmax);
                            }
                            if self.verbose {
                                crate::outln!(" MRCHUE: Inverse mode at{:4}     Hk ={:8.3}", ibl, htarg);
                            }
                            continue;
                        }
                    } else {
                        let c2 = self.bl.c2;
                        self.bl.vs2[3] = [0.0, c2.hk_t, c2.hk_d, c2.hk_u, self.bl.vs2[3][4]];
                        self.bl.vsrez[3] = htarg - c2.hk;
                        let mut z = self.bl.vs2;
                        let mut r = self.bl.vsrez;
                        gauss4(&mut z, &mut r);
                        self.bl.vsrez = r;
                        dmax = (r[1] / thi).abs().max((r[2] / dsi).abs()).max((r[3] / uei).abs());
                        if ibl >= self.itran[is] {
                            dmax = dmax.max((r[0] / cti).abs());
                        }
                        let mut rlx = 1.0;
                        if dmax > 0.3 {
                            rlx = 0.3 / dmax;
                        }
                        if ibl >= self.itran[is] {
                            cti += rlx * r[0];
                        }
                        thi += rlx * r[1];
                        dsi += rlx * r[2];
                        uei += rlx * r[3];
                    }
                    if ibl >= self.itran[is] {
                        cti = cti.min(0.30).max(0.0000001);
                    }
                    let hklim = if ibl <= self.iblte[is] { 1.02 } else { 1.00005 };
                    let msq = uei * uei * self.bl.hstinv / (self.bl.gm1bl * (1.0 - 0.5 * uei * uei * self.bl.hstinv));
                    let mut dsw = dsi - dswaki;
                    dslim(&mut dsw, thi, msq, hklim);
                    dsi = dsw + dswaki;
                    if dmax <= 1.0e-5 {
                        converged = true;
                        break;
                    }
                }
                if !converged {
                    if self.verbose {
                        crate::outln!(" MRCHUE: Convergence failed at{:4}  side{:2}    Res ={}", ibl, is, crate::fmt::e_fmt(dmax, 12, 4));
                    }
                    self.station_recover(
                        is, ibl, dmax, xsi, &mut ami, &mut cti, &mut thi, &mut dsi, &mut uei, dswaki, cte, tte, dte, false,
                    );
                }
                // label 110
                self.store_station(is, ibl, ami, cti, thi, dsi, uei);
                self.bl.blprv(xsi, ami, cti, thi, dsi, dswaki, uei);
                self.bl.blkin();
                self.bl.c1 = self.bl.c2;
                if self.bl.tran || ibl == self.iblte[is] {
                    self.bl.turb = true;
                    self.tforce[is] = self.bl.trforc;
                    self.xssitr[is] = self.bl.xt;
                }
                self.bl.tran = false;
                if ibl == self.iblte[is] {
                    thi = self.thet[1][self.iblte[1]] + self.thet[2][self.iblte[2]];
                    dsi = self.dstr[1][self.iblte[1]] + self.dstr[2][self.iblte[2]] + self.ante;
                }
            }
        }
    }

    /// Mixed-mode BL march with Ue-Hk relation (MRCHDU).
    // MAX(MIN(..)) as in the Fortran; f64::clamp differs for NaN
    #[allow(clippy::manual_clamp)]
    pub fn mrchdu(&mut self) {
        #[cfg(feature = "phase-timing")]
        let _timer = crate::phase_timing::enter(crate::phase_timing::Phase::MarchDu);
        const DEPS: f64 = 5.0e-6;
        let senswt = 1000.0;
        let mut sens = 0.0;
        let mut sennew = 0.0;
        for is in 1..=2 {
            self.bl.amcrit = self.ncrit(is);
            self.xifset(is);
            self.bl.bule = 1.0;
            let itrold = self.itran[is];
            self.bl.tran = false;
            self.bl.turb = false;
            self.itran[is] = self.iblte[is];
            let (mut cte, mut tte, mut dte) = (0.0, 0.0, 0.0);
            let mut ami = 0.0;
            for ibl in 2..=self.nbl[is] {
                self.bl.simi = ibl == 2;
                self.bl.wake = ibl > self.iblte[is];
                let xsi = self.xssi[is][ibl];
                let mut uei = self.uedg[is][ibl];
                let mut thi = self.thet[is][ibl];
                let mut dsi = self.dstr[is][ibl];
                let mut cti;
                if ibl < itrold {
                    ami = self.ctau[is][ibl];
                    cti = 0.03;
                } else {
                    cti = self.ctau[is][ibl];
                    if cti <= 0.0 {
                        cti = 0.03;
                    }
                }
                let dswaki = if self.bl.wake { self.wgap[ibl - self.iblte[is]] } else { 0.0 };
                if ibl <= self.iblte[is] {
                    dsi = (dsi - dswaki).max(1.02000 * thi) + dswaki;
                }
                if ibl > self.iblte[is] {
                    dsi = (dsi - dswaki).max(1.00005 * thi) + dswaki;
                }
                let mut ueref = 0.0;
                let mut hkref = 0.0;
                let mut dmax = 0.0;
                let mut converged = false;
                for itbl in 1..=25 {
                    self.bl.blprv(xsi, ami, cti, thi, dsi, dswaki, uei);
                    self.bl.blkin();
                    if !self.bl.simi && !self.bl.turb {
                        self.bl.trchek();
                        ami = self.bl.c2.ampl;
                        if self.bl.tran {
                            self.itran[is] = ibl;
                        } else {
                            self.itran[is] = ibl + 2;
                        }
                    }
                    if ibl == self.iblte[is] + 1 {
                        (cte, tte, dte) = self.te_quantities();
                        self.bl.tesys(cte, tte, dte);
                    } else {
                        self.bl.blsys();
                    }
                    if itbl == 1 {
                        ueref = self.bl.c2.u;
                        hkref = self.bl.c2.hk;
                        if ibl < self.itran[is] && ibl >= itrold {
                            let uem = self.uedg[is][ibl - 1];
                            let dsm = self.dstr[is][ibl - 1];
                            let thm = self.thet[is][ibl - 1];
                            let msq = uem * uem * self.bl.hstinv / (self.bl.gm1bl * (1.0 - 0.5 * uem * uem * self.bl.hstinv));
                            hkref = hkin(dsm / thm, msq).0;
                        }
                        if ibl < itrold {
                            if self.bl.tran {
                                self.ctau[is][ibl] = 0.03;
                            }
                            if self.bl.turb {
                                self.ctau[is][ibl] = self.ctau[is][ibl - 1];
                            }
                            if self.bl.tran || self.bl.turb {
                                cti = self.ctau[is][ibl];
                                self.bl.c2.s = cti;
                            }
                        }
                    }
                    let c2 = self.bl.c2;
                    if self.bl.simi || ibl == self.iblte[is] + 1 {
                        self.bl.vs2[3] = [0.0, 0.0, 0.0, c2.u_uei, self.bl.vs2[3][4]];
                        self.bl.vsrez[3] = ueref - c2.u;
                    } else {
                        if itbl <= 15 {
                            let mut vtmp = self.bl.vs2;
                            let mut vztmp = self.bl.vsrez;
                            vtmp[3] = [0.0, c2.hk_t, c2.hk_d, c2.hk_u * c2.u_uei, vtmp[3][4]];
                            vztmp[3] = 1.0;
                            gauss4(&mut vtmp, &mut vztmp);
                            sennew = senswt * vztmp[3] * hkref / ueref;
                            if itbl <= 5 {
                                sens = sennew;
                            } else {
                                sens = 0.5 * (sens + sennew);
                            }
                        }
                        self.bl.vs2[3] = [
                            0.0,
                            c2.hk_t * hkref,
                            c2.hk_d * hkref,
                            (c2.hk_u * hkref + sens / ueref) * c2.u_uei,
                            self.bl.vs2[3][4],
                        ];
                        self.bl.vsrez[3] = -(hkref * hkref) * (c2.hk / hkref - 1.0) - sens * (c2.u / ueref - 1.0);
                    }
                    let mut z = self.bl.vs2;
                    let mut r = self.bl.vsrez;
                    gauss4(&mut z, &mut r);
                    self.bl.vsrez = r;
                    dmax = (r[1] / thi).abs().max((r[2] / dsi).abs()).max((r[3] / uei).abs());
                    if ibl >= self.itran[is] {
                        dmax = dmax.max((r[0] / (10.0 * cti)).abs());
                    }
                    let mut rlx = 1.0;
                    if dmax > 0.3 {
                        rlx = 0.3 / dmax;
                    }
                    if ibl < self.itran[is] {
                        ami += rlx * r[0];
                    }
                    if ibl >= self.itran[is] {
                        cti += rlx * r[0];
                    }
                    thi += rlx * r[1];
                    dsi += rlx * r[2];
                    uei += rlx * r[3];
                    if ibl >= self.itran[is] {
                        cti = cti.min(0.30).max(0.0000001);
                    }
                    let hklim = if ibl <= self.iblte[is] { 1.02 } else { 1.00005 };
                    let msq = uei * uei * self.bl.hstinv / (self.bl.gm1bl * (1.0 - 0.5 * uei * uei * self.bl.hstinv));
                    let mut dsw = dsi - dswaki;
                    dslim(&mut dsw, thi, msq, hklim);
                    dsi = dsw + dswaki;
                    if dmax <= DEPS {
                        converged = true;
                        break;
                    }
                }
                if !converged {
                    if self.verbose {
                        crate::outln!(" MRCHDU: Convergence failed at{:4}  side{:2}    Res ={}", ibl, is, crate::fmt::e_fmt(dmax, 12, 4));
                    }
                    self.station_recover(
                        is, ibl, dmax, xsi, &mut ami, &mut cti, &mut thi, &mut dsi, &mut uei, dswaki, cte, tte, dte, true,
                    );
                }
                sens = sennew;
                self.store_station(is, ibl, ami, cti, thi, dsi, uei);
                self.bl.blprv(xsi, ami, cti, thi, dsi, dswaki, uei);
                self.bl.blkin();
                self.bl.c1 = self.bl.c2;
                if self.bl.tran || ibl == self.iblte[is] {
                    self.bl.turb = true;
                    self.tforce[is] = self.bl.trforc;
                    self.xssitr[is] = self.bl.xt;
                }
                self.bl.tran = false;
            }
        }
    }
}
