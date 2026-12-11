//! Secondary station variables (BLVAR) and midpoint skin friction (BLMID).

use super::*;

impl BlSys {

    /// All secondary "2" variables (BLVAR). ityp: 1 lam, 2 turb, 3 wake.
    pub fn blvar(&mut self, ityp: i32) {
        let p = self.par;
        let c = &mut self.c2;
        if ityp == 3 {
            c.hk = c.hk.max(1.00005);
        } else {
            c.hk = c.hk.max(1.05000);
        }
        let hk2 = c.hk;
        let h2 = c.h;
        let rt2 = c.rt;
        let m2 = c.m;

        let (hc, hc_hk2, hc_m2) = hct(hk2, m2);
        c.hc = hc;
        c.hc_u = hc_hk2 * c.hk_u + hc_m2 * c.m_u;
        c.hc_t = hc_hk2 * c.hk_t;
        c.hc_d = hc_hk2 * c.hk_d;
        c.hc_ms = hc_hk2 * c.hk_ms + hc_m2 * c.m_ms;

        let (hs, hs_hk2, hs_rt2, hs_m2) = if ityp == 1 { hsl(hk2, rt2, m2) } else { hst(hk2, rt2, m2) };
        c.hs = hs;
        c.hs_u = hs_hk2 * c.hk_u + hs_rt2 * c.rt_u + hs_m2 * c.m_u;
        c.hs_t = hs_hk2 * c.hk_t + hs_rt2 * c.rt_t;
        c.hs_d = hs_hk2 * c.hk_d;
        c.hs_ms = hs_hk2 * c.hk_ms + hs_rt2 * c.rt_ms + hs_m2 * c.m_ms;
        c.hs_re = hs_rt2 * c.rt_re;

        // normalized slip velocity Us
        c.us = 0.5 * hs * (1.0 - (hk2 - 1.0) / (p.gbcon * h2));
        let us2_hs2 = 0.5 * (1.0 - (hk2 - 1.0) / (p.gbcon * h2));
        let us2_hk2 = 0.5 * hs * (-1.0 / (p.gbcon * h2));
        let us2_h2 = 0.5 * hs * (hk2 - 1.0) / (p.gbcon * h2 * h2);
        c.us_u = us2_hs2 * c.hs_u + us2_hk2 * c.hk_u;
        c.us_t = us2_hs2 * c.hs_t + us2_hk2 * c.hk_t + us2_h2 * c.h_t;
        c.us_d = us2_hs2 * c.hs_d + us2_hk2 * c.hk_d + us2_h2 * c.h_d;
        c.us_ms = us2_hs2 * c.hs_ms + us2_hk2 * c.hk_ms;
        c.us_re = us2_hs2 * c.hs_re;

        if ityp <= 2 && c.us > 0.95 {
            c.us = 0.98;
            c.us_u = 0.0;
            c.us_t = 0.0;
            c.us_d = 0.0;
            c.us_ms = 0.0;
            c.us_re = 0.0;
        }
        if ityp == 3 && c.us > 0.99995 {
            c.us = 0.99995;
            c.us_u = 0.0;
            c.us_t = 0.0;
            c.us_d = 0.0;
            c.us_ms = 0.0;
            c.us_re = 0.0;
        }

        // equilibrium wake layer shear coefficient (Ctau)EQ ** 1/2
        let mut hkc = hk2 - 1.0;
        let mut hkc_hk2 = 1.0;
        let mut hkc_rt2 = 0.0;
        if ityp == 2 {
            let gcc = p.gccon;
            hkc = hk2 - 1.0 - gcc / rt2;
            hkc_hk2 = 1.0;
            hkc_rt2 = gcc / (rt2 * rt2);
            if hkc < 0.01 {
                hkc = 0.01;
                hkc_hk2 = 0.0;
                hkc_rt2 = 0.0;
            }
        }
        let hkb = hk2 - 1.0;
        let usb = 1.0 - c.us;
        let ctc = p.ctcon;
        let den = usb * h2 * hk2 * hk2;
        c.cq = (ctc * hs * hkb * hkc * hkc / den).sqrt();
        let cq = c.cq;
        let cq2_hs2 = ctc * hkb * hkc * hkc / den * 0.5 / cq;
        let cq2_us2 = ctc * hs * hkb * hkc * hkc / den / usb * 0.5 / cq;
        let cq2_hk2 = ctc * hs * hkc * hkc / den * 0.5 / cq
            - ctc * hs * hkb * hkc * hkc / (usb * h2 * hk2 * hk2 * hk2) * 2.0 * 0.5 / cq
            + ctc * hs * hkb * hkc / den * 2.0 * 0.5 / cq * hkc_hk2;
        let cq2_rt2 = ctc * hs * hkb * hkc / den * 2.0 * 0.5 / cq * hkc_rt2;
        let cq2_h2 = -ctc * hs * hkb * hkc * hkc / den / h2 * 0.5 / cq;

        c.cq_u = cq2_hs2 * c.hs_u + cq2_us2 * c.us_u + cq2_hk2 * c.hk_u;
        c.cq_t = cq2_hs2 * c.hs_t + cq2_us2 * c.us_t + cq2_hk2 * c.hk_t;
        c.cq_d = cq2_hs2 * c.hs_d + cq2_us2 * c.us_d + cq2_hk2 * c.hk_d;
        c.cq_ms = cq2_hs2 * c.hs_ms + cq2_us2 * c.us_ms + cq2_hk2 * c.hk_ms;
        c.cq_re = cq2_hs2 * c.hs_re + cq2_us2 * c.us_re;

        c.cq_u += cq2_rt2 * c.rt_u;
        c.cq_t += cq2_h2 * c.h_t + cq2_rt2 * c.rt_t;
        c.cq_d += cq2_h2 * c.h_d;
        c.cq_ms += cq2_rt2 * c.rt_ms;
        c.cq_re += cq2_rt2 * c.rt_re;

        // skin friction (turbulent CFT is also reused for the wall dissipation
        // below: same arguments, so the result is identical to recomputing it)
        let cft_t = if ityp == 2 { cft(hk2, rt2, m2, p.cffac) } else { (0.0, 0.0, 0.0, 0.0) };
        let (cf2, cf2_hk2, cf2_rt2, cf2_m2);
        if ityp == 3 {
            cf2 = 0.0;
            cf2_hk2 = 0.0;
            cf2_rt2 = 0.0;
            cf2_m2 = 0.0;
        } else if ityp == 1 {
            (cf2, cf2_hk2, cf2_rt2, cf2_m2) = cfl(hk2, rt2, m2);
        } else {
            let (a, b, cc, d) = cft_t;
            let (la, lb, lc, ld) = cfl(hk2, rt2, m2);
            if la > a {
                (cf2, cf2_hk2, cf2_rt2, cf2_m2) = (la, lb, lc, ld);
            } else {
                (cf2, cf2_hk2, cf2_rt2, cf2_m2) = (a, b, cc, d);
            }
        }
        c.cf = cf2;
        c.cf_u = cf2_hk2 * c.hk_u + cf2_rt2 * c.rt_u + cf2_m2 * c.m_u;
        c.cf_t = cf2_hk2 * c.hk_t + cf2_rt2 * c.rt_t;
        c.cf_d = cf2_hk2 * c.hk_d;
        c.cf_ms = cf2_hk2 * c.hk_ms + cf2_rt2 * c.rt_ms + cf2_m2 * c.m_ms;
        c.cf_re = cf2_rt2 * c.rt_re;

        // dissipation function 2 CD / H*
        if ityp == 1 {
            let (di, di_hk2, di_rt2) = dil(hk2, rt2);
            c.di = di;
            c.di_u = di_hk2 * c.hk_u + di_rt2 * c.rt_u;
            c.di_t = di_hk2 * c.hk_t + di_rt2 * c.rt_t;
            c.di_d = di_hk2 * c.hk_d;
            c.di_s = 0.0;
            c.di_ms = di_hk2 * c.hk_ms + di_rt2 * c.rt_ms;
            c.di_re = di_rt2 * c.rt_re;
        } else if ityp == 2 {
            let (cf2t, cf2t_hk2, cf2t_rt2, cf2t_m2) = cft_t;
            let cf2t_u2 = cf2t_hk2 * c.hk_u + cf2t_rt2 * c.rt_u + cf2t_m2 * c.m_u;
            let cf2t_t2 = cf2t_hk2 * c.hk_t + cf2t_rt2 * c.rt_t;
            let cf2t_d2 = cf2t_hk2 * c.hk_d;
            let cf2t_ms = cf2t_hk2 * c.hk_ms + cf2t_rt2 * c.rt_ms + cf2t_m2 * c.m_ms;
            let cf2t_re = cf2t_rt2 * c.rt_re;

            c.di = (0.5 * cf2t * c.us) * 2.0 / hs;
            let di2_hs2 = -(0.5 * cf2t * c.us) * 2.0 / (hs * hs);
            let di2_us2 = (0.5 * cf2t) * 2.0 / hs;
            let di2_cf2t = (0.5 * c.us) * 2.0 / hs;

            c.di_s = 0.0;
            c.di_u = di2_hs2 * c.hs_u + di2_us2 * c.us_u + di2_cf2t * cf2t_u2;
            c.di_t = di2_hs2 * c.hs_t + di2_us2 * c.us_t + di2_cf2t * cf2t_t2;
            c.di_d = di2_hs2 * c.hs_d + di2_us2 * c.us_d + di2_cf2t * cf2t_d2;
            c.di_ms = di2_hs2 * c.hs_ms + di2_us2 * c.us_ms + di2_cf2t * cf2t_ms;
            c.di_re = di2_hs2 * c.hs_re + di2_us2 * c.us_re + di2_cf2t * cf2t_re;

            let grt = rt2.ln();
            let hmin = 1.0 + 2.1 / grt;
            let hm_rt2 = -(2.1 / (grt * grt)) / rt2;
            let fl = (hk2 - 1.0) / (hmin - 1.0);
            let fl_hk2 = 1.0 / (hmin - 1.0);
            let fl_rt2 = (-fl / (hmin - 1.0)) * hm_rt2;
            let tfl = fl.tanh();
            let dfac = 0.5 + 0.5 * tfl;
            let df_fl = 0.5 * (1.0 - tfl * tfl);
            let df_hk2 = df_fl * fl_hk2;
            let df_rt2 = df_fl * fl_rt2;

            c.di_s *= dfac;
            c.di_u = c.di_u * dfac + c.di * (df_hk2 * c.hk_u + df_rt2 * c.rt_u);
            c.di_t = c.di_t * dfac + c.di * (df_hk2 * c.hk_t + df_rt2 * c.rt_t);
            c.di_d = c.di_d * dfac + c.di * (df_hk2 * c.hk_d);
            c.di_ms = c.di_ms * dfac + c.di * (df_hk2 * c.hk_ms + df_rt2 * c.rt_ms);
            c.di_re = c.di_re * dfac + c.di * (df_rt2 * c.rt_re);
            c.di *= dfac;
        } else {
            c.di = 0.0;
            c.di_s = 0.0;
            c.di_u = 0.0;
            c.di_t = 0.0;
            c.di_d = 0.0;
            c.di_ms = 0.0;
            c.di_re = 0.0;
        }

        // turbulent outer layer contribution
        if ityp != 1 {
            let s2 = c.s;
            let us = c.us;
            let dd = s2 * s2 * (0.995 - us) * 2.0 / hs;
            let dd_hs2 = -s2 * s2 * (0.995 - us) * 2.0 / (hs * hs);
            let dd_us2 = -s2 * s2 * 2.0 / hs;
            let dd_s2 = s2 * 2.0 * (0.995 - us) * 2.0 / hs;
            c.di += dd;
            c.di_s = dd_s2;
            c.di_u += dd_hs2 * c.hs_u + dd_us2 * c.us_u;
            c.di_t += dd_hs2 * c.hs_t + dd_us2 * c.us_t;
            c.di_d += dd_hs2 * c.hs_d + dd_us2 * c.us_d;
            c.di_ms += dd_hs2 * c.hs_ms + dd_us2 * c.us_ms;
            c.di_re += dd_hs2 * c.hs_re + dd_us2 * c.us_re;

            let dd = 0.15 * (0.995 - us) * (0.995 - us) / rt2 * 2.0 / hs;
            let dd_us2 = -0.15 * (0.995 - us) * 2.0 / rt2 * 2.0 / hs;
            let dd_hs2 = -dd / hs;
            let dd_rt2 = -dd / rt2;
            c.di += dd;
            c.di_u += dd_hs2 * c.hs_u + dd_us2 * c.us_u + dd_rt2 * c.rt_u;
            c.di_t += dd_hs2 * c.hs_t + dd_us2 * c.us_t + dd_rt2 * c.rt_t;
            c.di_d += dd_hs2 * c.hs_d + dd_us2 * c.us_d;
            c.di_ms += dd_hs2 * c.hs_ms + dd_us2 * c.us_ms + dd_rt2 * c.rt_ms;
            c.di_re += dd_hs2 * c.hs_re + dd_us2 * c.us_re + dd_rt2 * c.rt_re;
        }

        if ityp == 2 {
            // Exact upper bound on `dil(hk2, rt2)`: for hk2 >= 4.0, di2l <= 0.207/rt2;
            // for hk2 < 4.0, (4-hk2)^5.5 <= max(1.0, (4-hk2)^6). Skipping `dil` when
            // the strict upper bound <= c.di is bit-identical and avoids two `powf`s.
            let di2l_upper = if hk2 >= 4.0 {
                0.207 / rt2
            } else {
                let d = 4.0 - hk2;
                let d2 = d * d;
                let d6 = (d2 * d2 * d2).max(1.0);
                (0.00205 * d6 + 0.207) / rt2
            };
            if di2l_upper > c.di {
                let (di2l, di2l_hk2, di2l_rt2) = dil(hk2, rt2);
                if di2l > c.di {
                    c.di = di2l;
                    c.di_s = 0.0;
                    c.di_u = di2l_hk2 * c.hk_u + di2l_rt2 * c.rt_u;
                    c.di_t = di2l_hk2 * c.hk_t + di2l_rt2 * c.rt_t;
                    c.di_d = di2l_hk2 * c.hk_d;
                    c.di_ms = di2l_hk2 * c.hk_ms + di2l_rt2 * c.rt_ms;
                    c.di_re = di2l_rt2 * c.rt_re;
                }
            }
        }

        if ityp == 3 {
            let (di2l, di2l_hk2, di2l_rt2) = dilw(hk2, rt2);
            if di2l > c.di {
                c.di = di2l;
                c.di_s = 0.0;
                c.di_u = di2l_hk2 * c.hk_u + di2l_rt2 * c.rt_u;
                c.di_t = di2l_hk2 * c.hk_t + di2l_rt2 * c.rt_t;
                c.di_d = di2l_hk2 * c.hk_d;
                c.di_ms = di2l_hk2 * c.hk_ms + di2l_rt2 * c.rt_ms;
                c.di_re = di2l_rt2 * c.rt_re;
            }
            c.di *= 2.0;
            c.di_s *= 2.0;
            c.di_u *= 2.0;
            c.di_t *= 2.0;
            c.di_d *= 2.0;
            c.di_ms *= 2.0;
            c.di_re *= 2.0;
        }

        // BL thickness (Delta) from simplified Green's correlation
        c.de = (3.15 + 1.72 / (hk2 - 1.0)) * c.t + c.d;
        let de2_hk2 = (-1.72 / ((hk2 - 1.0) * (hk2 - 1.0))) * c.t;
        c.de_u = de2_hk2 * c.hk_u;
        c.de_t = de2_hk2 * c.hk_t + (3.15 + 1.72 / (hk2 - 1.0));
        c.de_d = de2_hk2 * c.hk_d + 1.0;
        c.de_ms = de2_hk2 * c.hk_ms;
        let hdmax = 12.0;
        if c.de > hdmax * c.t {
            c.de = hdmax * c.t;
            c.de_u = 0.0;
            c.de_t = hdmax;
            c.de_d = 0.0;
            c.de_ms = 0.0;
        }
    }

    /// Midpoint skin friction CFM (BLMID).
    pub fn blmid(&mut self, ityp: i32) {
        if self.simi {
            let c2 = self.c2;
            let c1 = &mut self.c1;
            c1.hk = c2.hk;
            c1.hk_t = c2.hk_t;
            c1.hk_d = c2.hk_d;
            c1.hk_u = c2.hk_u;
            c1.hk_ms = c2.hk_ms;
            c1.rt = c2.rt;
            c1.rt_t = c2.rt_t;
            c1.rt_u = c2.rt_u;
            c1.rt_ms = c2.rt_ms;
            c1.rt_re = c2.rt_re;
            c1.m = c2.m;
            c1.m_u = c2.m_u;
            c1.m_ms = c2.m_ms;
        }
        let c1 = &self.c1;
        let c2 = &self.c2;
        let hka = 0.5 * (c1.hk + c2.hk);
        let rta = 0.5 * (c1.rt + c2.rt);
        let ma = 0.5 * (c1.m + c2.m);
        let (cfm, cfm_hka, cfm_rta, cfm_ma);
        if ityp == 3 {
            cfm = 0.0;
            cfm_hka = 0.0;
            cfm_rta = 0.0;
            cfm_ma = 0.0;
        } else if ityp == 1 {
            (cfm, cfm_hka, cfm_rta, cfm_ma) = cfl(hka, rta, ma);
        } else {
            let t = cft(hka, rta, ma, self.par.cffac);
            let l = cfl(hka, rta, ma);
            if l.0 > t.0 {
                (cfm, cfm_hka, cfm_rta, cfm_ma) = l;
            } else {
                (cfm, cfm_hka, cfm_rta, cfm_ma) = t;
            }
        }
        self.cfm = cfm;
        self.cfm_u1 = 0.5 * (cfm_hka * c1.hk_u + cfm_ma * c1.m_u + cfm_rta * c1.rt_u);
        self.cfm_t1 = 0.5 * (cfm_hka * c1.hk_t + cfm_rta * c1.rt_t);
        self.cfm_d1 = 0.5 * (cfm_hka * c1.hk_d);
        self.cfm_u2 = 0.5 * (cfm_hka * c2.hk_u + cfm_ma * c2.m_u + cfm_rta * c2.rt_u);
        self.cfm_t2 = 0.5 * (cfm_hka * c2.hk_t + cfm_rta * c2.rt_t);
        self.cfm_d2 = 0.5 * (cfm_hka * c2.hk_d);
        self.cfm_ms = 0.5
            * (cfm_hka * c1.hk_ms + cfm_ma * c1.m_ms + cfm_rta * c1.rt_ms + cfm_hka * c2.hk_ms + cfm_ma * c2.m_ms + cfm_rta * c2.rt_ms);
        self.cfm_re = 0.5 * (cfm_rta * c1.rt_re + cfm_rta * c2.rt_re);
    }
}
