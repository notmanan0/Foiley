//! Transition check (TRCHEK2) and the interval residuals and Jacobians
//! (TRDIF, BLDIF).

use super::*;

impl BlSys {

    /// Transition check, 2nd-order implicit amplification (TRCHEK2).
    #[allow(unused_assignments)]
    pub fn trchek(&mut self) {
        const DAEPS: f64 = 5.0e-5;
        self.c2sav = self.c2;
        let amcrit = self.amcrit;
        let idampv = self.idampv;
        let xiforc = self.xiforc;

        let (x1, t1, d1, u1, ampl1, hk1, rt1) = (self.c1.x, self.c1.t, self.c1.d, self.c1.u, self.c1.ampl, self.c1.hk, self.c1.rt);
        let (x2, t2, d2, u2) = (self.c2.x, self.c2.t, self.c2.d, self.c2.u);

        let a = axset(hk1, t1, rt1, ampl1, self.c2.hk, t2, self.c2.rt, self.c2.ampl, amcrit, idampv);
        let mut ampl2 = ampl1 + a.ax * (x2 - x1);

        let mut ax = 0.0;
        let mut axr = Ax::default();
        let (mut wf1, mut wf2) = (0.0, 0.0);
        let (mut wf1_a1, mut wf2_a1) = (0.0, 0.0);
        let (mut wf1_x1, mut wf2_x1, mut wf1_x2, mut wf2_x2, mut wf1_xf, mut wf2_xf) = (0.0, 0.0, 0.0, 0.0, 0.0, 0.0);
        let (mut xt, mut tt, mut dt, mut ut) = (0.0, 0.0, 0.0, 0.0);
        let (mut xt_a2, mut tt_a2, mut dt_a2, mut ut_a2) = (0.0, 0.0, 0.0, 0.0);
        let (mut hkt_tt, mut hkt_dt, mut hkt_ut, mut hkt_ms) = (0.0, 0.0, 0.0, 0.0);
        let (mut rtt_tt, mut rtt_ut, mut rtt_ms, mut rtt_re) = (0.0, 0.0, 0.0, 0.0);
        let mut amplt_a2 = 0.0;

        let mut converged = false;
        for _itam in 0..30 {
            let (amplt, sfa, sfa_a1, sfa_a2);
            if ampl2 <= amcrit {
                amplt = ampl2;
                amplt_a2 = 1.0;
                sfa = 1.0;
                sfa_a1 = 0.0;
                sfa_a2 = 0.0;
            } else {
                amplt = amcrit;
                amplt_a2 = 0.0;
                sfa = (amplt - ampl1) / (ampl2 - ampl1);
                sfa_a1 = (sfa - 1.0) / (ampl2 - ampl1);
                sfa_a2 = (-sfa) / (ampl2 - ampl1);
            }
            let (sfx, sfx_x1, sfx_x2, sfx_xf) = if xiforc < x2 {
                let sfx = (xiforc - x1) / (x2 - x1);
                (sfx, (sfx - 1.0) / (x2 - x1), (-sfx) / (x2 - x1), 1.0 / (x2 - x1))
            } else {
                (1.0, 0.0, 0.0, 0.0)
            };
            let wf2_a2;
            if sfa < sfx {
                wf2 = sfa;
                wf2_a1 = sfa_a1;
                wf2_a2 = sfa_a2;
                wf2_x1 = 0.0;
                wf2_x2 = 0.0;
                wf2_xf = 0.0;
            } else {
                wf2 = sfx;
                wf2_a1 = 0.0;
                wf2_a2 = 0.0;
                wf2_x1 = sfx_x1;
                wf2_x2 = sfx_x2;
                wf2_xf = sfx_xf;
            }
            wf1 = 1.0 - wf2;
            wf1_a1 = -wf2_a1;
            let wf1_a2 = -wf2_a2;
            wf1_x1 = -wf2_x1;
            wf1_x2 = -wf2_x2;
            wf1_xf = -wf2_xf;

            xt = x1 * wf1 + x2 * wf2;
            tt = t1 * wf1 + t2 * wf2;
            dt = d1 * wf1 + d2 * wf2;
            ut = u1 * wf1 + u2 * wf2;
            xt_a2 = x1 * wf1_a2 + x2 * wf2_a2;
            tt_a2 = t1 * wf1_a2 + t2 * wf2_a2;
            dt_a2 = d1 * wf1_a2 + d2 * wf2_a2;
            ut_a2 = u1 * wf1_a2 + u2 * wf2_a2;

            // temporarily set "2" variables from "T" for BLKIN
            self.c2.x = xt;
            self.c2.t = tt;
            self.c2.d = dt;
            self.c2.u = ut;
            self.blkin();
            let hkt = self.c2.hk;
            hkt_tt = self.c2.hk_t;
            hkt_dt = self.c2.hk_d;
            hkt_ut = self.c2.hk_u;
            hkt_ms = self.c2.hk_ms;
            let rtt = self.c2.rt;
            rtt_tt = self.c2.rt_t;
            rtt_ut = self.c2.rt_u;
            rtt_ms = self.c2.rt_ms;
            rtt_re = self.c2.rt_re;

            // restore clobbered "2" variables, except for AMPL2
            self.c2 = self.c2sav;
            self.c2.ampl = ampl2;

            axr = axset(hk1, t1, rt1, ampl1, hkt, tt, rtt, amplt, amcrit, idampv);
            ax = axr.ax;
            if ax <= 0.0 {
                converged = true;
                break;
            }
            let ax_a2 = (axr.ax_hk2 * hkt_tt + axr.ax_t2 + axr.ax_rt2 * rtt_tt) * tt_a2
                + (axr.ax_hk2 * hkt_dt) * dt_a2
                + (axr.ax_hk2 * hkt_ut + axr.ax_rt2 * rtt_ut) * ut_a2
                + axr.ax_a2 * amplt_a2;
            let res = ampl2 - ampl1 - ax * (x2 - x1);
            let res_a2 = 1.0 - ax_a2 * (x2 - x1);
            let da2 = -res / res_a2;
            let mut rlx = 1.0;
            let dxt = xt_a2 * da2;
            if rlx * (dxt / (x2 - x1)).abs() > 0.05 {
                rlx = 0.05 * ((x2 - x1) / dxt).abs();
            }
            if rlx * da2.abs() > 1.0 {
                rlx = 1.0 * (1.0 / da2).abs();
            }
            if da2.abs() < DAEPS {
                converged = true;
                break;
            }
            if (ampl2 > amcrit && ampl2 + rlx * da2 < amcrit) || (ampl2 < amcrit && ampl2 + rlx * da2 > amcrit) {
                ampl2 = amcrit;
            } else {
                ampl2 += rlx * da2;
            }
            self.c2.ampl = ampl2;
        }
        if !converged && crate::verbose() {
            crate::outln!(" TRCHEK2: N2 convergence failed.");
        }
        self.c2.ampl = ampl2;
        self.xt = xt;

        self.trfree = ampl2 >= amcrit;
        self.trforc = xiforc > x1 && xiforc <= x2;
        self.tran = self.trforc || self.trfree;
        if !self.tran {
            return;
        }
        if self.trfree && self.trforc {
            self.trforc = xiforc < xt;
            self.trfree = xiforc >= xt;
        }
        if self.trforc {
            self.xt = xiforc;
            self.xt_a1 = 0.0;
            self.xt_x1 = 0.0;
            self.xt_t1 = 0.0;
            self.xt_d1 = 0.0;
            self.xt_u1 = 0.0;
            self.xt_x2 = 0.0;
            self.xt_t2 = 0.0;
            self.xt_d2 = 0.0;
            self.xt_u2 = 0.0;
            self.xt_ms = 0.0;
            self.xt_re = 0.0;
            self.xt_xf = 1.0;
            return;
        }

        // free transition: set sensitivities of XT
        let mut xt_x1 = wf1;
        let tt_t1 = wf1;
        let dt_d1 = wf1;
        let ut_u1 = wf1;
        let mut xt_x2 = wf2;
        let tt_t2 = wf2;
        let dt_d2 = wf2;
        let ut_u2 = wf2;

        let mut xt_a1 = x1 * wf1_a1 + x2 * wf2_a1;
        let tt_a1 = t1 * wf1_a1 + t2 * wf2_a1;
        let dt_a1 = d1 * wf1_a1 + d2 * wf2_a1;
        let ut_a1 = u1 * wf1_a1 + u2 * wf2_a1;

        xt_x1 += x1 * wf1_x1 + x2 * wf2_x1;
        let tt_x1 = t1 * wf1_x1 + t2 * wf2_x1;
        let dt_x1 = d1 * wf1_x1 + d2 * wf2_x1;
        let ut_x1 = u1 * wf1_x1 + u2 * wf2_x1;

        xt_x2 += x1 * wf1_x2 + x2 * wf2_x2;
        let tt_x2 = t1 * wf1_x2 + t2 * wf2_x2;
        let dt_x2 = d1 * wf1_x2 + d2 * wf2_x2;
        let ut_x2 = u1 * wf1_x2 + u2 * wf2_x2;

        let _xt_xf = x1 * wf1_xf + x2 * wf2_xf;
        let tt_xf = t1 * wf1_xf + t2 * wf2_xf;
        let dt_xf = d1 * wf1_xf + d2 * wf2_xf;
        let ut_xf = u1 * wf1_xf + u2 * wf2_xf;

        let c1 = &self.c1;
        let gt = axr.ax_hk2 * hkt_tt + axr.ax_t2 + axr.ax_rt2 * rtt_tt;
        let gd = axr.ax_hk2 * hkt_dt;
        let gu = axr.ax_hk2 * hkt_ut + axr.ax_rt2 * rtt_ut;

        let ax_t1 = axr.ax_hk1 * c1.hk_t + axr.ax_t1 + axr.ax_rt1 * c1.rt_t + gt * tt_t1;
        let ax_d1 = axr.ax_hk1 * c1.hk_d + gd * dt_d1;
        let ax_u1 = axr.ax_hk1 * c1.hk_u + axr.ax_rt1 * c1.rt_u + gu * ut_u1;
        let ax_a1 = axr.ax_a1 + gt * tt_a1 + gd * dt_a1 + gu * ut_a1;
        let ax_x1 = gt * tt_x1 + gd * dt_x1 + gu * ut_x1;

        let ax_t2 = gt * tt_t2;
        let ax_d2 = gd * dt_d2;
        let ax_u2 = gu * ut_u2;
        let ax_a2 = axr.ax_a2 * amplt_a2 + gt * tt_a2 + gd * dt_a2 + gu * ut_a2;
        let ax_x2 = gt * tt_x2 + gd * dt_x2 + gu * ut_x2;
        let _ax_xf = gt * tt_xf + gd * dt_xf + gu * ut_xf;

        let ax_ms = axr.ax_hk2 * hkt_ms + axr.ax_rt2 * rtt_ms + axr.ax_hk1 * c1.hk_ms + axr.ax_rt1 * c1.rt_ms;
        let ax_re = axr.ax_rt2 * rtt_re + axr.ax_rt1 * c1.rt_re;

        let z_ax = -(x2 - x1);
        let z_a1 = z_ax * ax_a1 - 1.0;
        let z_t1 = z_ax * ax_t1;
        let z_d1 = z_ax * ax_d1;
        let z_u1 = z_ax * ax_u1;
        let z_x1 = z_ax * ax_x1 + ax;
        let z_a2 = z_ax * ax_a2 + 1.0;
        let z_t2 = z_ax * ax_t2;
        let z_d2 = z_ax * ax_d2;
        let z_u2 = z_ax * ax_u2;
        let z_x2 = z_ax * ax_x2 - ax;
        let z_ms = z_ax * ax_ms;
        let z_re = z_ax * ax_re;

        let f = xt_a2 / z_a2;
        xt_a1 -= f * z_a1;
        self.xt_a1 = xt_a1;
        self.xt_t1 = -f * z_t1;
        self.xt_d1 = -f * z_d1;
        self.xt_u1 = -f * z_u1;
        self.xt_x1 = xt_x1 - f * z_x1;
        self.xt_t2 = -f * z_t2;
        self.xt_d2 = -f * z_d2;
        self.xt_u2 = -f * z_u2;
        self.xt_x2 = xt_x2 - f * z_x2;
        self.xt_ms = -f * z_ms;
        self.xt_re = -f * z_re;
        self.xt_xf = 0.0;
    }

    /// Transition interval system (TRDIF).
    pub(crate) fn trdif(&mut self) {
        self.c1sav = self.c1;
        self.c2sav = self.c2;
        let (x1, t1, d1, u1) = (self.c1.x, self.c1.t, self.c1.d, self.c1.u);
        let (x2, t2, d2, u2) = (self.c2.x, self.c2.t, self.c2.d, self.c2.u);
        let xt = self.xt;

        let wf2 = (xt - x1) / (x2 - x1);
        let wf2_xt = 1.0 / (x2 - x1);
        let wf2_a1 = wf2_xt * self.xt_a1;
        let wf2_x1 = wf2_xt * self.xt_x1 + (wf2 - 1.0) / (x2 - x1);
        let wf2_x2 = wf2_xt * self.xt_x2 - wf2 / (x2 - x1);
        let wf2_t1 = wf2_xt * self.xt_t1;
        let wf2_t2 = wf2_xt * self.xt_t2;
        let wf2_d1 = wf2_xt * self.xt_d1;
        let wf2_d2 = wf2_xt * self.xt_d2;
        let wf2_u1 = wf2_xt * self.xt_u1;
        let wf2_u2 = wf2_xt * self.xt_u2;
        let wf2_ms = wf2_xt * self.xt_ms;
        let wf2_re = wf2_xt * self.xt_re;
        let wf2_xf = wf2_xt * self.xt_xf;

        let wf1 = 1.0 - wf2;
        let (wf1_a1, wf1_x1, wf1_x2, wf1_t1, wf1_t2, wf1_d1, wf1_d2, wf1_u1, wf1_u2, wf1_ms, wf1_re, wf1_xf) =
            (-wf2_a1, -wf2_x1, -wf2_x2, -wf2_t1, -wf2_t2, -wf2_d1, -wf2_d2, -wf2_u1, -wf2_u2, -wf2_ms, -wf2_re, -wf2_xf);

        // interpolated "T" quantities and their sensitivities
        macro_rules! interp {
            ($v1:expr, $v2:expr) => {
                [
                    $v1 * wf1_a1 + $v2 * wf2_a1, // a1
                    $v1 * wf1_x1 + $v2 * wf2_x1, // x1
                    $v1 * wf1_x2 + $v2 * wf2_x2, // x2
                    $v1 * wf1_t1 + $v2 * wf2_t1, // t1
                    $v1 * wf1_t2 + $v2 * wf2_t2, // t2
                    $v1 * wf1_d1 + $v2 * wf2_d1, // d1
                    $v1 * wf1_d2 + $v2 * wf2_d2, // d2
                    $v1 * wf1_u1 + $v2 * wf2_u1, // u1
                    $v1 * wf1_u2 + $v2 * wf2_u2, // u2
                    $v1 * wf1_ms + $v2 * wf2_ms, // ms
                    $v1 * wf1_re + $v2 * wf2_re, // re
                    $v1 * wf1_xf + $v2 * wf2_xf, // xf
                ]
            };
        }
        const A1: usize = 0;
        const X1: usize = 1;
        const X2: usize = 2;
        const T1: usize = 3;
        const T2: usize = 4;
        const D1: usize = 5;
        const D2: usize = 6;
        const U1: usize = 7;
        const U2: usize = 8;
        const MS: usize = 9;
        const RE: usize = 10;
        const XF: usize = 11;

        let tt = t1 * wf1 + t2 * wf2;
        let mut tt_ = interp!(t1, t2);
        tt_[T1] += wf1;
        tt_[T2] += wf2;
        let dt = d1 * wf1 + d2 * wf2;
        let mut dt_ = interp!(d1, d2);
        dt_[D1] += wf1;
        dt_[D2] += wf2;
        let ut = u1 * wf1 + u2 * wf2;
        let mut ut_ = interp!(u1, u2);
        ut_[U1] += wf1;
        ut_[U2] += wf2;
        // XT sensitivities in same ordering
        let xt_ = [
            self.xt_a1, self.xt_x1, self.xt_x2, self.xt_t1, self.xt_t2, self.xt_d1, self.xt_d2, self.xt_u1, self.xt_u2, self.xt_ms,
            self.xt_re, self.xt_xf,
        ];

        // **** FIRST, laminar part between X1 and XT
        self.c2.x = xt;
        self.c2.t = tt;
        self.c2.d = dt;
        self.c2.u = ut;
        self.c2.ampl = self.amcrit;
        self.c2.s = 0.0;
        self.blkin();
        self.blvar(1);
        self.blmid(1);
        self.bldif(1);

        let mut bl1 = [[0.0; 5]; 4];
        let mut bl2 = [[0.0; 5]; 4];
        let mut blrez = [0.0; 4];
        let mut blm = [0.0; 4];
        let mut blr = [0.0; 4];
        let mut blx = [0.0; 4];
        for k in 1..3 {
            let v2 = self.vs2[k];
            let comb = |i: usize| v2[1] * tt_[i] + v2[2] * dt_[i] + v2[3] * ut_[i] + v2[4] * xt_[i];
            blrez[k] = self.vsrez[k];
            blm[k] = self.vsm[k] + comb(MS);
            blr[k] = self.vsr[k] + comb(RE);
            blx[k] = self.vsx[k] + comb(XF);
            bl1[k][0] = self.vs1[k][0] + comb(A1);
            bl1[k][1] = self.vs1[k][1] + comb(T1);
            bl1[k][2] = self.vs1[k][2] + comb(D1);
            bl1[k][3] = self.vs1[k][3] + comb(U1);
            bl1[k][4] = self.vs1[k][4] + comb(X1);
            bl2[k][0] = 0.0;
            bl2[k][1] = comb(T2);
            bl2[k][2] = comb(D2);
            bl2[k][3] = comb(U2);
            bl2[k][4] = comb(X2);
        }

        // **** SECOND, turbulent part between XT and X2
        self.blvar(2);
        let p = self.par;
        let hk2 = self.c2.hk;
        let ctr = p.ctrcon * (-p.ctrcex / (hk2 - 1.0)).exp();
        let ctr_hk2 = ctr * p.ctrcex / ((hk2 - 1.0) * (hk2 - 1.0));
        let c = &self.c2;
        let st = ctr * c.cq;
        let st_tt = ctr * c.cq_t + c.cq * ctr_hk2 * c.hk_t;
        let st_dt = ctr * c.cq_d + c.cq * ctr_hk2 * c.hk_d;
        let st_ut = ctr * c.cq_u + c.cq * ctr_hk2 * c.hk_u;
        let st_ms0 = ctr * c.cq_ms + c.cq * ctr_hk2 * c.hk_ms;
        let st_re0 = ctr * c.cq_re;
        let mut st_ = [0.0; 12];
        for i in 0..12 {
            st_[i] = st_tt * tt_[i] + st_dt * dt_[i] + st_ut * ut_[i];
        }
        st_[MS] += st_ms0;
        st_[RE] += st_re0;

        self.c2.ampl = 0.0;
        self.c2.s = st;
        self.blvar(2);

        self.c1 = self.c2;
        self.c2 = self.c2sav;
        self.blmid(2);
        self.bldif(2);

        let mut bt1 = [[0.0; 5]; 4];
        let mut bt2 = [[0.0; 5]; 4];
        let mut btrez = [0.0; 4];
        let mut btm = [0.0; 4];
        let mut btr = [0.0; 4];
        let mut btx = [0.0; 4];
        for k in 0..3 {
            let v1 = self.vs1[k];
            let comb = |i: usize| v1[0] * st_[i] + v1[1] * tt_[i] + v1[2] * dt_[i] + v1[3] * ut_[i] + v1[4] * xt_[i];
            btrez[k] = self.vsrez[k];
            btm[k] = self.vsm[k] + comb(MS);
            btr[k] = self.vsr[k] + comb(RE);
            btx[k] = self.vsx[k] + comb(XF);
            bt1[k][0] = comb(A1);
            bt1[k][1] = comb(T1);
            bt1[k][2] = comb(D1);
            bt1[k][3] = comb(U1);
            bt1[k][4] = comb(X1);
            bt2[k][0] = self.vs2[k][0];
            bt2[k][1] = self.vs2[k][1] + comb(T2);
            bt2[k][2] = self.vs2[k][2] + comb(D2);
            bt2[k][3] = self.vs2[k][3] + comb(U2);
            bt2[k][4] = self.vs2[k][4] + comb(X2);
        }

        self.vsrez[0] = btrez[0];
        self.vsrez[1] = blrez[1] + btrez[1];
        self.vsrez[2] = blrez[2] + btrez[2];
        self.vsm[0] = btm[0];
        self.vsm[1] = blm[1] + btm[1];
        self.vsm[2] = blm[2] + btm[2];
        self.vsr[0] = btr[0];
        self.vsr[1] = blr[1] + btr[1];
        self.vsr[2] = blr[2] + btr[2];
        self.vsx[0] = btx[0];
        self.vsx[1] = blx[1] + btx[1];
        self.vsx[2] = blx[2] + btx[2];
        for l in 0..5 {
            self.vs1[0][l] = bt1[0][l];
            self.vs2[0][l] = bt2[0][l];
            self.vs1[1][l] = bl1[1][l] + bt1[1][l];
            self.vs2[1][l] = bl2[1][l] + bt2[1][l];
            self.vs1[2][l] = bl1[2][l] + bt1[2][l];
            self.vs2[2][l] = bl2[2][l] + bt2[2][l];
        }
        self.c1 = self.c1sav;
    }

    /// Newton system coefficients for an interval (BLDIF).
    /// ityp: 0 similarity, 1 laminar, 2 turbulent, 3 wake.
    pub fn bldif(&mut self, ityp: i32) {
        let p = self.par;
        let c1 = self.c1;
        let c2 = self.c2;
        let (xlog, ulog, tlog, hlog, ddlog);
        if ityp == 0 {
            xlog = 1.0;
            ulog = self.bule;
            tlog = 0.5 * (1.0 - self.bule);
            hlog = 0.0;
            ddlog = 0.0;
        } else {
            xlog = (c2.x / c1.x).ln();
            ulog = (c2.u / c1.u).ln();
            tlog = (c2.t / c1.t).ln();
            hlog = (c2.hs / c1.hs).ln();
            ddlog = 1.0;
        }
        self.zero_sys();

        let hupwt = 1.0;
        let mut hdcon = 5.0 * hupwt / (c2.hk * c2.hk);
        let hd_hk1 = 0.0;
        let mut hd_hk2 = -hdcon * 2.0 / c2.hk;
        if ityp == 3 {
            hdcon = hupwt / (c2.hk * c2.hk);
            hd_hk2 = -hdcon * 2.0 / c2.hk;
        }
        let arg = ((c2.hk - 1.0) / (c1.hk - 1.0)).abs();
        let hl = arg.ln();
        let hl_hk1 = -1.0 / (c1.hk - 1.0);
        let hl_hk2 = 1.0 / (c2.hk - 1.0);
        let hlsq = (hl * hl).min(15.0);
        let ehh = (-hlsq * hdcon).exp();
        let upw = 1.0 - 0.5 * ehh;
        let upw_hl = ehh * hl * hdcon;
        let upw_hd = 0.5 * ehh * hlsq;
        let upw_hk1 = upw_hl * hl_hk1 + upw_hd * hd_hk1;
        let upw_hk2 = upw_hl * hl_hk2 + upw_hd * hd_hk2;
        let upw_u1 = upw_hk1 * c1.hk_u;
        let upw_t1 = upw_hk1 * c1.hk_t;
        let upw_d1 = upw_hk1 * c1.hk_d;
        let upw_u2 = upw_hk2 * c2.hk_u;
        let upw_t2 = upw_hk2 * c2.hk_t;
        let upw_d2 = upw_hk2 * c2.hk_d;
        let upw_ms = upw_hk1 * c1.hk_ms + upw_hk2 * c2.hk_ms;

        if ityp == 0 {
            self.vs2[0][0] = 1.0;
            self.vsr[0] = 0.0;
            self.vsrez[0] = -c2.ampl;
        } else if ityp == 1 {
            let a = axset(c1.hk, c1.t, c1.rt, c1.ampl, c2.hk, c2.t, c2.rt, c2.ampl, self.amcrit, self.idampv);
            let rezc = c2.ampl - c1.ampl - a.ax * (c2.x - c1.x);
            let z_ax = -(c2.x - c1.x);
            self.vs1[0][0] = z_ax * a.ax_a1 - 1.0;
            self.vs1[0][1] = z_ax * (a.ax_hk1 * c1.hk_t + a.ax_t1 + a.ax_rt1 * c1.rt_t);
            self.vs1[0][2] = z_ax * (a.ax_hk1 * c1.hk_d);
            self.vs1[0][3] = z_ax * (a.ax_hk1 * c1.hk_u + a.ax_rt1 * c1.rt_u);
            self.vs1[0][4] = a.ax;
            self.vs2[0][0] = z_ax * a.ax_a2 + 1.0;
            self.vs2[0][1] = z_ax * (a.ax_hk2 * c2.hk_t + a.ax_t2 + a.ax_rt2 * c2.rt_t);
            self.vs2[0][2] = z_ax * (a.ax_hk2 * c2.hk_d);
            self.vs2[0][3] = z_ax * (a.ax_hk2 * c2.hk_u + a.ax_rt2 * c2.rt_u);
            self.vs2[0][4] = -a.ax;
            self.vsm[0] = z_ax * (a.ax_hk1 * c1.hk_ms + a.ax_rt1 * c1.rt_ms + a.ax_hk2 * c2.hk_ms + a.ax_rt2 * c2.rt_ms);
            self.vsr[0] = z_ax * (a.ax_rt1 * c1.rt_re + a.ax_rt2 * c2.rt_re);
            self.vsx[0] = 0.0;
            self.vsrez[0] = -rezc;
        } else {
            // turbulent part --> shear lag equation
            let sa = (1.0 - upw) * c1.s + upw * c2.s;
            let cqa = (1.0 - upw) * c1.cq + upw * c2.cq;
            let cfa = (1.0 - upw) * c1.cf + upw * c2.cf;
            let hka = (1.0 - upw) * c1.hk + upw * c2.hk;
            let usa = 0.5 * (c1.us + c2.us);
            let rta = 0.5 * (c1.rt + c2.rt);
            let dea = 0.5 * (c1.de + c2.de);
            let da = 0.5 * (c1.d + c2.d);
            let ald = if ityp == 3 { p.dlcon } else { 1.0 };

            let (hkc, hkc_hka, hkc_rta);
            if ityp == 2 {
                let gcc = p.gccon;
                let h = hka - 1.0 - gcc / rta;
                if h < 0.01 {
                    hkc = 0.01;
                    hkc_hka = 0.0;
                    hkc_rta = 0.0;
                } else {
                    hkc = h;
                    hkc_hka = 1.0;
                    hkc_rta = gcc / (rta * rta);
                }
            } else {
                hkc = hka - 1.0;
                hkc_hka = 1.0;
                hkc_rta = 0.0;
            }
            let hr = hkc / (p.gacon * ald * hka);
            let hr_hka = hkc_hka / (p.gacon * ald * hka) - hr / hka;
            let _hr_rta = hkc_rta / (p.gacon * ald * hka);

            let uq = (0.5 * cfa - hr * hr) / (p.gbcon * da);
            let uq_hka = -2.0 * hr * hr_hka / (p.gbcon * da);
            let uq_cfa = 0.5 / (p.gbcon * da);
            let uq_da = -uq / da;

            let scc = p.sccon * 1.333 / (1.0 + usa);
            let scc_usa = -scc / (1.0 + usa);

            let slog = (c2.s / c1.s).ln();
            let dxi = c2.x - c1.x;

            let rezc = scc * (cqa - sa * ald) * dxi - dea * 2.0 * slog + dea * 2.0 * (uq * dxi - ulog) * p.duxcon;

            let z_cfa = dea * 2.0 * uq_cfa * dxi * p.duxcon;
            let z_hka = dea * 2.0 * uq_hka * dxi * p.duxcon;
            let z_da = dea * 2.0 * uq_da * dxi * p.duxcon;
            let z_sl = -dea * 2.0;
            let z_ul = -dea * 2.0 * p.duxcon;
            let z_dxi = scc * (cqa - sa * ald) + dea * 2.0 * uq * p.duxcon;
            let z_usa = scc_usa * (cqa - sa * ald) * dxi;
            let z_cqa = scc * dxi;
            let z_sa = -scc * dxi * ald;
            let z_dea = 2.0 * ((uq * dxi - ulog) * p.duxcon - slog);

            let z_upw = z_cqa * (c2.cq - c1.cq) + z_sa * (c2.s - c1.s) + z_cfa * (c2.cf - c1.cf) + z_hka * (c2.hk - c1.hk);
            let z_de1 = 0.5 * z_dea;
            let z_de2 = 0.5 * z_dea;
            let z_us1 = 0.5 * z_usa;
            let z_us2 = 0.5 * z_usa;
            let z_d1 = 0.5 * z_da;
            let z_d2 = 0.5 * z_da;
            let z_u1 = -z_ul / c1.u;
            let z_u2 = z_ul / c2.u;
            let z_x1 = -z_dxi;
            let z_x2 = z_dxi;
            let z_s1 = (1.0 - upw) * z_sa - z_sl / c1.s;
            let z_s2 = upw * z_sa + z_sl / c2.s;
            let z_cq1 = (1.0 - upw) * z_cqa;
            let z_cq2 = upw * z_cqa;
            let z_cf1 = (1.0 - upw) * z_cfa;
            let z_cf2 = upw * z_cfa;
            let z_hk1 = (1.0 - upw) * z_hka;
            let z_hk2 = upw * z_hka;

            self.vs1[0][0] = z_s1;
            self.vs1[0][1] = z_upw * upw_t1 + z_de1 * c1.de_t + z_us1 * c1.us_t;
            self.vs1[0][2] = z_d1 + z_upw * upw_d1 + z_de1 * c1.de_d + z_us1 * c1.us_d;
            self.vs1[0][3] = z_u1 + z_upw * upw_u1 + z_de1 * c1.de_u + z_us1 * c1.us_u;
            self.vs1[0][4] = z_x1;
            self.vs2[0][0] = z_s2;
            self.vs2[0][1] = z_upw * upw_t2 + z_de2 * c2.de_t + z_us2 * c2.us_t;
            self.vs2[0][2] = z_d2 + z_upw * upw_d2 + z_de2 * c2.de_d + z_us2 * c2.us_d;
            self.vs2[0][3] = z_u2 + z_upw * upw_u2 + z_de2 * c2.de_u + z_us2 * c2.us_u;
            self.vs2[0][4] = z_x2;
            self.vsm[0] = z_upw * upw_ms + z_de1 * c1.de_ms + z_us1 * c1.us_ms + z_de2 * c2.de_ms + z_us2 * c2.us_ms;

            self.vs1[0][1] += z_cq1 * c1.cq_t + z_cf1 * c1.cf_t + z_hk1 * c1.hk_t;
            self.vs1[0][2] += z_cq1 * c1.cq_d + z_cf1 * c1.cf_d + z_hk1 * c1.hk_d;
            self.vs1[0][3] += z_cq1 * c1.cq_u + z_cf1 * c1.cf_u + z_hk1 * c1.hk_u;
            self.vs2[0][1] += z_cq2 * c2.cq_t + z_cf2 * c2.cf_t + z_hk2 * c2.hk_t;
            self.vs2[0][2] += z_cq2 * c2.cq_d + z_cf2 * c2.cf_d + z_hk2 * c2.hk_d;
            self.vs2[0][3] += z_cq2 * c2.cq_u + z_cf2 * c2.cf_u + z_hk2 * c2.hk_u;

            self.vsm[0] += z_cq1 * c1.cq_ms + z_cf1 * c1.cf_ms + z_hk1 * c1.hk_ms + z_cq2 * c2.cq_ms + z_cf2 * c2.cf_ms + z_hk2 * c2.hk_ms;
            self.vsr[0] = z_cq1 * c1.cq_re + z_cf1 * c1.cf_re + z_cq2 * c2.cq_re + z_cf2 * c2.cf_re;
            self.vsx[0] = 0.0;
            self.vsrez[0] = -rezc;
        }

        // **** momentum equation
        let ha = 0.5 * (c1.h + c2.h);
        let ma = 0.5 * (c1.m + c2.m);
        let xa = 0.5 * (c1.x + c2.x);
        let ta = 0.5 * (c1.t + c2.t);
        let hwa = 0.5 * (c1.dw / c1.t + c2.dw / c2.t);

        let cfm = self.cfm;
        let cfx = 0.50 * cfm * xa / ta + 0.25 * (c1.cf * c1.x / c1.t + c2.cf * c2.x / c2.t);
        let cfx_xa = 0.50 * cfm / ta;
        let cfx_ta = -0.50 * cfm * xa / (ta * ta);
        let cfx_x1 = 0.25 * c1.cf / c1.t + cfx_xa * 0.5;
        let cfx_x2 = 0.25 * c2.cf / c2.t + cfx_xa * 0.5;
        let cfx_t1 = -0.25 * c1.cf * c1.x / (c1.t * c1.t) + cfx_ta * 0.5;
        let cfx_t2 = -0.25 * c2.cf * c2.x / (c2.t * c2.t) + cfx_ta * 0.5;
        let cfx_cf1 = 0.25 * c1.x / c1.t;
        let cfx_cf2 = 0.25 * c2.x / c2.t;
        let cfx_cfm = 0.50 * xa / ta;

        let btmp = ha + 2.0 - ma + hwa;
        let rezt = tlog + btmp * ulog - xlog * 0.5 * cfx;
        let z_cfx = -xlog * 0.5;
        let z_ha = ulog;
        let z_hwa = ulog;
        let z_ma = -ulog;
        let z_xl = -ddlog * 0.5 * cfx;
        let z_ul = ddlog * btmp;
        let z_tl = ddlog;

        let z_cfm = z_cfx * cfx_cfm;
        let z_cf1 = z_cfx * cfx_cf1;
        let z_cf2 = z_cfx * cfx_cf2;

        let z_t1 = -z_tl / c1.t + z_cfx * cfx_t1 + z_hwa * 0.5 * (-c1.dw / (c1.t * c1.t));
        let z_t2 = z_tl / c2.t + z_cfx * cfx_t2 + z_hwa * 0.5 * (-c2.dw / (c2.t * c2.t));
        let z_x1 = -z_xl / c1.x + z_cfx * cfx_x1;
        let z_x2 = z_xl / c2.x + z_cfx * cfx_x2;
        let z_u1 = -z_ul / c1.u;
        let z_u2 = z_ul / c2.u;

        self.vs1[1][1] = 0.5 * z_ha * c1.h_t + z_cfm * self.cfm_t1 + z_cf1 * c1.cf_t + z_t1;
        self.vs1[1][2] = 0.5 * z_ha * c1.h_d + z_cfm * self.cfm_d1 + z_cf1 * c1.cf_d;
        self.vs1[1][3] = 0.5 * z_ma * c1.m_u + z_cfm * self.cfm_u1 + z_cf1 * c1.cf_u + z_u1;
        self.vs1[1][4] = z_x1;
        self.vs2[1][1] = 0.5 * z_ha * c2.h_t + z_cfm * self.cfm_t2 + z_cf2 * c2.cf_t + z_t2;
        self.vs2[1][2] = 0.5 * z_ha * c2.h_d + z_cfm * self.cfm_d2 + z_cf2 * c2.cf_d;
        self.vs2[1][3] = 0.5 * z_ma * c2.m_u + z_cfm * self.cfm_u2 + z_cf2 * c2.cf_u + z_u2;
        self.vs2[1][4] = z_x2;
        self.vsm[1] = 0.5 * z_ma * c1.m_ms + z_cfm * self.cfm_ms + z_cf1 * c1.cf_ms + 0.5 * z_ma * c2.m_ms + z_cf2 * c2.cf_ms;
        self.vsr[1] = z_cfm * self.cfm_re + z_cf1 * c1.cf_re + z_cf2 * c2.cf_re;
        self.vsx[1] = 0.0;
        self.vsrez[1] = -rezt;

        // **** shape parameter equation
        let xot1 = c1.x / c1.t;
        let xot2 = c2.x / c2.t;
        let ha = 0.5 * (c1.h + c2.h);
        let hsa = 0.5 * (c1.hs + c2.hs);
        let hca = 0.5 * (c1.hc + c2.hc);
        let hwa = 0.5 * (c1.dw / c1.t + c2.dw / c2.t);

        let dix = (1.0 - upw) * c1.di * xot1 + upw * c2.di * xot2;
        let cfx = (1.0 - upw) * c1.cf * xot1 + upw * c2.cf * xot2;
        let dix_upw = c2.di * xot2 - c1.di * xot1;
        let cfx_upw = c2.cf * xot2 - c1.cf * xot1;

        let btmp = 2.0 * hca / hsa + 1.0 - ha - hwa;
        let rezh = hlog + btmp * ulog + xlog * (0.5 * cfx - dix);
        let z_cfx = xlog * 0.5;
        let z_dix = -xlog;
        let z_hca = 2.0 * ulog / hsa;
        let z_ha = -ulog;
        let z_hwa = -ulog;
        let z_xl = ddlog * (0.5 * cfx - dix);
        let z_ul = ddlog * btmp;
        let z_hl = ddlog;

        let z_upw = z_cfx * cfx_upw + z_dix * dix_upw;
        let z_hs1 = -hca * ulog / (hsa * hsa) - z_hl / c1.hs;
        let z_hs2 = -hca * ulog / (hsa * hsa) + z_hl / c2.hs;
        let z_cf1 = (1.0 - upw) * z_cfx * xot1;
        let z_cf2 = upw * z_cfx * xot2;
        let z_di1 = (1.0 - upw) * z_dix * xot1;
        let z_di2 = upw * z_dix * xot2;

        let mut z_t1 = (1.0 - upw) * (z_cfx * c1.cf + z_dix * c1.di) * (-xot1 / c1.t);
        let mut z_t2 = upw * (z_cfx * c2.cf + z_dix * c2.di) * (-xot2 / c2.t);
        let z_x1 = (1.0 - upw) * (z_cfx * c1.cf + z_dix * c1.di) / c1.t - z_xl / c1.x;
        let z_x2 = upw * (z_cfx * c2.cf + z_dix * c2.di) / c2.t + z_xl / c2.x;
        let z_u1 = -z_ul / c1.u;
        let z_u2 = z_ul / c2.u;
        z_t1 += z_hwa * 0.5 * (-c1.dw / (c1.t * c1.t));
        z_t2 += z_hwa * 0.5 * (-c2.dw / (c2.t * c2.t));

        self.vs1[2][0] = z_di1 * c1.di_s;
        self.vs1[2][1] = z_hs1 * c1.hs_t + z_cf1 * c1.cf_t + z_di1 * c1.di_t + z_t1;
        self.vs1[2][2] = z_hs1 * c1.hs_d + z_cf1 * c1.cf_d + z_di1 * c1.di_d;
        self.vs1[2][3] = z_hs1 * c1.hs_u + z_cf1 * c1.cf_u + z_di1 * c1.di_u + z_u1;
        self.vs1[2][4] = z_x1;
        self.vs2[2][0] = z_di2 * c2.di_s;
        self.vs2[2][1] = z_hs2 * c2.hs_t + z_cf2 * c2.cf_t + z_di2 * c2.di_t + z_t2;
        self.vs2[2][2] = z_hs2 * c2.hs_d + z_cf2 * c2.cf_d + z_di2 * c2.di_d;
        self.vs2[2][3] = z_hs2 * c2.hs_u + z_cf2 * c2.cf_u + z_di2 * c2.di_u + z_u2;
        self.vs2[2][4] = z_x2;
        self.vsm[2] = z_hs1 * c1.hs_ms + z_cf1 * c1.cf_ms + z_di1 * c1.di_ms + z_hs2 * c2.hs_ms + z_cf2 * c2.cf_ms + z_di2 * c2.di_ms;
        self.vsr[2] = z_hs1 * c1.hs_re + z_cf1 * c1.cf_re + z_di1 * c1.di_re + z_hs2 * c2.hs_re + z_cf2 * c2.cf_re + z_di2 * c2.di_re;

        self.vs1[2][1] += 0.5 * (z_hca * c1.hc_t + z_ha * c1.h_t) + z_upw * upw_t1;
        self.vs1[2][2] += 0.5 * (z_hca * c1.hc_d + z_ha * c1.h_d) + z_upw * upw_d1;
        self.vs1[2][3] += 0.5 * (z_hca * c1.hc_u) + z_upw * upw_u1;
        self.vs2[2][1] += 0.5 * (z_hca * c2.hc_t + z_ha * c2.h_t) + z_upw * upw_t2;
        self.vs2[2][2] += 0.5 * (z_hca * c2.hc_d + z_ha * c2.h_d) + z_upw * upw_d2;
        self.vs2[2][3] += 0.5 * (z_hca * c2.hc_u) + z_upw * upw_u2;

        self.vsm[2] += 0.5 * (z_hca * c1.hc_ms) + z_upw * upw_ms + 0.5 * (z_hca * c2.hc_ms);
        self.vsx[2] = 0.0;
        self.vsrez[2] = -rezh;
    }
}
