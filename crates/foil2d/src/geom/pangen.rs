//! Curvature-based paneling of the buffer airfoil (PANGEN).

use super::*;

impl XFoil {

    /// Curvature-based paneling from buffer airfoil (PANGEN).
    // the corner loop grows N and then exits; the range bound is fixed at
    // entry exactly like a Fortran DO bound
    #[allow(clippy::mut_range_bound)]
    pub fn pangen(&mut self, shopar: bool) {
        let nb = self.nb;
        if nb < 2 {
            crate::outln!(" PANGEN: Buffer airfoil not available.");
            self.n = 0;
            return;
        }
        let ipfac = 5;
        self.n = self.npan;
        let n0 = self.npan;
        scalc(&self.xb, &self.yb, &mut self.sb, nb);
        segspl(&self.xb, &mut self.xbp, &self.sb, nb);
        segspl(&self.yb, &mut self.ybp, &self.sb, nb);
        let (xb, yb, xbp, ybp, sb) = (&self.xb, &self.yb, &self.xbp, &self.ybp, &self.sb);
        let sbref = 0.5 * (sb[nb] - sb[1]);
        let mut w1 = vec![0.0; 5 * IBX + 2];
        let mut w2 = vec![0.0; 5 * IBX + 2];
        let mut w3 = vec![0.0; 5 * IBX + 2];
        let mut w4 = vec![0.0; 5 * IBX + 2];
        let mut w5 = vec![0.0; nb + 2];
        let mut w6 = vec![0.0; nb + 2];
        for i in 1..=nb {
            w5[i] = curv(sb[i], xb, xbp, yb, ybp, sb, nb).abs() * sbref;
        }
        let sble = lefind(xb, xbp, yb, ybp, sb, nb);
        let cvle = curv(sble, xb, xbp, yb, ybp, sb, nb).abs() * sbref;
        let mut ible = 0;
        for i in 1..nb {
            if sble == sb[i] && sble == sb[i + 1] {
                ible = i;
                crate::outln!("\n Sharp leading edge");
                break;
            }
        }
        let xble = seval(sble, xb, xbp, sb, nb);
        let yble = seval(sble, yb, ybp, sb, nb);
        let xbte = 0.5 * (xb[1] + xb[nb]);
        let ybte = 0.5 * (yb[1] + yb[nb]);
        let chbsq = (xbte - xble).powi(2) + (ybte - yble).powi(2);
        let nk = 3;
        let mut cvsum = 0.0;
        for k in -nk..=nk {
            let frac = k as f64 / nk as f64;
            let sbk = sble + frac * sbref / cvle.max(20.0);
            let cvk = curv(sbk, xb, xbp, yb, ybp, sb, nb).abs() * sbref;
            cvsum += cvk;
        }
        let mut cvavg = cvsum / (2 * nk + 1) as f64;
        if ible != 0 {
            cvavg = 10.0;
        }
        let cc = 6.0 * self.cvpar;
        let cvte = cvavg * self.cterat;
        w5[1] = cvte;
        w5[nb] = cvte;
        let smool = (1.0 / cvavg.max(20.0)).max(0.25 / (self.npan / 2) as f64);
        let smoosq = (smool * sbref).powi(2);
        w2[1] = 1.0;
        w3[1] = 0.0;
        for i in 2..nb {
            let dsm = sb[i] - sb[i - 1];
            let dsp = sb[i + 1] - sb[i];
            let dso = 0.5 * (sb[i + 1] - sb[i - 1]);
            if dsm == 0.0 || dsp == 0.0 {
                w1[i] = 0.0;
                w2[i] = 1.0;
                w3[i] = 0.0;
            } else {
                w1[i] = smoosq * (-1.0 / dsm) / dso;
                w2[i] = smoosq * (1.0 / dsp + 1.0 / dsm) / dso + 1.0;
                w3[i] = smoosq * (-1.0 / dsp) / dso;
            }
        }
        w1[nb] = 0.0;
        w2[nb] = 1.0;
        for i in 2..nb {
            if sb[i] == sble || i == ible || i == ible + 1 {
                w1[i] = 0.0;
                w2[i] = 1.0;
                w3[i] = 0.0;
                w5[i] = cvle;
            } else if sb[i - 1] < sble && sb[i] > sble {
                let dsm = sb[i - 1] - sb[i - 2];
                let dsp = sble - sb[i - 1];
                let dso = 0.5 * (sble - sb[i - 2]);
                w1[i - 1] = smoosq * (-1.0 / dsm) / dso;
                w2[i - 1] = smoosq * (1.0 / dsp + 1.0 / dsm) / dso + 1.0;
                w3[i - 1] = 0.0;
                w5[i - 1] += smoosq * cvle / (dsp * dso);
                let dsm = sb[i] - sble;
                let dsp = sb[i + 1] - sb[i];
                let dso = 0.5 * (sb[i + 1] - sble);
                w1[i] = 0.0;
                w2[i] = smoosq * (1.0 / dsp + 1.0 / dsm) / dso + 1.0;
                w3[i] = smoosq * (-1.0 / dsp) / dso;
                w5[i] += smoosq * cvle / (dsm * dso);
                break;
            }
        }
        for i in 2..nb {
            let xoc = ((xb[i] - xble) * (xbte - xble) + (yb[i] - yble) * (ybte - yble)) / chbsq;
            if sb[i] < sble {
                if xoc > self.xsref1 && xoc < self.xsref2 {
                    w1[i] = 0.0;
                    w2[i] = 1.0;
                    w3[i] = 0.0;
                    w5[i] = cvle * self.ctrrat;
                }
            } else if xoc > self.xpref1 && xoc < self.xpref2 {
                w1[i] = 0.0;
                w2[i] = 1.0;
                w3[i] = 0.0;
                w5[i] = cvle * self.ctrrat;
            }
        }
        if ible == 0 {
            trisol(&mut w2, &w1, &mut w3, &mut w5, nb);
        } else {
            trisol(&mut w2, &w1, &mut w3, &mut w5, ible);
            let o = ible;
            trisol(&mut w2[o..], &w1[o..], &mut w3[o..], &mut w5[o..], nb - ible);
        }
        let mut cvmax: f64 = 0.0;
        for i in 1..=nb {
            cvmax = cvmax.max(w5[i].abs());
        }
        for i in 1..=nb {
            w5[i] /= cvmax;
        }
        segspl(&w5, &mut w6, sb, nb);

        let nn = ipfac * (n0 - 1) + 1;
        let rdste = 0.667;
        let rtf = (rdste - 1.0) * 2.0 + 1.0;
        let mut snew = vec![0.0; nn + 2];
        let mut nn1 = 0;
        if ible == 0 {
            let dsavg = (sb[nb] - sb[1]) / ((nn - 3) as f64 + 2.0 * rtf);
            snew[1] = sb[1];
            for i in 2..nn {
                snew[i] = sb[1] + dsavg * ((i - 2) as f64 + rtf);
            }
            snew[nn] = sb[nb];
        } else {
            let nfrac1 = (n0 * ible) / nb;
            nn1 = ipfac * (nfrac1 - 1) + 1;
            let dsavg1 = (sble - sb[1]) / ((nn1 - 2) as f64 + rtf);
            snew[1] = sb[1];
            for i in 2..=nn1 {
                snew[i] = sb[1] + dsavg1 * ((i - 2) as f64 + rtf);
            }
            let nn2 = nn - nn1 + 1;
            let dsavg2 = (sb[nb] - sble) / ((nn2 - 2) as f64 + rtf);
            for i in 2..nn2 {
                snew[i - 1 + nn1] = sble + dsavg2 * ((i - 2) as f64 + rtf);
            }
            snew[nn] = sb[nb];
        }

        let mut ok = false;
        for _iter in 0..20 {
            let mut cv1 = seval(snew[1], &w5, &w6, sb, nb);
            let mut cv2 = seval(snew[2], &w5, &w6, sb, nb);
            let mut cvs1 = deval(snew[1], &w5, &w6, sb, nb);
            let mut cvs2 = deval(snew[2], &w5, &w6, sb, nb);
            let _ = (cv1, cvs1);
            let mut cavm = (cv1 * cv1 + cv2 * cv2).sqrt();
            let (mut cavm_s1, mut cavm_s2) = if cavm == 0.0 { (0.0, 0.0) } else { (cvs1 * cv1 / cavm, cvs2 * cv2 / cavm) };
            for i in 2..nn {
                let dsm = snew[i] - snew[i - 1];
                let dsp = snew[i] - snew[i + 1];
                let cv3 = seval(snew[i + 1], &w5, &w6, sb, nb);
                let cvs3 = deval(snew[i + 1], &w5, &w6, sb, nb);
                let cavp = (cv3 * cv3 + cv2 * cv2).sqrt();
                let (cavp_s2, cavp_s3) = if cavp == 0.0 { (0.0, 0.0) } else { (cvs2 * cv2 / cavp, cvs3 * cv3 / cavp) };
                let fm = cc * cavm + 1.0;
                let fp = cc * cavp + 1.0;
                let rez = dsp * fp + dsm * fm;
                w1[i] = -fm + cc * dsm * cavm_s1;
                w2[i] = fp + fm + cc * (dsp * cavp_s2 + dsm * cavm_s2);
                w3[i] = -fp + cc * dsp * cavp_s3;
                w4[i] = -rez;
                cv1 = cv2;
                cv2 = cv3;
                cvs1 = cvs2;
                cvs2 = cvs3;
                cavm = cavp;
                cavm_s1 = cavp_s2;
                cavm_s2 = cavp_s3;
            }
            w2[1] = 1.0;
            w3[1] = 0.0;
            w4[1] = 0.0;
            w1[nn] = 0.0;
            w2[nn] = 1.0;
            w4[nn] = 0.0;
            if rtf != 1.0 {
                let i = 2;
                w4[i] = -((snew[i] - snew[i - 1]) + rtf * (snew[i] - snew[i + 1]));
                w1[i] = -1.0;
                w2[i] = 1.0 + rtf;
                w3[i] = -rtf;
                let i = nn - 1;
                w4[i] = -((snew[i] - snew[i + 1]) + rtf * (snew[i] - snew[i - 1]));
                w3[i] = -1.0;
                w2[i] = 1.0 + rtf;
                w1[i] = -rtf;
            }
            if ible != 0 {
                let i = nn1;
                w1[i] = 0.0;
                w2[i] = 1.0;
                w3[i] = 0.0;
                w4[i] = sble - snew[i];
            }
            trisol(&mut w2, &w1, &mut w3, &mut w4, nn);
            let mut rlx = 1.0;
            let mut dmax: f64 = 0.0;
            for i in 1..nn {
                let ds = snew[i + 1] - snew[i];
                let dds = w4[i + 1] - w4[i];
                let dsrat = 1.0 + rlx * dds / ds;
                if dsrat > 4.0 {
                    rlx = (4.0 - 1.0) * ds / dds;
                }
                if dsrat < 0.2 {
                    rlx = (0.2 - 1.0) * ds / dds;
                }
                dmax = dmax.max(w4[i].abs());
            }
            for i in 2..nn {
                snew[i] += rlx * w4[i];
            }
            if dmax.abs() < 1.0e-3 {
                ok = true;
                break;
            }
        }
        if !ok {
            crate::outln!(" Paneling convergence failed.  Continuing anyway...");
        }
        let mut n = n0;
        for i in 1..=n {
            let ind = ipfac * (i - 1) + 1;
            self.s[i] = snew[ind];
            self.x[i] = seval(snew[ind], xb, xbp, sb, nb);
            self.y[i] = seval(snew[ind], yb, ybp, sb, nb);
        }
        // corners (double points) in buffer airfoil
        for ib in 1..nb {
            if sb[ib] == sb[ib + 1] {
                let xbcorn = xb[ib];
                let ybcorn = yb[ib];
                let sbcorn = sb[ib];
                for i in 1..=n {
                    if self.s[i] <= sbcorn {
                        continue;
                    }
                    for j in (i..=n).rev() {
                        self.x[j + 1] = self.x[j];
                        self.y[j + 1] = self.y[j];
                        self.s[j + 1] = self.s[j];
                    }
                    n += 1;
                    if n > IQX - 1 {
                        panic!("PANEL: Too many panels. Increase IQX");
                    }
                    self.x[i] = xbcorn;
                    self.y[i] = ybcorn;
                    self.s[i] = sbcorn;
                    if i >= 3 {
                        self.s[i - 1] = 0.5 * (self.s[i] + self.s[i - 2]);
                        self.x[i - 1] = seval(self.s[i - 1], xb, xbp, sb, nb);
                        self.y[i - 1] = seval(self.s[i - 1], yb, ybp, sb, nb);
                    }
                    if i + 2 <= n {
                        self.s[i + 1] = 0.5 * (self.s[i] + self.s[i + 2]);
                        self.x[i + 1] = seval(self.s[i + 1], xb, xbp, sb, nb);
                        self.y[i + 1] = seval(self.s[i + 1], yb, ybp, sb, nb);
                    }
                    break;
                }
            }
        }
        self.n = n;
        self.finish_current_airfoil();
        self.invalidate_geometry();
        self.lblini = false;
        self.lgsame = false;
        self.lqspec = false;
        if self.lbflap {
            self.xof = self.xbf;
            self.yof = self.ybf;
            self.lflap = true;
        }
        if self.sharp {
            crate::outln!("\n Sharp trailing edge");
        } else {
            let gap = ((self.x[1] - self.x[n]).powi(2) + (self.y[1] - self.y[n]).powi(2)).sqrt();
            crate::outln!("\n Blunt trailing edge.  Gap ={:9.5}", gap);
        }
        if shopar {
            crate::outln!(
                "\n Paneling parameters used...\n   Number of panel nodes      {:4}\n   Panel bunching parameter   {:6.3}\n   TE/LE panel density ratio  {:6.3}\n   Refined-area/LE panel density ratio   {:6.3}\n   Top    side refined area x/c limits {:6.3}{:6.3}\n   Bottom side refined area x/c limits {:6.3}{:6.3}",
                self.npan, self.cvpar, self.cterat, self.ctrrat, self.xsref1, self.xsref2, self.xpref1, self.xpref2
            );
        }
    }
}
