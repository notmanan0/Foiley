//! Panel influence coefficients: airfoil vortex/source panels (PSILIN),
//! wake source panels (PSWLIN) and velocities (PSILIN with gradients).

use super::*;

impl XFoil {

    /// Streamfunction & sensitivities at point (xi,yi) due to airfoil
    /// vorticity/sources and freestream (PSILIN).
    #[allow(clippy::too_many_arguments)]
    pub fn psilin(&self, io: usize, xi: f64, yi: f64, nxi: f64, nyi: f64, geolin: bool, siglin: bool, o: &mut PsiOut) {
        let n = self.n;
        let x = &self.x;
        let y = &self.y;
        let seps = (self.s[n] - self.s[1]) * 1.0e-5;
        let cosa = self.alfa.cos();
        let sina = self.alfa.sin();

        for jo in 1..=n {
            o.dzdg[jo] = 0.0;
            o.dzdn[jo] = 0.0;
            o.dqdg[jo] = 0.0;
            o.dzdm[jo] = 0.0;
            o.dqdm[jo] = 0.0;
        }
        o.z_qinf = 0.0;
        o.z_alfa = 0.0;
        o.z_qdof0 = 0.0;
        o.z_qdof1 = 0.0;
        o.z_qdof2 = 0.0;
        o.z_qdof3 = 0.0;
        let mut psi = 0.0;
        let mut psi_ni = 0.0;
        let mut qtan1 = 0.0;
        let mut qtan2 = 0.0;

        let (scs, sds) = if self.sharp { (1.0, 0.0) } else { (self.ante / self.dste, self.aste / self.dste) };
        let gamu1 = &self.gamu[1];
        let gamu2 = &self.gamu[2];
        let gam = &self.gam;
        let sig = &self.sig;
        let on_surface = io >= 1 && io <= n;

        for jo in 1..=n {
            let mut jp = jo + 1;
            let mut jm = jo.wrapping_sub(1);
            let mut jq = jp + 1;
            if jo == 1 {
                jm = jo;
            } else if jo == n - 1 {
                jq = jp;
            } else if jo == n {
                jp = 1;
                if (x[jo] - x[jp]).powi(2) + (y[jo] - y[jp]).powi(2) < seps * seps {
                    break; // GO TO 12: no TE panel
                }
            }
            let dso = ((x[jo] - x[jp]).powi(2) + (y[jo] - y[jp]).powi(2)).sqrt();
            if dso == 0.0 {
                continue;
            }
            let dsio = 1.0 / dso;
            let apan = self.apanel[jo];
            let rx1 = xi - x[jo];
            let ry1 = yi - y[jo];
            let rx2 = xi - x[jp];
            let ry2 = yi - y[jp];
            let sx = (x[jp] - x[jo]) * dsio;
            let sy = (y[jp] - y[jo]) * dsio;
            let x1 = sx * rx1 + sy * ry1;
            let x2 = sx * rx2 + sy * ry2;
            let yy = sx * ry1 - sy * rx1;
            let rs1 = rx1 * rx1 + ry1 * ry1;
            let rs2 = rx2 * rx2 + ry2 * ry2;
            let sgn = if on_surface { 1.0 } else { sign1(yy) };
            let (g1, t1) = if io != jo && rs1 > 0.0 {
                (rs1.ln(), (sgn * x1).atan2(sgn * yy) + (0.5 - 0.5 * sgn) * PI)
            } else {
                (0.0, 0.0)
            };
            let (g2, t2) = if io != jp && rs2 > 0.0 {
                (rs2.ln(), (sgn * x2).atan2(sgn * yy) + (0.5 - 0.5 * sgn) * PI)
            } else {
                (0.0, 0.0)
            };
            let x1i = sx * nxi + sy * nyi;
            let x2i = sx * nxi + sy * nyi;
            let yyi = sx * nyi - sy * nxi;

            let (mut x1o, mut x1p, mut x2o, mut x2p, mut yyo, mut yyp) = (0.0, 0.0, 0.0, 0.0, 0.0, 0.0);
            if geolin {
                let nxo = self.nx[jo];
                let nyo = self.ny[jo];
                let nxp = self.nx[jp];
                let nyp = self.ny[jp];
                x1o = -((rx1 - x1 * sx) * nxo + (ry1 - x1 * sy) * nyo) * dsio - (sx * nxo + sy * nyo);
                x1p = ((rx1 - x1 * sx) * nxp + (ry1 - x1 * sy) * nyp) * dsio;
                x2o = -((rx2 - x2 * sx) * nxo + (ry2 - x2 * sy) * nyo) * dsio;
                x2p = ((rx2 - x2 * sx) * nxp + (ry2 - x2 * sy) * nyp) * dsio - (sx * nxp + sy * nyp);
                yyo = ((rx1 + x1 * sy) * nyo - (ry1 - x1 * sx) * nxo) * dsio - (sx * nyo - sy * nxo);
                yyp = -((rx1 - x1 * sy) * nyp - (ry1 + x1 * sx) * nxp) * dsio;
            }

            if jo == n {
                // TE panel (label 11)
                let psig = 0.5 * yy * (g1 - g2) + x2 * (t2 - apan) - x1 * (t1 - apan);
                let pgam = 0.5 * x1 * g1 - 0.5 * x2 * g2 + x2 - x1 + yy * (t1 - t2);
                let psigx1 = -(t1 - apan);
                let psigx2 = t2 - apan;
                let psigyy = 0.5 * (g1 - g2);
                let pgamx1 = 0.5 * g1;
                let pgamx2 = -0.5 * g2;
                let pgamyy = t1 - t2;
                let psigni = psigx1 * x1i + psigx2 * x2i + psigyy * yyi;
                let pgamni = pgamx1 * x1i + pgamx2 * x2i + pgamyy * yyi;

                let sigte1 = 0.5 * scs * (gamu1[jp] - gamu1[jo]);
                let sigte2 = 0.5 * scs * (gamu2[jp] - gamu2[jo]);
                let gamte1 = -0.5 * sds * (gamu1[jp] - gamu1[jo]);
                let gamte2 = -0.5 * sds * (gamu2[jp] - gamu2[jo]);
                let sigte = 0.5 * scs * (gam[jp] - gam[jo]);
                let gamte = -0.5 * sds * (gam[jp] - gam[jo]);

                psi += HOPI * (psig * sigte + pgam * gamte);
                o.dzdg[jo] += -HOPI * psig * scs * 0.5;
                o.dzdg[jp] += HOPI * psig * scs * 0.5;
                o.dzdg[jo] += HOPI * pgam * sds * 0.5;
                o.dzdg[jp] += -HOPI * pgam * sds * 0.5;
                psi_ni += HOPI * (psigni * sigte + pgamni * gamte);
                qtan1 += HOPI * (psigni * sigte1 + pgamni * gamte1);
                qtan2 += HOPI * (psigni * sigte2 + pgamni * gamte2);
                o.dqdg[jo] -= HOPI * (psigni * 0.5 * scs - pgamni * 0.5 * sds);
                o.dqdg[jp] += HOPI * (psigni * 0.5 * scs - pgamni * 0.5 * sds);
                if geolin {
                    o.dzdn[jo] += HOPI * (psigx1 * x1o + psigx2 * x2o + psigyy * yyo) * sigte
                        + HOPI * (pgamx1 * x1o + pgamx2 * x2o + pgamyy * yyo) * gamte;
                    o.dzdn[jp] += HOPI * (psigx1 * x1p + psigx2 * x2p + psigyy * yyp) * sigte
                        + HOPI * (pgamx1 * x1p + pgamx2 * x2p + pgamyy * yyp) * gamte;
                    o.z_qdof0 += HOPI * psig * 0.5 * (self.qf0[jp] - self.qf0[jo]) * scs
                        - HOPI * pgam * 0.5 * (self.qf0[jp] - self.qf0[jo]) * sds;
                    o.z_qdof1 += HOPI * psig * 0.5 * (self.qf1[jp] - self.qf1[jo]) * scs
                        - HOPI * pgam * 0.5 * (self.qf1[jp] - self.qf1[jo]) * sds;
                    o.z_qdof2 += HOPI * psig * 0.5 * (self.qf2[jp] - self.qf2[jo]) * scs
                        - HOPI * pgam * 0.5 * (self.qf2[jp] - self.qf2[jo]) * sds;
                    o.z_qdof3 += HOPI * psig * 0.5 * (self.qf3[jp] - self.qf3[jo]) * scs
                        - HOPI * pgam * 0.5 * (self.qf3[jp] - self.qf3[jo]) * sds;
                }
                break;
            }

            if siglin {
                let x0 = 0.5 * (x1 + x2);
                let rs0 = x0 * x0 + yy * yy;
                let g0 = rs0.ln();
                let t0 = (sgn * x0).atan2(sgn * yy) + (0.5 - 0.5 * sgn) * PI;

                // 1-0 half panel
                let HalfPanel { psum, pdif, psxa: psx1, psxb: psx0, psyy, pdxa: pdx1, pdxb: pdx0, pdyy } = half_panel_source([x1, t1, g1, rs1], [x0, t0, g0, rs0], yy, apan);
                let dsm = ((x[jp] - x[jm]).powi(2) + (y[jp] - y[jm]).powi(2)).sqrt();
                let dsim = 1.0 / dsm;
                let ssum = (sig[jp] - sig[jo]) * dsio + (sig[jp] - sig[jm]) * dsim;
                let sdif = (sig[jp] - sig[jo]) * dsio - (sig[jp] - sig[jm]) * dsim;
                psi += QOPI * (psum * ssum + pdif * sdif);
                o.dzdm[jm] += QOPI * (-psum * dsim + pdif * dsim);
                o.dzdm[jo] += QOPI * (-psum * dsio - pdif * dsio);
                o.dzdm[jp] += QOPI * (psum * (dsio + dsim) + pdif * (dsio - dsim));
                let psni = psx1 * x1i + psx0 * (x1i + x2i) * 0.5 + psyy * yyi;
                let pdni = pdx1 * x1i + pdx0 * (x1i + x2i) * 0.5 + pdyy * yyi;
                psi_ni += QOPI * (psni * ssum + pdni * sdif);
                o.dqdm[jm] += QOPI * (-psni * dsim + pdni * dsim);
                o.dqdm[jo] += QOPI * (-psni * dsio - pdni * dsio);
                o.dqdm[jp] += QOPI * (psni * (dsio + dsim) + pdni * (dsio - dsim));

                // 0-2 half panel
                let HalfPanel { psum, pdif, psxa: psx0, psxb: psx2, psyy, pdxa: pdx0, pdxb: pdx2, pdyy } = half_panel_source([x0, t0, g0, rs0], [x2, t2, g2, rs2], yy, apan);
                let dsp = ((x[jq] - x[jo]).powi(2) + (y[jq] - y[jo]).powi(2)).sqrt();
                let dsip = 1.0 / dsp;
                let ssum = (sig[jq] - sig[jo]) * dsip + (sig[jp] - sig[jo]) * dsio;
                let sdif = (sig[jq] - sig[jo]) * dsip - (sig[jp] - sig[jo]) * dsio;
                psi += QOPI * (psum * ssum + pdif * sdif);
                o.dzdm[jo] += QOPI * (-psum * (dsip + dsio) - pdif * (dsip - dsio));
                o.dzdm[jp] += QOPI * (psum * dsio - pdif * dsio);
                o.dzdm[jq] += QOPI * (psum * dsip + pdif * dsip);
                let psni = psx0 * (x1i + x2i) * 0.5 + psx2 * x2i + psyy * yyi;
                let pdni = pdx0 * (x1i + x2i) * 0.5 + pdx2 * x2i + pdyy * yyi;
                psi_ni += QOPI * (psni * ssum + pdni * sdif);
                o.dqdm[jo] += QOPI * (-psni * (dsip + dsio) - pdni * (dsip - dsio));
                o.dqdm[jp] += QOPI * (psni * dsio - pdni * dsio);
                o.dqdm[jq] += QOPI * (psni * dsip + pdni * dsip);
            }

            // vortex panel contribution
            let dxinv = 1.0 / (x1 - x2);
            let psis = 0.5 * x1 * g1 - 0.5 * x2 * g2 + x2 - x1 + yy * (t1 - t2);
            let psid = ((x1 + x2) * psis + 0.5 * (rs2 * g2 - rs1 * g1 + x1 * x1 - x2 * x2)) * dxinv;
            let psx1 = 0.5 * g1;
            let psx2 = -0.5 * g2;
            let psyy = t1 - t2;
            let pdx1 = ((x1 + x2) * psx1 + psis - x1 * g1 - psid) * dxinv;
            let pdx2 = ((x1 + x2) * psx2 + psis + x2 * g2 + psid) * dxinv;
            let pdyy = ((x1 + x2) * psyy - yy * (g1 - g2)) * dxinv;

            let gsum1 = gamu1[jp] + gamu1[jo];
            let gsum2 = gamu2[jp] + gamu2[jo];
            let gdif1 = gamu1[jp] - gamu1[jo];
            let gdif2 = gamu2[jp] - gamu2[jo];
            let gsum = gam[jp] + gam[jo];
            let gdif = gam[jp] - gam[jo];

            psi += QOPI * (psis * gsum + psid * gdif);
            o.dzdg[jo] += QOPI * (psis - psid);
            o.dzdg[jp] += QOPI * (psis + psid);
            let psni = psx1 * x1i + psx2 * x2i + psyy * yyi;
            let pdni = pdx1 * x1i + pdx2 * x2i + pdyy * yyi;
            psi_ni += QOPI * (gsum * psni + gdif * pdni);
            qtan1 += QOPI * (gsum1 * psni + gdif1 * pdni);
            qtan2 += QOPI * (gsum2 * psni + gdif2 * pdni);
            o.dqdg[jo] += QOPI * (psni - pdni);
            o.dqdg[jp] += QOPI * (psni + pdni);

            if geolin {
                o.dzdn[jo] += QOPI * gsum * (psx1 * x1o + psx2 * x2o + psyy * yyo) + QOPI * gdif * (pdx1 * x1o + pdx2 * x2o + pdyy * yyo);
                o.dzdn[jp] += QOPI * gsum * (psx1 * x1p + psx2 * x2p + psyy * yyp) + QOPI * gdif * (pdx1 * x1p + pdx2 * x2p + pdyy * yyp);
                o.z_qdof0 += QOPI * ((psis - psid) * self.qf0[jo] + (psis + psid) * self.qf0[jp]);
                o.z_qdof1 += QOPI * ((psis - psid) * self.qf1[jo] + (psis + psid) * self.qf1[jp]);
                o.z_qdof2 += QOPI * ((psis - psid) * self.qf2[jo] + (psis + psid) * self.qf2[jp]);
                o.z_qdof3 += QOPI * ((psis - psid) * self.qf3[jo] + (psis + psid) * self.qf3[jp]);
            }
        }

        // freestream terms
        let qinf = self.qinf;
        psi += qinf * (cosa * yi - sina * xi);
        psi_ni += qinf * (cosa * nyi - sina * nxi);
        qtan1 += qinf * nyi;
        qtan2 -= qinf * nxi;
        o.z_qinf += cosa * yi - sina * xi;
        o.z_alfa -= qinf * (sina * yi + cosa * xi);

        o.psi = psi;
        o.psi_ni = psi_ni;
        o.qtan1 = qtan1;
        o.qtan2 = qtan2;
    }

    /// Streamfunction due to wake sources (PSWLIN).
    pub fn pswlin(&self, io: usize, xi: f64, yi: f64, nxi: f64, nyi: f64, o: &mut PsiOut) {
        let n = self.n;
        let nw = self.nw;
        let x = &self.x;
        let y = &self.y;
        let sig = &self.sig;
        for jo in n + 1..=n + nw {
            o.dzdm[jo] = 0.0;
            o.dqdm[jo] = 0.0;
        }
        let mut psi = 0.0;
        let mut psi_ni = 0.0;
        let in_wake = (n + 1..=n + nw).contains(&io);
        for jo in n + 1..n + nw {
            let jp = jo + 1;
            let mut jm = jo - 1;
            let mut jq = jp + 1;
            if jo == n + 1 {
                jm = jo;
            } else if jo == n + nw - 1 {
                jq = jp;
            }
            let dso = ((x[jo] - x[jp]).powi(2) + (y[jo] - y[jp]).powi(2)).sqrt();
            let dsio = 1.0 / dso;
            let apan = self.apanel[jo];
            let rx1 = xi - x[jo];
            let ry1 = yi - y[jo];
            let rx2 = xi - x[jp];
            let ry2 = yi - y[jp];
            let sx = (x[jp] - x[jo]) * dsio;
            let sy = (y[jp] - y[jo]) * dsio;
            let x1 = sx * rx1 + sy * ry1;
            let x2 = sx * rx2 + sy * ry2;
            let yy = sx * ry1 - sy * rx1;
            let rs1 = rx1 * rx1 + ry1 * ry1;
            let rs2 = rx2 * rx2 + ry2 * ry2;
            let sgn = if in_wake { 1.0 } else { sign1(yy) };
            let (g1, t1) = if io != jo && rs1 > 0.0 {
                (rs1.ln(), (sgn * x1).atan2(sgn * yy) - (0.5 - 0.5 * sgn) * PI)
            } else {
                (0.0, 0.0)
            };
            let (g2, t2) = if io != jp && rs2 > 0.0 {
                (rs2.ln(), (sgn * x2).atan2(sgn * yy) - (0.5 - 0.5 * sgn) * PI)
            } else {
                (0.0, 0.0)
            };
            let x1i = sx * nxi + sy * nyi;
            let x2i = sx * nxi + sy * nyi;
            let yyi = sx * nyi - sy * nxi;

            let x0 = 0.5 * (x1 + x2);
            let rs0 = x0 * x0 + yy * yy;
            let g0 = rs0.ln();
            let t0 = (sgn * x0).atan2(sgn * yy) - (0.5 - 0.5 * sgn) * PI;

            let HalfPanel { psum, pdif, psxa: psx1, psxb: psx0, psyy, pdxa: pdx1, pdxb: pdx0, pdyy } = half_panel_source([x1, t1, g1, rs1], [x0, t0, g0, rs0], yy, apan);
            let dsm = ((x[jp] - x[jm]).powi(2) + (y[jp] - y[jm]).powi(2)).sqrt();
            let dsim = 1.0 / dsm;
            let ssum = (sig[jp] - sig[jo]) * dsio + (sig[jp] - sig[jm]) * dsim;
            let sdif = (sig[jp] - sig[jo]) * dsio - (sig[jp] - sig[jm]) * dsim;
            psi += QOPI * (psum * ssum + pdif * sdif);
            o.dzdm[jm] += QOPI * (-psum * dsim + pdif * dsim);
            o.dzdm[jo] += QOPI * (-psum * dsio - pdif * dsio);
            o.dzdm[jp] += QOPI * (psum * (dsio + dsim) + pdif * (dsio - dsim));
            let psni = psx1 * x1i + psx0 * (x1i + x2i) * 0.5 + psyy * yyi;
            let pdni = pdx1 * x1i + pdx0 * (x1i + x2i) * 0.5 + pdyy * yyi;
            psi_ni += QOPI * (psni * ssum + pdni * sdif);
            o.dqdm[jm] += QOPI * (-psni * dsim + pdni * dsim);
            o.dqdm[jo] += QOPI * (-psni * dsio - pdni * dsio);
            o.dqdm[jp] += QOPI * (psni * (dsio + dsim) + pdni * (dsio - dsim));

            let HalfPanel { psum, pdif, psxa: psx0, psxb: psx2, psyy, pdxa: pdx0, pdxb: pdx2, pdyy } = half_panel_source([x0, t0, g0, rs0], [x2, t2, g2, rs2], yy, apan);
            let dsp = ((x[jq] - x[jo]).powi(2) + (y[jq] - y[jo]).powi(2)).sqrt();
            let dsip = 1.0 / dsp;
            let ssum = (sig[jq] - sig[jo]) * dsip + (sig[jp] - sig[jo]) * dsio;
            let sdif = (sig[jq] - sig[jo]) * dsip - (sig[jp] - sig[jo]) * dsio;
            psi += QOPI * (psum * ssum + pdif * sdif);
            o.dzdm[jo] += QOPI * (-psum * (dsip + dsio) - pdif * (dsip - dsio));
            o.dzdm[jp] += QOPI * (psum * dsio - pdif * dsio);
            o.dzdm[jq] += QOPI * (psum * dsip + pdif * dsip);
            let psni = psx0 * (x1i + x2i) * 0.5 + psx2 * x2i + psyy * yyi;
            let pdni = pdx0 * (x1i + x2i) * 0.5 + pdx2 * x2i + pdyy * yyi;
            psi_ni += QOPI * (psni * ssum + pdni * sdif);
            o.dqdm[jo] += QOPI * (-psni * (dsip + dsio) - pdni * (dsip - dsio));
            o.dqdm[jp] += QOPI * (psni * dsio - pdni * dsio);
            o.dqdm[jq] += QOPI * (psni * dsip + pdni * dsip);
        }
        o.psi = psi;
        o.psi_ni = psi_ni;
    }

    /// Fused PSILIN (GEOLIN=SIGLIN=false) for several normals at one point:
    /// returns dPsi/dn (with current GAM) and the alpha=0,90 tangential
    /// velocities QTAN1/QTAN2 for each normal.  Per-output operation order is
    /// identical to `psilin`, so results are bit-identical.
    pub fn psilin_vel<const K: usize>(&self, io: usize, xi: f64, yi: f64, nrm: [(f64, f64); K]) -> ([f64; K], [f64; K], [f64; K]) {
        let n = self.n;
        let x = &self.x;
        let y = &self.y;
        let seps = (self.s[n] - self.s[1]) * 1.0e-5;
        let cosa = self.alfa.cos();
        let sina = self.alfa.sin();
        let mut psi_ni = [0.0f64; K];
        let mut qtan1 = [0.0f64; K];
        let mut qtan2 = [0.0f64; K];
        let (scs, sds) = if self.sharp { (1.0, 0.0) } else { (self.ante / self.dste, self.aste / self.dste) };
        let gamu1 = &self.gamu[1];
        let gamu2 = &self.gamu[2];
        let gam = &self.gam;
        let on_surface = io >= 1 && io <= n;
        for jo in 1..=n {
            let mut jp = jo + 1;
            if jo == n {
                jp = 1;
                if (x[jo] - x[jp]).powi(2) + (y[jo] - y[jp]).powi(2) < seps * seps {
                    break;
                }
            }
            let dso = ((x[jo] - x[jp]).powi(2) + (y[jo] - y[jp]).powi(2)).sqrt();
            if dso == 0.0 {
                continue;
            }
            let dsio = 1.0 / dso;
            let apan = self.apanel[jo];
            let rx1 = xi - x[jo];
            let ry1 = yi - y[jo];
            let rx2 = xi - x[jp];
            let ry2 = yi - y[jp];
            let sx = (x[jp] - x[jo]) * dsio;
            let sy = (y[jp] - y[jo]) * dsio;
            let x1 = sx * rx1 + sy * ry1;
            let x2 = sx * rx2 + sy * ry2;
            let yy = sx * ry1 - sy * rx1;
            let rs1 = rx1 * rx1 + ry1 * ry1;
            let rs2 = rx2 * rx2 + ry2 * ry2;
            let sgn = if on_surface { 1.0 } else { sign1(yy) };
            let (g1, t1) = if io != jo && rs1 > 0.0 {
                (rs1.ln(), (sgn * x1).atan2(sgn * yy) + (0.5 - 0.5 * sgn) * PI)
            } else {
                (0.0, 0.0)
            };
            let (g2, t2) = if io != jp && rs2 > 0.0 {
                (rs2.ln(), (sgn * x2).atan2(sgn * yy) + (0.5 - 0.5 * sgn) * PI)
            } else {
                (0.0, 0.0)
            };
            if jo == n {
                let psigx1 = -(t1 - apan);
                let psigx2 = t2 - apan;
                let psigyy = 0.5 * (g1 - g2);
                let pgamx1 = 0.5 * g1;
                let pgamx2 = -0.5 * g2;
                let pgamyy = t1 - t2;
                let sigte1 = 0.5 * scs * (gamu1[jp] - gamu1[jo]);
                let sigte2 = 0.5 * scs * (gamu2[jp] - gamu2[jo]);
                let gamte1 = -0.5 * sds * (gamu1[jp] - gamu1[jo]);
                let gamte2 = -0.5 * sds * (gamu2[jp] - gamu2[jo]);
                let sigte = 0.5 * scs * (gam[jp] - gam[jo]);
                let gamte = -0.5 * sds * (gam[jp] - gam[jo]);
                for k in 0..K {
                    let (nxi, nyi) = nrm[k];
                    let x1i = sx * nxi + sy * nyi;
                    let x2i = sx * nxi + sy * nyi;
                    let yyi = sx * nyi - sy * nxi;
                    let psigni = psigx1 * x1i + psigx2 * x2i + psigyy * yyi;
                    let pgamni = pgamx1 * x1i + pgamx2 * x2i + pgamyy * yyi;
                    psi_ni[k] += HOPI * (psigni * sigte + pgamni * gamte);
                    qtan1[k] += HOPI * (psigni * sigte1 + pgamni * gamte1);
                    qtan2[k] += HOPI * (psigni * sigte2 + pgamni * gamte2);
                }
                break;
            }
            let dxinv = 1.0 / (x1 - x2);
            let psis = 0.5 * x1 * g1 - 0.5 * x2 * g2 + x2 - x1 + yy * (t1 - t2);
            let psid = ((x1 + x2) * psis + 0.5 * (rs2 * g2 - rs1 * g1 + x1 * x1 - x2 * x2)) * dxinv;
            let psx1 = 0.5 * g1;
            let psx2 = -0.5 * g2;
            let psyy = t1 - t2;
            let pdx1 = ((x1 + x2) * psx1 + psis - x1 * g1 - psid) * dxinv;
            let pdx2 = ((x1 + x2) * psx2 + psis + x2 * g2 + psid) * dxinv;
            let pdyy = ((x1 + x2) * psyy - yy * (g1 - g2)) * dxinv;
            let gsum1 = gamu1[jp] + gamu1[jo];
            let gsum2 = gamu2[jp] + gamu2[jo];
            let gdif1 = gamu1[jp] - gamu1[jo];
            let gdif2 = gamu2[jp] - gamu2[jo];
            let gsum = gam[jp] + gam[jo];
            let gdif = gam[jp] - gam[jo];
            for k in 0..K {
                let (nxi, nyi) = nrm[k];
                let x1i = sx * nxi + sy * nyi;
                let x2i = sx * nxi + sy * nyi;
                let yyi = sx * nyi - sy * nxi;
                let psni = psx1 * x1i + psx2 * x2i + psyy * yyi;
                let pdni = pdx1 * x1i + pdx2 * x2i + pdyy * yyi;
                psi_ni[k] += QOPI * (gsum * psni + gdif * pdni);
                qtan1[k] += QOPI * (gsum1 * psni + gdif1 * pdni);
                qtan2[k] += QOPI * (gsum2 * psni + gdif2 * pdni);
            }
        }
        let qinf = self.qinf;
        for k in 0..K {
            let (nxi, nyi) = nrm[k];
            psi_ni[k] += qinf * (cosa * nyi - sina * nxi);
            qtan1[k] += qinf * nyi;
            qtan2[k] -= qinf * nxi;
        }
        (psi_ni, qtan1, qtan2)
    }
}
