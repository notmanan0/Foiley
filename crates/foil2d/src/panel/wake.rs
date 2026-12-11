//! Wake geometry (XYWAKE), wake-panel velocities (QWCALC) and the source
//! influence matrix DIJ (QDCALC).

use super::*;

impl XFoil {

    pub(crate) fn ensure_bij(&mut self) {
        let ldb = self.n + 2;
        let nc = self.n + self.nw.max(crate::xfoil::IWX) + 1;
        if self.ldb != ldb || self.bijc.len() < ldb * (nc + 1) {
            self.ldb = ldb;
            self.bijc = vec![0.0; ldb * (nc + 1)];
        }
    }

    /// Inviscid wake tangential velocities for alpha = 0, 90 (QWCALC).
    pub fn qwcalc(&mut self) {
        #[cfg(feature = "phase-timing")]
        let _timer = crate::phase_timing::enter(crate::phase_timing::Phase::WakeVelocity);
        let n = self.n;
        self.qinvu[1][n + 1] = self.qinvu[1][n];
        self.qinvu[2][n + 1] = self.qinvu[2][n];
        if self.qw_valid {
            return; // already computed by XYWAKE's fused pass
        }
        let mut o = std::mem::take(&mut self.pso);
        for i in n + 2..=n + self.nw {
            self.psilin(i, self.x[i], self.y[i], self.nx[i], self.ny[i], false, false, &mut o);
            self.qinvu[1][i] = o.qtan1;
            self.qinvu[2][i] = o.qtan2;
        }
        self.pso = o;
        self.qw_valid = true;
    }

    pub fn qdcalc(&mut self) {
        #[cfg(feature = "phase-timing")]
        let _timer = crate::phase_timing::enter(crate::phase_timing::Phase::Influence);
        let n = self.n;
        let nw = self.nw;
        let nt = n + nw;
        if self.verbose {
            crate::outln!(" Calculating source influence matrix ...");
        }
        self.ensure_bij();
        let ldb = self.ldb;
        if self.dij.nr != nt {
            self.dij = Mat::new(nt, nt);
            self.ladij = false;
        }
        self.cij.ensure(nw, n);

        if !self.ladij {
            // dGam/dSig for airfoil sources: back-substitute 4 columns at a time
            let aij = &self.aij;
            let piv = &self.aijpiv;
            if self.par_inner {
                self.bijc[ldb..(n + 1) * ldb].par_chunks_mut(4 * ldb).for_each(|grp| {
                    baksub_cols(n + 1, aij, piv, grp, ldb);
                });
            } else {
                baksub_cols(n + 1, aij, piv, &mut self.bijc[ldb..(n + 1) * ldb], ldb);
            }
            for j in 1..=n {
                for i in 1..=n {
                    let v = self.bijc[j * ldb + i];
                    self.dij.set(i, j, v);
                }
            }
            self.ladij = true;
        }

        // dPsi/dm for wake sources on airfoil surface
        {
            let me = &*self;
            let f = |o: &mut PsiOut, i: usize| {
                me.pswlin(i, me.x[i], me.y[i], me.nx[i], me.ny[i], o);
                o.dzdm[n + 1..=n + nw].to_vec()
            };
            let rows: Vec<Vec<f64>> = if me.par_inner {
                (1..=n).into_par_iter().map_init(PsiOut::new, f).collect()
            } else {
                let mut o = PsiOut::new();
                (1..=n).map(|i| f(&mut o, i)).collect()
            };
            for (k, r) in rows.into_iter().enumerate() {
                let i = k + 1;
                for (jj, val) in r.into_iter().enumerate() {
                    let j = n + 1 + jj;
                    self.bijc[j * ldb + i] = -val;
                }
            }
        }
        for j in n + 1..=nt {
            self.bijc[j * ldb + n + 1] = 0.0;
        }
        if self.sharp {
            for j in n + 1..=nt {
                self.bijc[j * ldb + n] = 0.0;
            }
        }
        {
            let aij = &self.aij;
            let piv = &self.aijpiv;
            if self.par_inner {
                self.bijc[(n + 1) * ldb..(nt + 1) * ldb].par_chunks_mut(4 * ldb).for_each(|grp| {
                    baksub_cols(n + 1, aij, piv, grp, ldb);
                });
            } else {
                baksub_cols(n + 1, aij, piv, &mut self.bijc[(n + 1) * ldb..(nt + 1) * ldb], ldb);
            }
        }
        for i in 1..=n {
            for j in n + 1..=nt {
                let v = self.bijc[j * ldb + i];
                self.dij.set(i, j, v);
            }
        }

        // influence of sources on wake velocities
        {
            let me = &*self;
            let f = |o: &mut PsiOut, i: usize| {
                    me.psilin(i, me.x[i], me.y[i], me.nx[i], me.ny[i], false, true, o);
                    let cij = o.dqdg[1..=n].to_vec();
                    let dm1 = o.dqdm[1..=n].to_vec();
                    me.pswlin(i, me.x[i], me.y[i], me.nx[i], me.ny[i], o);
                    let dm2 = o.dqdm[n + 1..=nt].to_vec();
                    (cij, dm1, dm2)
            };
            let rows: Vec<(Vec<f64>, Vec<f64>, Vec<f64>)> = if me.par_inner {
                (n + 1..=nt).into_par_iter().map_init(PsiOut::new, f).collect()
            } else {
                let mut o = PsiOut::new();
                (n + 1..=nt).map(|i| f(&mut o, i)).collect()
            };
            for (k, (cij, dm1, dm2)) in rows.into_iter().enumerate() {
                let i = n + 1 + k;
                let iw = i - n;
                self.cij.row_mut(iw)[1..=n].copy_from_slice(&cij);
                let r = self.dij.row_mut(i);
                r[1..=n].copy_from_slice(&dm1);
                r[n + 1..=nt].copy_from_slice(&dm2);
            }
        }

        // add effect of all sources on airfoil vorticity which affects wake Qtan
        {
            let cij = &self.cij;
            let bijc = &self.bijc;
            let (top, bot) = self.dij.d.split_at_mut((n + 1) * self.dij.ld);
            let ld = self.dij.ld;
            let work = |(k, row): (usize, &mut [f64])| {
                let iw = k + 1;
                let c = &cij.row(iw)[1..=n];
                // airfoil surface sources: sum_k CIJ(iw,k) * DIJ(k,j)
                let mut acc = vec![0.0; n + 1];
                for (kk, &ck) in c.iter().enumerate() {
                    let drow = &top[(kk + 1) * ld + 1..(kk + 1) * ld + n + 1];
                    for (a, &d) in acc[1..].iter_mut().zip(drow.iter()) {
                        *a += ck * d;
                    }
                }
                for j in 1..=n {
                    row[j] += acc[j];
                }
                // wake sources: sum_k CIJ(iw,k) * BIJ(k,j)
                for j in n + 1..=nt {
                    let col = &bijc[j * ldb + 1..j * ldb + n + 1];
                    let mut sum = 0.0;
                    for (&ck, &b) in c.iter().zip(col.iter()) {
                        sum += ck * b;
                    }
                    row[j] += sum;
                }
            };
            if self.par_inner {
                bot[..nw * ld].par_chunks_mut(ld).enumerate().for_each(work);
            } else {
                bot[..nw * ld].chunks_mut(ld).enumerate().for_each(work);
            }
        }
        // first wake point has same velocity as TE
        for j in 1..=nt {
            let v = self.dij.at(n, j);
            self.dij.set(n + 1, j, v);
        }
        self.lwdij = true;
    }

    /// Wake trajectory (XYWAKE).  Also fills the wake QINVU values (what
    /// QWCALC would compute) in the same influence pass.
    pub fn xywake(&mut self) {
        #[cfg(feature = "phase-timing")]
        let _timer = crate::phase_timing::enter(crate::phase_timing::Phase::Wake);
        let n = self.n;
        if self.verbose {
            crate::outln!(" Calculating wake trajectory ...");
        }
        self.nw = match self.solver_version {
            crate::xfoil::SolverVersion::Xfoil697 => n / 8 + 2,
            crate::xfoil::SolverVersion::Xfoil699 => n / 12 + 10 * self.waklen.trunc() as usize,
        };
        if self.nw > crate::xfoil::IWX {
            self.nw = crate::xfoil::IWX;
        }
        let nw = self.nw;
        let ds1 = 0.5 * (self.s[2] - self.s[1] + self.s[n] - self.s[n - 1]);
        let mut snew = vec![0.0; nw + 1];
        setexp(&mut snew, ds1, self.waklen * self.chord, nw);
        self.xte = 0.5 * (self.x[1] + self.x[n]);
        self.yte = 0.5 * (self.y[1] + self.y[n]);

        let i = n + 1;
        let sx = 0.5 * (self.yp[n] - self.yp[1]);
        let sy = 0.5 * (self.xp[1] - self.xp[n]);
        let smod = (sx * sx + sy * sy).sqrt();
        self.nx[i] = sx / smod;
        self.ny[i] = sy / smod;
        self.x[i] = self.xte - 0.0001 * self.ny[i];
        self.y[i] = self.yte + 0.0001 * self.nx[i];
        self.s[i] = self.s[n];

        let set_normal = |me: &mut XFoil, i: usize, psi_x: f64, psi_y: f64| {
            let m = (psi_x * psi_x + psi_y * psi_y).sqrt();
            me.nx[i + 1] = -psi_x / m;
            me.ny[i + 1] = -psi_y / m;
            me.apanel[i] = psi_y.atan2(psi_x);
        };
        let (p, _, _) = self.psilin_vel(i, self.x[i], self.y[i], [(1.0, 0.0), (0.0, 1.0)]);
        set_normal(self, i, p[0], p[1]);
        for i in n + 2..=n + nw {
            let ds = snew[i - n] - snew[i - n - 1];
            self.x[i] = self.x[i - 1] - ds * self.ny[i];
            self.y[i] = self.y[i - 1] + ds * self.nx[i];
            self.s[i] = self.s[i - 1] + ds;
            if i == n + nw {
                let (_, q1, q2) = self.psilin_vel(i, self.x[i], self.y[i], [(self.nx[i], self.ny[i])]);
                self.qinvu[1][i] = q1[0];
                self.qinvu[2][i] = q2[0];
                continue;
            }
            let (p, q1, q2) = self.psilin_vel(i, self.x[i], self.y[i], [(1.0, 0.0), (0.0, 1.0), (self.nx[i], self.ny[i])]);
            self.qinvu[1][i] = q1[2];
            self.qinvu[2][i] = q2[2];
            set_normal(self, i, p[0], p[1]);
        }
        self.qw_valid = true;
        self.lwake = true;
        self.awake = self.alfa;
        self.lwdij = false;
    }
}
