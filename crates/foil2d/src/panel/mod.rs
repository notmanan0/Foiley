//! Linear-vorticity panel method (port of XFoil xpanel.f) plus the dense
//! LU routines from xsolve.f.

mod influence;
mod wake;

use crate::spline::{segspl, setexp};
use crate::xfoil::{Mat, PsiOut, XFoil, HOPI, PI, QOPI};
use rayon::prelude::*;

/// Source strength terms of one half panel (end `a` to end `b`, each given
/// as [x, theta, log r^2, r^2] in panel coordinates) for PSILIN / PSWLIN:
/// the linear-source sum and difference integrals and their derivatives.
pub(crate) struct HalfPanel {
    pub psum: f64,
    pub pdif: f64,
    pub psxa: f64,
    pub psxb: f64,
    pub psyy: f64,
    pub pdxa: f64,
    pub pdxb: f64,
    pub pdyy: f64,
}

#[inline(always)]
pub(crate) fn half_panel_source([xa, ta, ga, rsa]: [f64; 4], [xb, tb, gb, rsb]: [f64; 4], yy: f64, apan: f64) -> HalfPanel {
    let dxinv = 1.0 / (xa - xb);
    let psum = xb * (tb - apan) - xa * (ta - apan) + 0.5 * yy * (ga - gb);
    let pdif = ((xa + xb) * psum + rsa * (ta - apan) - rsb * (tb - apan) + (xb - xa) * yy) * dxinv;
    let psxa = -(ta - apan);
    let psxb = tb - apan;
    let psyy = 0.5 * (ga - gb);
    let pdxa = ((xa + xb) * psxa + psum + 2.0 * xa * (ta - apan) - pdif) * dxinv;
    let pdxb = ((xa + xb) * psxb + psum - 2.0 * xb * (tb - apan) + pdif) * dxinv;
    let pdyy = ((xa + xb) * psyy + 2.0 * (xb - xa + yy * (ta - tb))) * dxinv;
    HalfPanel { psum, pdif, psxa, psxb, psyy, pdxa, pdxb, pdyy }
}

/// Fortran SIGN(1.0, x)
#[inline(always)]
fn sign1(x: f64) -> f64 {
    if x >= 0.0 {
        1.0
    } else {
        -1.0
    }
}

/// LU factorization with implicit (scaled) partial pivoting (LUDCMP).
/// `a` is row-major with leading dimension `a.ld`, 1-based, size n x n.
pub fn ludcmp(n: usize, a: &mut Mat, indx: &mut [usize]) {
    let ld = a.ld;
    let d = &mut a.d;
    let mut vv = vec![0.0; n + 1];
    for i in 1..=n {
        let mut aamax: f64 = 0.0;
        for j in 1..=n {
            aamax = aamax.max(d[i * ld + j].abs());
        }
        vv[i] = 1.0 / aamax;
    }
    // Right-looking (outer-product) elimination: identical pivot choices to the
    // Crout version in exact arithmetic, but contiguous, vectorizable updates.
    for j in 1..=n {
        // pivot search on column j (rows j..n), using already-updated values
        let mut aamax = 0.0;
        let mut imax = j;
        for i in j..=n {
            let dum = vv[i] * d[i * ld + j].abs();
            if dum >= aamax {
                imax = i;
                aamax = dum;
            }
        }
        if j != imax {
            for k in 1..=n {
                d.swap(imax * ld + k, j * ld + k);
            }
            vv[imax] = vv[j];
        }
        indx[j] = imax;
        if j != n {
            let piv = d[j * ld + j];
            let dum = 1.0 / piv;
            let (top, bot) = d.split_at_mut((j + 1) * ld);
            let rowj = &top[j * ld + j + 1..j * ld + n + 1];
            for i in j + 1..=n {
                let r = &mut bot[(i - j - 1) * ld..(i - j) * ld];
                let lij = r[j] * dum;
                r[j] = lij;
                let rr = &mut r[j + 1..n + 1];
                for (x, y) in rr.iter_mut().zip(rowj.iter()) {
                    *x -= lij * *y;
                }
            }
        }
    }
}

/// Back-substitution for LUDCMP factors (BAKSUB). b is 1-based.
pub fn baksub(n: usize, a: &Mat, indx: &[usize], b: &mut [f64]) {
    let ld = a.ld;
    let d = &a.d;
    let mut ii = 0usize;
    for i in 1..=n {
        let ll = indx[i];
        let mut sum = b[ll];
        b[ll] = b[i];
        if ii != 0 {
            let row = &d[i * ld..];
            for j in ii..i {
                sum -= row[j] * b[j];
            }
        } else if sum != 0.0 {
            ii = i;
        }
        b[i] = sum;
    }
    for i in (1..=n).rev() {
        let mut sum = b[i];
        let row = &d[i * ld..];
        for j in i + 1..=n {
            sum -= row[j] * b[j];
        }
        b[i] = sum / row[i];
    }
}

/// Blocked 4-column back-substitution for LUDCMP factors. Streams each row of
/// `a` once for 4 contiguous columns while keeping exact per-column arithmetic
/// order (bit-identical to 4 sequential calls to `baksub`).
pub fn baksub_4(n: usize, a: &Mat, indx: &[usize], b0: &mut [f64], b1: &mut [f64], b2: &mut [f64], b3: &mut [f64]) {
    let ld = a.ld;
    let d = &a.d;
    let (mut ii0, mut ii1, mut ii2, mut ii3) = (0usize, 0usize, 0usize, 0usize);
    for i in 1..=n {
        let ll = indx[i];
        let (mut s0, mut s1, mut s2, mut s3) = (b0[ll], b1[ll], b2[ll], b3[ll]);
        b0[ll] = b0[i];
        b1[ll] = b1[i];
        b2[ll] = b2[i];
        b3[ll] = b3[i];
        let row = &d[i * ld..];
        if ii0 != 0 && ii1 != 0 && ii2 != 0 && ii3 != 0 {
            let start = ii0.min(ii1).min(ii2).min(ii3);
            if ii0 == start && ii1 == start && ii2 == start && ii3 == start {
                for j in start..i {
                    let aij = row[j];
                    s0 -= aij * b0[j];
                    s1 -= aij * b1[j];
                    s2 -= aij * b2[j];
                    s3 -= aij * b3[j];
                }
            } else {
                for j in ii0..i { s0 -= row[j] * b0[j]; }
                for j in ii1..i { s1 -= row[j] * b1[j]; }
                for j in ii2..i { s2 -= row[j] * b2[j]; }
                for j in ii3..i { s3 -= row[j] * b3[j]; }
            }
        } else {
            if ii0 != 0 {
                for j in ii0..i { s0 -= row[j] * b0[j]; }
            } else if s0 != 0.0 {
                ii0 = i;
            }
            if ii1 != 0 {
                for j in ii1..i { s1 -= row[j] * b1[j]; }
            } else if s1 != 0.0 {
                ii1 = i;
            }
            if ii2 != 0 {
                for j in ii2..i { s2 -= row[j] * b2[j]; }
            } else if s2 != 0.0 {
                ii2 = i;
            }
            if ii3 != 0 {
                for j in ii3..i { s3 -= row[j] * b3[j]; }
            } else if s3 != 0.0 {
                ii3 = i;
            }
        }
        b0[i] = s0;
        b1[i] = s1;
        b2[i] = s2;
        b3[i] = s3;
    }
    for i in (1..=n).rev() {
        let (mut s0, mut s1, mut s2, mut s3) = (b0[i], b1[i], b2[i], b3[i]);
        let row = &d[i * ld..];
        for j in i + 1..=n {
            let aij = row[j];
            s0 -= aij * b0[j];
            s1 -= aij * b1[j];
            s2 -= aij * b2[j];
            s3 -= aij * b3[j];
        }
        let diag = row[i];
        b0[i] = s0 / diag;
        b1[i] = s1 / diag;
        b2[i] = s2 / diag;
        b3[i] = s3 / diag;
    }
}

/// Apply `baksub` to a contiguous block of `ldb`-strided columns using 4-column blocking.
fn baksub_cols(n: usize, a: &Mat, indx: &[usize], slice: &mut [f64], ldb: usize) {
    let mut rest = slice;
    while rest.len() >= 4 * ldb {
        let (c0, r) = rest.split_at_mut(ldb);
        let (c1, r) = r.split_at_mut(ldb);
        let (c2, r) = r.split_at_mut(ldb);
        let (c3, r) = r.split_at_mut(ldb);
        baksub_4(n, a, indx, c0, c1, c2, c3);
        rest = r;
    }
    for col in rest.chunks_mut(ldb) {
        baksub(n, a, indx, col);
    }
}

impl XFoil {
    /// Panel angles (APCALC).
    pub fn apcalc(&mut self) {
        let n = self.n;
        for i in 1..n {
            let sx = self.x[i + 1] - self.x[i];
            let sy = self.y[i + 1] - self.y[i];
            if sx == 0.0 && sy == 0.0 {
                self.apanel[i] = (-self.ny[i]).atan2(-self.nx[i]);
            } else {
                self.apanel[i] = sx.atan2(-sy);
            }
        }
        let i = n;
        let ip = 1;
        if self.sharp {
            self.apanel[i] = PI;
        } else {
            let sx = self.x[ip] - self.x[i];
            let sy = self.y[ip] - self.y[i];
            self.apanel[i] = (-sx).atan2(sy) + PI;
        }
    }

    /// Unit vorticity distributions for alpha = 0, 90 (GGCALC).
    pub fn ggcalc(&mut self) {
        #[cfg(feature = "phase-timing")]
        let _timer = crate::phase_timing::enter(crate::phase_timing::Phase::Geometry);
        const BWT: f64 = 0.1;
        let n = self.n;
        if self.verbose {
            crate::outln!(" Calculating unit vorticity distributions ...");
        }
        for i in 1..=n {
            self.gam[i] = 0.0;
            self.gamu[1][i] = 0.0;
            self.gamu[2][i] = 0.0;
        }
        self.psio = 0.0;
        self.qw_valid = false;
        self.aij.ensure(n + 1, n + 1);
        self.ensure_bij();
        let ldb = self.ldb;
        let qinf = self.qinf;

        // rows of AIJ and BIJ in parallel
        let rows: Vec<(Vec<f64>, Vec<f64>)> = {
            let me = &*self;
            let f = |o: &mut PsiOut, i: usize| {
                me.psilin(i, me.x[i], me.y[i], me.nx[i], me.ny[i], false, true, o);
                (o.dzdg[1..=n].to_vec(), o.dzdm[1..=n].to_vec())
            };
            if me.par_inner {
                (1..=n).into_par_iter().map_init(PsiOut::new, f).collect()
            } else {
                let mut o = PsiOut::new();
                (1..=n).map(|i| f(&mut o, i)).collect()
            }
        };
        for (k, (dzdg, dzdm)) in rows.into_iter().enumerate() {
            let i = k + 1;
            let row = self.aij.row_mut(i);
            row[1..=n].copy_from_slice(&dzdg);
            row[n + 1] = -1.0;
            for j in 1..=n {
                self.bijc[j * ldb + i] = -dzdm[j - 1];
            }
            self.gamu[1][i] = -(qinf * self.y[i]);
            self.gamu[2][i] = -(-qinf * self.x[i]);
        }
        // Kutta condition
        let res = 0.0;
        for j in 1..=n + 1 {
            self.aij.set(n + 1, j, 0.0);
        }
        self.aij.set(n + 1, 1, 1.0);
        self.aij.set(n + 1, n, 1.0);
        self.gamu[1][n + 1] = -res;
        self.gamu[2][n + 1] = -res;
        for j in 1..=n {
            self.bijc[j * ldb + n + 1] = 0.0;
        }

        if self.sharp {
            let ag1 = (-self.yp[1]).atan2(-self.xp[1]);
            let ag2 = crate::geom::atanc(self.yp[n], self.xp[n], ag1);
            let abis = 0.5 * (ag1 + ag2);
            let cbis = abis.cos();
            let sbis = abis.sin();
            let ds1 = ((self.x[1] - self.x[2]).powi(2) + (self.y[1] - self.y[2]).powi(2)).sqrt();
            let ds2 = ((self.x[n] - self.x[n - 1]).powi(2) + (self.y[n] - self.y[n - 1]).powi(2)).sqrt();
            let dsmin = ds1.min(ds2);
            let xbis = self.xte - BWT * dsmin * cbis;
            let ybis = self.yte - BWT * dsmin * sbis;
            let mut o = std::mem::take(&mut self.pso);
            self.psilin(0, xbis, ybis, -sbis, cbis, false, true, &mut o);
            for j in 1..=n {
                self.aij.set(n, j, o.dqdg[j]);
                self.bijc[j * ldb + n] = -o.dqdm[j];
            }
            self.pso = o;
            self.aij.set(n, n + 1, 0.0);
            self.gamu[1][n] = -cbis;
            self.gamu[2][n] = -sbis;
        }

        let mut piv = std::mem::take(&mut self.aijpiv);
        ludcmp(n + 1, &mut self.aij, &mut piv);
        self.aijpiv = piv;
        self.lqaij = true;
        let mut g1 = std::mem::take(&mut self.gamu[1]);
        let mut g2 = std::mem::take(&mut self.gamu[2]);
        baksub(n + 1, &self.aij, &self.aijpiv, &mut g1);
        baksub(n + 1, &self.aij, &self.aijpiv, &mut g2);
        self.gamu[1] = g1;
        self.gamu[2] = g2;
        for i in 1..=n {
            self.qinvu[1][i] = self.gamu[1][i];
            self.qinvu[2][i] = self.gamu[2][i];
        }
        self.lgamu = true;
    }

    /// Source influence matrix DIJ (QDCALC).
    /// Precompute the geometry-only inviscid panel factorization (`ggcalc`) AND
    /// the invariant airfoil surface-source influence block (`ladij`) once, so
    /// batches, multi-point solves, and recovery retries can clone a ready
    /// baseline without repeating O(N^3) LU or N surface back-substitutions.
    pub fn prepare_inviscid_surface(&mut self) {
        if !self.lgamu || !self.lqaij {
            self.ggcalc();
        }
        let n = self.n;
        let nw = match self.solver_version {
            crate::xfoil::SolverVersion::Xfoil697 => n / 8 + 2,
            crate::xfoil::SolverVersion::Xfoil699 => n / 12 + 10 * self.waklen.trunc() as usize,
        }
        .min(crate::xfoil::IWX);
        self.nw = nw;
        let nt = n + nw;
        self.ensure_bij();
        let ldb = self.ldb;
        if self.dij.nr != nt {
            self.dij = Mat::new(nt, nt);
            self.ladij = false;
        }
        if !self.ladij {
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
    }

    /// Stagnation point (STFIND).
    pub fn stfind(&mut self) {
        let n = self.n;
        let mut found = None;
        for i in 1..n {
            if self.gam[i] >= 0.0 && self.gam[i + 1] < 0.0 {
                found = Some(i);
                break;
            }
        }
        let i = match found {
            Some(i) => i,
            None => {
                if self.verbose {
                    crate::outln!(" STFIND: Stagnation point not found. Continuing ...");
                }
                n / 2
            }
        };
        self.ist = i;
        let dgam = self.gam[i + 1] - self.gam[i];
        let ds = self.s[i + 1] - self.s[i];
        if self.gam[i] < -self.gam[i + 1] {
            self.sst = self.s[i] - ds * (self.gam[i] / dgam);
        } else {
            self.sst = self.s[i + 1] - ds * (self.gam[i + 1] / dgam);
        }
        if self.sst <= self.s[i] {
            self.sst = self.s[i] + 1.0e-7;
        }
        if self.sst >= self.s[i + 1] {
            self.sst = self.s[i + 1] - 1.0e-7;
        }
        self.sst_go = (self.sst - self.s[i + 1]) / dgam;
        self.sst_gp = (self.s[i] - self.sst) / dgam;
    }

    /// BL station -> panel pointers (IBLPAN).
    pub fn iblpan(&mut self) {
        let n = self.n;
        let nw = self.nw;
        let mut ibl = 1;
        for i in (1..=self.ist).rev() {
            ibl += 1;
            self.ipan[1][ibl] = i;
            self.vti[1][ibl] = 1.0;
        }
        self.iblte[1] = ibl;
        self.nbl[1] = ibl;
        let mut ibl = 1;
        for i in self.ist + 1..=n {
            ibl += 1;
            self.ipan[2][ibl] = i;
            self.vti[2][ibl] = -1.0;
        }
        self.iblte[2] = ibl;
        for iw in 1..=nw {
            let i = n + iw;
            let ibl = self.iblte[2] + iw;
            self.ipan[2][ibl] = i;
            self.vti[2][ibl] = -1.0;
        }
        self.nbl[2] = self.iblte[2] + nw;
        for iw in 1..=nw {
            self.ipan[1][self.iblte[1] + iw] = self.ipan[2][self.iblte[2] + iw];
            self.vti[1][self.iblte[1] + iw] = 1.0;
        }
        let iblmax = self.iblte[1].max(self.iblte[2]) + nw;
        if iblmax > crate::xfoil::IVX {
            panic!("BL array overflow. Increase IVX to at least {}", iblmax);
        }
        self.lipan = true;
    }

    /// BL arc length arrays (XICALC).
    pub fn xicalc(&mut self) {
        const XFEPS: f64 = 1.0e-7;
        let n = self.n;
        let xeps = XFEPS * (self.s[n] - self.s[1]);
        self.xssi[1][1] = 0.0;
        for ibl in 2..=self.iblte[1] {
            let i = self.ipan[1][ibl];
            self.xssi[1][ibl] = (self.sst - self.s[i]).max(xeps);
        }
        self.xssi[2][1] = 0.0;
        for ibl in 2..=self.iblte[2] {
            let i = self.ipan[2][ibl];
            self.xssi[2][ibl] = (self.s[i] - self.sst).max(xeps);
        }
        let ibl1 = self.iblte[1] + 1;
        self.xssi[1][ibl1] = self.xssi[1][ibl1 - 1];
        let ibl2 = self.iblte[2] + 1;
        self.xssi[2][ibl2] = self.xssi[2][ibl2 - 1];
        for ibl in self.iblte[2] + 2..=self.nbl[2] {
            let i = self.ipan[2][ibl];
            let dxssi = ((self.x[i] - self.x[i - 1]).powi(2) + (self.y[i] - self.y[i - 1]).powi(2)).sqrt();
            let ibl1 = self.iblte[1] + ibl - self.iblte[2];
            let ibl2 = self.iblte[2] + ibl - self.iblte[2];
            self.xssi[1][ibl1] = self.xssi[1][ibl1 - 1] + dxssi;
            self.xssi[2][ibl2] = self.xssi[2][ibl2 - 1] + dxssi;
        }
        let telrat = 2.50;
        let crosp = (self.xp[1] * self.yp[n] - self.yp[1] * self.xp[n])
            / ((self.xp[1].powi(2) + self.yp[1].powi(2)) * (self.xp[n].powi(2) + self.yp[n].powi(2))).sqrt();
        let mut dwdxte = crosp / (1.0 - crosp * crosp).sqrt();
        dwdxte = dwdxte.max(-3.0 / telrat).min(3.0 / telrat);
        let aa = 3.0 + telrat * dwdxte;
        let bb = -2.0 - telrat * dwdxte;
        if self.sharp {
            for iw in 1..=self.nw {
                self.wgap[iw] = 0.0;
            }
        } else {
            for iw in 1..=self.nw {
                let ibl = self.iblte[2] + iw;
                let zn = 1.0 - (self.xssi[2][ibl] - self.xssi[2][self.iblte[2]]) / (telrat * self.ante);
                self.wgap[iw] = 0.0;
                if zn >= 0.0 {
                    self.wgap[iw] = self.ante * (aa + bb * zn) * zn * zn;
                }
            }
        }
    }

    /// Inviscid Ue from panel QINV (UICALC).
    pub fn uicalc(&mut self) {
        for is in 1..=2 {
            self.uinv[is][1] = 0.0;
            self.uinv_a[is][1] = 0.0;
            for ibl in 2..=self.nbl[is] {
                let i = self.ipan[is][ibl];
                self.uinv[is][ibl] = self.vti[is][ibl] * self.qinv[i];
                self.uinv_a[is][ibl] = self.vti[is][ibl] * self.qinv_a[i];
            }
        }
    }

    /// QVIS from UEDG (QVFUE).
    pub fn qvfue(&mut self) {
        for is in 1..=2 {
            for ibl in 2..=self.nbl[is] {
                let i = self.ipan[is][ibl];
                self.qvis[i] = self.vti[is][ibl] * self.uedg[is][ibl];
            }
        }
    }

    /// Inviscid panel tangential velocity for current alpha (QISET).
    pub fn qiset(&mut self) {
        let cosa = self.alfa.cos();
        let sina = self.alfa.sin();
        for i in 1..=self.n + self.nw {
            self.qinv[i] = cosa * self.qinvu[1][i] + sina * self.qinvu[2][i];
            self.qinv_a[i] = -sina * self.qinvu[1][i] + cosa * self.qinvu[2][i];
        }
    }

    /// GAM from QVIS (GAMQV).
    pub fn gamqv(&mut self) {
        for i in 1..=self.n {
            self.gam[i] = self.qvis[i];
            self.gam_a[i] = self.qinv_a[i];
        }
    }

    /// Move stagnation point (STMOVE).
    pub fn stmove(&mut self) {
        let istold = self.ist;
        self.stfind();
        if istold == self.ist {
            self.xicalc();
        } else {
            self.iblpan();
            self.uicalc();
            self.xicalc();
            self.iblsys();
            let ist = self.ist;
            if ist > istold {
                let idif = ist - istold;
                self.itran[1] += idif;
                self.itran[2] = self.itran[2].saturating_sub(idif);
                for ibl in (idif + 2..=self.nbl[1]).rev() {
                    self.ctau[1][ibl] = self.ctau[1][ibl - idif];
                    self.thet[1][ibl] = self.thet[1][ibl - idif];
                    self.dstr[1][ibl] = self.dstr[1][ibl - idif];
                    self.uedg[1][ibl] = self.uedg[1][ibl - idif];
                }
                let dudx = self.uedg[1][idif + 2] / self.xssi[1][idif + 2];
                for ibl in (2..=idif + 1).rev() {
                    self.ctau[1][ibl] = self.ctau[1][idif + 2];
                    self.thet[1][ibl] = self.thet[1][idif + 2];
                    self.dstr[1][ibl] = self.dstr[1][idif + 2];
                    self.uedg[1][ibl] = dudx * self.xssi[1][ibl];
                }
                for ibl in 2..=self.nbl[2] {
                    self.ctau[2][ibl] = self.ctau[2][ibl + idif];
                    self.thet[2][ibl] = self.thet[2][ibl + idif];
                    self.dstr[2][ibl] = self.dstr[2][ibl + idif];
                    self.uedg[2][ibl] = self.uedg[2][ibl + idif];
                }
            } else {
                let idif = istold - ist;
                self.itran[1] = self.itran[1].saturating_sub(idif);
                self.itran[2] += idif;
                for ibl in (idif + 2..=self.nbl[2]).rev() {
                    self.ctau[2][ibl] = self.ctau[2][ibl - idif];
                    self.thet[2][ibl] = self.thet[2][ibl - idif];
                    self.dstr[2][ibl] = self.dstr[2][ibl - idif];
                    self.uedg[2][ibl] = self.uedg[2][ibl - idif];
                }
                let dudx = self.uedg[2][idif + 2] / self.xssi[2][idif + 2];
                for ibl in (2..=idif + 1).rev() {
                    self.ctau[2][ibl] = self.ctau[2][idif + 2];
                    self.thet[2][ibl] = self.thet[2][idif + 2];
                    self.dstr[2][ibl] = self.dstr[2][idif + 2];
                    self.uedg[2][ibl] = dudx * self.xssi[2][ibl];
                }
                for ibl in 2..=self.nbl[1] {
                    self.ctau[1][ibl] = self.ctau[1][ibl + idif];
                    self.thet[1][ibl] = self.thet[1][ibl + idif];
                    self.dstr[1][ibl] = self.dstr[1][ibl + idif];
                    self.uedg[1][ibl] = self.uedg[1][ibl + idif];
                }
            }
            let ueps = 1.0e-7;
            for is in 1..=2 {
                for ibl in 2..=self.nbl[is] {
                    let i = self.ipan[is][ibl];
                    if self.uedg[is][ibl] <= ueps {
                        self.uedg[is][ibl] = ueps;
                        self.qvis[i] = self.vti[is][ibl] * ueps;
                        self.gam[i] = self.vti[is][ibl] * ueps;
                    }
                }
            }
        }
        for is in 1..=2 {
            for ibl in 2..=self.nbl[is] {
                self.mass[is][ibl] = self.dstr[is][ibl] * self.uedg[is][ibl];
            }
        }
    }
}

/// Normal unit vectors at panel nodes (NCALC).
pub fn ncalc(x: &[f64], y: &[f64], s: &[f64], n: usize, xn: &mut [f64], yn: &mut [f64]) {
    if n <= 1 {
        return;
    }
    segspl(x, xn, s, n);
    segspl(y, yn, s, n);
    for i in 1..=n {
        let sx = yn[i];
        let sy = -xn[i];
        let smod = (sx * sx + sy * sy).sqrt();
        xn[i] = if smod == 0.0 { -1.0 } else { sx / smod };
        yn[i] = if smod == 0.0 { 0.0 } else { sy / smod };
    }
    for i in 1..n {
        if s[i] == s[i + 1] {
            let sx = 0.5 * (xn[i] + xn[i + 1]);
            let sy = 0.5 * (yn[i] + yn[i + 1]);
            let smod = (sx * sx + sy * sy).sqrt();
            xn[i] = if smod == 0.0 { -1.0 } else { sx / smod };
            yn[i] = if smod == 0.0 { 0.0 } else { sy / smod };
            xn[i + 1] = xn[i];
            yn[i + 1] = yn[i];
        }
    }
}
