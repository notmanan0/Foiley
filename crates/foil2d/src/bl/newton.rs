//! Global Newton system assembly (SETBL) and the relaxed update (UPDATE).

use super::*;

impl XFoil {

    /// Build the mass-influence matrix M[iv][jv] = dUe(iv)/dm(jv)
    /// (the UE_M rows of SETBL/UESET/UPDATE), rows in parallel.
    pub fn build_uem(&mut self) {
        #[cfg(feature = "phase-timing")]
        let _timer = crate::phase_timing::enter(crate::phase_timing::Phase::BuildUem);
        let nsys = self.nsys;
        let ld = self.ldm;
        if self.uem.len() < (nsys + 1) * ld {
            self.uem = vec![0.0; (nsys + 1) * ld];
        }
        let mut jpan = vec![0usize; nsys + 1];
        let mut jvti = vec![0.0f64; nsys + 1];
        for is in 1..=2 {
            for ibl in 2..=self.nbl[is] {
                let iv = self.isys[is][ibl];
                jpan[iv] = self.ipan[is][ibl];
                jvti[iv] = self.vti[is][ibl];
            }
        }
        let dij = &self.dij;
        let fill = |iv: usize, row: &mut [f64]| {
            let drow = dij.row(jpan[iv]);
            let vt = jvti[iv];
            for jv in 1..=nsys {
                row[jv] = -vt * jvti[jv] * drow[jpan[jv]];
            }
        };
        let m = &mut self.uem[..(nsys + 1) * ld];
        if crate::par_fine() && nsys >= 64 {
            use rayon::prelude::*;
            m.par_chunks_mut(ld).enumerate().skip(1).for_each(|(iv, row)| fill(iv, row));
        } else {
            for (iv, row) in m.chunks_mut(ld).enumerate().skip(1) {
                fill(iv, row);
            }
        }
    }

    /// UESET using the precomputed M matrix (same summation order).
    pub(crate) fn ueset_m(&mut self) {
        #[cfg(feature = "phase-timing")]
        let _timer = crate::phase_timing::enter(crate::phase_timing::Phase::Ueset);
        let nsys = self.nsys;
        let mut mv = vec![0.0; nsys + 1];
        for js in 1..=2 {
            for jbl in 2..=self.nbl[js] {
                mv[self.isys[js][jbl]] = self.mass[js][jbl];
            }
        }
        let mut dui = vec![0.0; nsys + 1];
        matvec_rows(&self.uem, self.ldm, nsys, &[&mv], &mut [&mut dui]);
        for is in 1..=2 {
            for ibl in 2..=self.nbl[is] {
                let iv = self.isys[is][ibl];
                self.uedg[is][ibl] = self.uinv[is][ibl] + dui[iv];
            }
        }
    }

    /// Set up global Newton system (SETBL).
    pub fn setbl(&mut self) {
        self.setbl_with_uem(false);
    }

    pub(crate) fn setbl_with_uem(&mut self, reuse_uem: bool) {
        #[cfg(feature = "phase-timing")]
        let _timer = crate::phase_timing::enter(crate::phase_timing::Phase::SetBl);
        let clmr = if self.lalfa { self.cl } else { self.clspec };
        let mut re_clmr = 0.0;
        let ma_clmr = self.mrcl(clmr, &mut re_clmr);
        let msq_clmr = 2.0 * self.minf * ma_clmr;
        self.comset();

        {
            let b = &mut self.bl;
            b.gambl = self.gamma;
            b.gm1bl = self.gamm1;
            b.qinfbl = self.qinf;
            b.tkbl = self.tklam;
            b.tkbl_ms = self.tkl_msq;
            let gm1 = b.gm1bl;
            let minf = self.minf;
            let f = 1.0 + 0.5 * gm1 * minf * minf;
            b.rstbl = f.powf(1.0 / gm1);
            b.rstbl_ms = 0.5 * b.rstbl / f;
            b.hstinv = gm1 * (minf / b.qinfbl).powi(2) / f;
            b.hstinv_ms = gm1 * (1.0 / b.qinfbl).powi(2) / f - 0.5 * gm1 * b.hstinv / f;
            let herat = 1.0 - 0.5 * b.qinfbl * b.qinfbl * b.hstinv;
            let herat_ms = -0.5 * b.qinfbl * b.qinfbl * b.hstinv_ms;
            let hv = b.hvrat;
            b.reybl = self.reinf * (herat * herat * herat).sqrt() * (1.0 + hv) / (herat + hv);
            b.reybl_re = (herat * herat * herat).sqrt() * (1.0 + hv) / (herat + hv);
            b.reybl_ms = b.reybl * (1.5 / herat - 1.0 / (herat + hv)) * herat_ms;

            b.idampv = self.idamp;
            b.dwte = self.wgap[1];
        }

        if !self.lblini {
            if self.verbose {
                crate::outln!("\n Initializing BL ...");
            }
            self.mrchue();
            self.lblini = true;
        }
        self.mrchdu();

        if !reuse_uem {
            self.build_uem();
        }

        let nsys = self.nsys;
        let mut usav = [vec![0.0; self.nbl[1] + 1], vec![0.0; self.nbl[1] + 1], vec![0.0; self.nbl[2] + 1]];
        for is in 1..=2 {
            for ibl in 2..=self.nbl[is] {
                usav[is][ibl] = self.uedg[is][ibl];
            }
        }
        self.ueset_m();
        for is in 1..=2 {
            for ibl in 2..=self.nbl[is] {
                std::mem::swap(&mut usav[is][ibl], &mut self.uedg[is][ibl]);
            }
        }

        let jvle1 = self.isys[1][2];
        let jvle2 = self.isys[2][2];
        let jvte1 = self.isys[1][self.iblte[1]];
        let jvte2 = self.isys[2][self.iblte[2]];
        let dule1 = self.uedg[1][2] - usav[1][2];
        let dule2 = self.uedg[2][2] - usav[2][2];
        let ule1_a = self.uinv_a[1][2];
        let ule2_a = self.uinv_a[2][2];

        // per-station coefficients for the parallel VM fill
        let mut sc = std::mem::take(&mut self.stcoef);
        sc.clear();
        sc.resize(nsys + 1, StCoef::default());

        let mut ami = 0.0;
        let mut cti = 0.0;
        self.tindex = [0.0; 3];
        for is in 1..=2 {
            self.bl.amcrit = self.ncrit(is);
            let mut u1_a = 0.0;
            let mut d1_a = 0.0;
            let mut due1 = 0.0;
            let mut dds1 = 0.0;
            let mut d1: D1Kind = D1Kind::Zero;
            let mut u1row: usize = 0;
            self.bl.bule = 1.0;
            self.xifset(is);
            self.bl.tran = false;
            self.bl.turb = false;

            let (mut tte_tte1, mut tte_tte2, mut cte_cte1, mut cte_cte2, mut cte_tte1, mut cte_tte2) = (0.0, 0.0, 0.0, 0.0, 0.0, 0.0);
            for ibl in 2..=self.nbl[is] {
                let iv = self.isys[is][ibl];
                self.bl.simi = ibl == 2;
                self.bl.wake = ibl > self.iblte[is];
                self.bl.tran = ibl == self.itran[is];
                self.bl.turb = ibl > self.itran[is];

                let xsi = self.xssi[is][ibl];
                if ibl < self.itran[is] {
                    ami = self.ctau[is][ibl];
                }
                if ibl >= self.itran[is] {
                    cti = self.ctau[is][ibl];
                }
                let uei = self.uedg[is][ibl];
                let thi = self.thet[is][ibl];
                let mdi = self.mass[is][ibl];
                let dsi = mdi / uei;
                let dswaki = if self.bl.wake { self.wgap[ibl - self.iblte[is]] } else { 0.0 };

                let d2_m2 = 1.0 / uei;
                let d2_u2 = -dsi / uei;
                let u2_a = self.uinv_a[is][ibl];
                let d2_a = d2_u2 * u2_a;
                let due2 = self.uedg[is][ibl] - usav[is][ibl];
                let dds2 = d2_u2 * due2;

                self.bl.blprv(xsi, ami, cti, thi, dsi, dswaki, uei);
                self.bl.blkin();
                if self.bl.tran {
                    self.bl.trchek();
                    ami = self.bl.c2.ampl;
                }
                if ibl == self.itran[is] && !self.bl.tran && self.verbose {
                    crate::outln!(" SETBL: Xtr???  n1 n2: {} {}", self.bl.c1.ampl, self.bl.c2.ampl);
                }

                if ibl == self.iblte[is] + 1 {
                    let (i1, i2) = (self.iblte[1], self.iblte[2]);
                    let (cte, tte, dte) = self.te_quantities();
                    self.bl.tesys(cte, tte, dte);
                    tte_tte1 = 1.0;
                    tte_tte2 = 1.0;
                    let dte_mte1 = 1.0 / self.uedg[1][i1];
                    let dte_ute1 = -self.dstr[1][i1] / self.uedg[1][i1];
                    let dte_mte2 = 1.0 / self.uedg[2][i2];
                    let dte_ute2 = -self.dstr[2][i2] / self.uedg[2][i2];
                    cte_cte1 = self.thet[1][i1] / tte;
                    cte_cte2 = self.thet[2][i2] / tte;
                    cte_tte1 = (self.ctau[1][i1] - cte) / tte;
                    cte_tte2 = (self.ctau[2][i2] - cte) / tte;
                    d1 = D1Kind::Te { ute1: dte_ute1, ute2: dte_ute2, mte1: dte_mte1, mte2: dte_mte2 };
                    due1 = 0.0;
                    dds1 = dte_ute1 * (self.uedg[1][i1] - usav[1][i1]) + dte_ute2 * (self.uedg[2][i2] - usav[2][i2]);
                } else {
                    self.bl.blsys();
                }

                {
                    let c2 = &self.bl.c2;
                    self.tau[is][ibl] = 0.5 * c2.r * c2.u * c2.u * c2.cf;
                    self.dis[is][ibl] = c2.r * c2.u * c2.u * c2.u * c2.di * c2.hs * 0.5;
                    self.ctq[is][ibl] = c2.cq;
                    self.delt[is][ibl] = c2.de;
                }

                let (xi_ule1, xi_ule2) = if is == 1 { (self.sst_go, -self.sst_gp) } else { (-self.sst_go, self.sst_gp) };

                let vs1 = self.bl.vs1;
                let vs2 = self.bl.vs2;
                let vsx = self.bl.vsx;
                let mut co = [[0.0; 5]; 3];
                for k in 0..3 {
                    let e = vs1[k][4] + vs2[k][4] + vsx[k];
                    co[k] = [vs1[k][2], vs1[k][3], vs2[k][2], vs2[k][3], e];
                    self.vb[iv][k][0] = vs1[k][0];
                    self.vb[iv][k][1] = vs1[k][1];
                    self.va[iv][k][0] = vs2[k][0];
                    self.va[iv][k][1] = vs2[k][1];
                    if self.lalfa {
                        self.vdel[iv][k][1] = self.bl.vsr[k] * re_clmr + self.bl.vsm[k] * msq_clmr;
                    } else {
                        self.vdel[iv][k][1] = (vs1[k][3] * u1_a + vs1[k][2] * d1_a)
                            + (vs2[k][3] * u2_a + vs2[k][2] * d2_a)
                            + e * (xi_ule1 * ule1_a + xi_ule2 * ule2_a);
                    }
                    self.vdel[iv][k][0] = self.bl.vsrez[k]
                        + (vs1[k][3] * due1 + vs1[k][2] * dds1)
                        + (vs2[k][3] * due2 + vs2[k][2] * dds2)
                        + e * (xi_ule1 * dule1 + xi_ule2 * dule2);
                }
                sc[iv] = StCoef { co, xi1: xi_ule1, xi2: xi_ule2, d2_u2, d2_m2, d1, u1row };

                if ibl == self.iblte[is] + 1 {
                    for k in 0..3 {
                        self.vz[k][0] = vs1[k][0] * cte_cte1;
                        self.vz[k][1] = vs1[k][0] * cte_tte1 + vs1[k][1] * tte_tte1;
                        self.vb[iv][k][0] = vs1[k][0] * cte_cte2;
                        self.vb[iv][k][1] = vs1[k][0] * cte_tte2 + vs1[k][1] * tte_tte2;
                    }
                }

                if self.bl.tran {
                    self.bl.turb = true;
                    self.itran[is] = ibl;
                    self.tforce[is] = self.bl.trforc;
                    self.xssitr[is] = self.bl.xt;
                    let str_ = if is == 1 { self.sst - self.bl.xt } else { self.sst + self.bl.xt };
                    let chx = self.xte - self.xle;
                    let chy = self.yte - self.yle;
                    let chsq = chx * chx + chy * chy;
                    let n = self.n;
                    let xtr = seval(str_, &self.x, &self.xp, &self.s, n);
                    let ytr = seval(str_, &self.y, &self.yp, &self.s, n);
                    self.xoctr[is] = ((xtr - self.xle) * chx + (ytr - self.yle) * chy) / chsq;
                }
                self.bl.tran = false;

                if ibl == self.iblte[is] {
                    self.bl.turb = true;
                    self.bl.wake = true;
                    self.bl.blvar(3);
                    self.bl.blmid(3);
                }

                if ibl == self.itran[is] && self.bl.c2.x > self.bl.c1.x {
                    let fraction = (self.bl.xt - self.bl.c1.x) / (self.bl.c2.x - self.bl.c1.x);
                    self.tindex[is] = if is == 1 {
                        (self.ist as f64 - self.itran[is] as f64 + 3.0) - fraction
                    } else {
                        (self.ist + self.itran[is] - 2) as f64 + fraction
                    };
                }

                // "2" -> "1" for the next station
                d1 = D1Kind::Prev { row: iv, d_u: d2_u2, d_m: d2_m2 };
                u1row = iv;
                u1_a = u2_a;
                d1_a = d2_a;
                due1 = due2;
                dds1 = dds2;
                self.bl.c1 = self.bl.c2;
            }
            if self.verbose {
                if self.tforce[is] {
                    crate::outln!(" Side{:2} forced transition at x/c = {:7.4}{:5}", is, self.xoctr[is], self.itran[is]);
                } else {
                    crate::outln!(" Side{:2}  free  transition at x/c = {:7.4}{:5}", is, self.xoctr[is], self.itran[is]);
                }
            }
        }

        // ---- parallel fill of VM rows (bit-identical to the sequential Fortran formulas)
        let ldm = self.ldm;
        let mut vm = std::mem::take(&mut self.vm);
        {
            let uem = &self.uem;
            let row = |iv: usize| &uem[iv * ldm..iv * ldm + nsys + 1];
            let zero = vec![0.0f64; nsys + 1];
            let sc = &sc;
            let fill = |iv: usize, blk: &mut [f64], d1v: &mut Vec<f64>, d2v: &mut Vec<f64>| {
                let c = &sc[iv];
                let u2 = row(iv);
                let u1: &[f64] = if c.u1row > 0 { row(c.u1row) } else { &zero };
                let l1 = row(jvle1);
                let l2 = row(jvle2);
                d1v.clear();
                d1v.resize(nsys + 1, 0.0);
                match c.d1 {
                    D1Kind::Zero => {}
                    D1Kind::Prev { row: pr, d_u, d_m } => {
                        let p = row(pr);
                        for (o, &pv) in d1v.iter_mut().zip(p.iter()) {
                            *o = d_u * pv;
                        }
                        d1v[pr] += d_m;
                    }
                    D1Kind::Te { ute1, ute2, mte1, mte2 } => {
                        let t1 = row(jvte1);
                        let t2 = row(jvte2);
                        for ((o, &a), &b) in d1v.iter_mut().zip(t1.iter()).zip(t2.iter()) {
                            *o = ute1 * a + ute2 * b;
                        }
                        d1v[jvte1] += mte1;
                        d1v[jvte2] += mte2;
                    }
                }
                d2v.clear();
                d2v.resize(nsys + 1, 0.0);
                for (o, &u) in d2v.iter_mut().zip(u2.iter()) {
                    *o = c.d2_u2 * u;
                }
                d2v[iv] += c.d2_m2;
                for k in 0..3 {
                    let [a, b, cc, d, e] = c.co[k];
                    let (x1, x2) = (c.xi1, c.xi2);
                    let r = &mut blk[k * ldm + 1..k * ldm + nsys + 1];
                    let it = r
                        .iter_mut()
                        .zip(&d1v[1..])
                        .zip(&u1[1..])
                        .zip(&d2v[1..])
                        .zip(&u2[1..])
                        .zip(&l1[1..])
                        .zip(&l2[1..]);
                    for ((((((o, &dd1), &uu1), &dd2), &uu2), &ll1), &ll2) in it {
                        *o = a * dd1 + b * uu1 + cc * dd2 + d * uu2 + e * (x1 * ll1 + x2 * ll2);
                    }
                }
            };
            let blocks = &mut vm[..(nsys + 1) * 3 * ldm];
            if crate::par_fine() && nsys >= 64 {
                use rayon::prelude::*;
                blocks
                    .par_chunks_mut(3 * ldm)
                    .enumerate()
                    .skip(1)
                    .for_each_init(|| (Vec::new(), Vec::new()), |(a, b), (iv, blk)| fill(iv, blk, a, b));
            } else {
                let (mut a, mut b) = (Vec::new(), Vec::new());
                for (iv, blk) in blocks.chunks_mut(3 * ldm).enumerate().skip(1) {
                    fill(iv, blk, &mut a, &mut b);
                }
            }
        }
        self.vm = vm;
        self.stcoef = sc;
    }

    /// Apply Newton deltas with under-relaxation (UPDATE).
    pub fn update(&mut self) {
        #[cfg(feature = "phase-timing")]
        let _timer = crate::phase_timing::enter(crate::phase_timing::Phase::Update);
        let dalmax = 0.5 * DTOR;
        let dalmin = -0.5 * DTOR;
        let dclmax = 0.5;
        let mut dclmin = -0.5;
        if self.matyp != 1 {
            dclmin = (-0.5f64).max(-0.9 * self.cl);
        }
        let hstinv = self.gamm1 * (self.minf / self.qinf).powi(2) / (1.0 + 0.5 * self.gamm1 * self.minf * self.minf);

        let nsys = self.nsys;
        // flatten mass+vdel per jv to speed the inner loop
        let mut mpd = vec![0.0; nsys + 1];
        let mut vd2 = vec![0.0; nsys + 1];
        for js in 1..=2 {
            for jbl in 2..=self.nbl[js] {
                let jv = self.isys[js][jbl];
                mpd[jv] = self.mass[js][jbl] + self.vdel[jv][2][0];
                vd2[jv] = -self.vdel[jv][2][1];
            }
        }
        let mut unew = [vec![0.0; self.nbl[1] + 1], vec![0.0; self.nbl[1] + 1], vec![0.0; self.nbl[2] + 1]];
        let mut u_ac = [vec![0.0; self.nbl[1] + 1], vec![0.0; self.nbl[1] + 1], vec![0.0; self.nbl[2] + 1]];
        let mut duiv = vec![0.0; nsys + 1];
        let mut duacv = vec![0.0; nsys + 1];
        matvec_rows(&self.uem, self.ldm, nsys, &[&mpd, &vd2], &mut [&mut duiv, &mut duacv]);
        for is in 1..=2 {
            for ibl in 2..=self.nbl[is] {
                let iv = self.isys[is][ibl];
                let dui = duiv[iv];
                let dui_ac = duacv[iv];
                let uinv_ac = if self.lalfa { 0.0 } else { self.uinv_a[is][ibl] };
                unew[is][ibl] = self.uinv[is][ibl] + dui;
                u_ac[is][ibl] = uinv_ac + dui_ac;
            }
        }
        let n = self.n;
        let mut qnew = vec![0.0; n + 1];
        let mut q_ac = vec![0.0; n + 1];
        for is in 1..=2 {
            for ibl in 2..=self.iblte[is] {
                let i = self.ipan[is][ibl];
                qnew[i] = self.vti[is][ibl] * unew[is][ibl];
                q_ac[i] = self.vti[is][ibl] * u_ac[is][ibl];
            }
        }
        let sa = self.alfa.sin();
        let ca = self.alfa.cos();
        let minf = self.minf;
        let qinf = self.qinf;
        let beta = (1.0 - minf * minf).sqrt();
        let beta_msq = -0.5 / beta;
        let bfac = 0.5 * minf * minf / (1.0 + beta);
        let bfac_msq = 0.5 / (1.0 + beta) - bfac / (1.0 + beta) * beta_msq;
        let mut clnew = 0.0;
        let mut cl_a = 0.0;
        let mut cl_ms = 0.0;
        let mut cl_ac = 0.0;
        let i = 1;
        let cginc = 1.0 - (qnew[i] / qinf).powi(2);
        let mut cpg1 = cginc / (beta + bfac * cginc);
        let mut cpg1_ms = -cpg1 / (beta + bfac * cginc) * (beta_msq + bfac_msq * cginc);
        let cpi_q = -2.0 * qnew[i] / (qinf * qinf);
        let cpc_cpi = (1.0 - bfac * cpg1) / (beta + bfac * cginc);
        let mut cpg1_ac = cpc_cpi * cpi_q * q_ac[i];
        for i in 1..=n {
            let ip = if i == n { 1 } else { i + 1 };
            let cginc = 1.0 - (qnew[ip] / qinf).powi(2);
            let cpg2 = cginc / (beta + bfac * cginc);
            let cpg2_ms = -cpg2 / (beta + bfac * cginc) * (beta_msq + bfac_msq * cginc);
            let cpi_q = -2.0 * qnew[ip] / (qinf * qinf);
            let cpc_cpi = (1.0 - bfac * cpg2) / (beta + bfac * cginc);
            let cpg2_ac = cpc_cpi * cpi_q * q_ac[ip];
            let dx = (self.x[ip] - self.x[i]) * ca + (self.y[ip] - self.y[i]) * sa;
            let dx_a = -(self.x[ip] - self.x[i]) * sa + (self.y[ip] - self.y[i]) * ca;
            let ag = 0.5 * (cpg2 + cpg1);
            let ag_ms = 0.5 * (cpg2_ms + cpg1_ms);
            let ag_ac = 0.5 * (cpg2_ac + cpg1_ac);
            clnew += dx * ag;
            cl_a += dx_a * ag;
            cl_ms += dx * ag_ms;
            cl_ac += dx * ag_ac;
            cpg1 = cpg2;
            cpg1_ms = cpg2_ms;
            cpg1_ac = cpg2_ac;
        }

        let mut rlx = 1.0;
        let dac;
        if self.lalfa {
            dac = (clnew - self.cl) / (1.0 - cl_ac - cl_ms * 2.0 * minf * self.minf_cl);
            if rlx * dac > dclmax {
                rlx = dclmax / dac;
            }
            if rlx * dac < dclmin {
                rlx = dclmin / dac;
            }
        } else {
            dac = (clnew - self.clspec) / (0.0 - cl_ac - cl_a);
            if rlx * dac > dalmax {
                rlx = dalmax / dac;
            }
            if rlx * dac < dalmin {
                rlx = dalmin / dac;
            }
        }

        let mut rmsbl = 0.0;
        let mut rmxbl: f64 = 0.0;
        let dhi = 1.5;
        let dlo = -0.5;
        for is in 1..=2 {
            for ibl in 2..=self.nbl[is] {
                let iv = self.isys[is][ibl];
                let vd = self.vdel[iv];
                let dctau = vd[0][0] - dac * vd[0][1];
                let dthet = vd[1][0] - dac * vd[1][1];
                let dmass = vd[2][0] - dac * vd[2][1];
                let duedg = unew[is][ibl] + dac * u_ac[is][ibl] - self.uedg[is][ibl];
                let ddstr = (dmass - self.dstr[is][ibl] * duedg) / self.uedg[is][ibl];
                let dn1 = if ibl < self.itran[is] { dctau / 10.0 } else { dctau / self.ctau[is][ibl] };
                let dn2 = dthet / self.thet[is][ibl];
                let dn3 = ddstr / self.dstr[is][ibl];
                let dn4 = duedg.abs() / 0.25;
                rmsbl += dn1 * dn1 + dn2 * dn2 + dn3 * dn3 + dn4 * dn4;

                let rdn1 = rlx * dn1;
                if dn1.abs() > rmxbl.abs() {
                    rmxbl = dn1;
                    self.vmxbl = if ibl < self.itran[is] { 'n' } else { 'C' };
                    self.imxbl = ibl;
                    self.ismxbl = is;
                }
                if rdn1 > dhi {
                    rlx = dhi / dn1;
                }
                if rdn1 < dlo {
                    rlx = dlo / dn1;
                }
                let rdn2 = rlx * dn2;
                if dn2.abs() > rmxbl.abs() {
                    rmxbl = dn2;
                    self.vmxbl = 'T';
                    self.imxbl = ibl;
                    self.ismxbl = is;
                }
                if rdn2 > dhi {
                    rlx = dhi / dn2;
                }
                if rdn2 < dlo {
                    rlx = dlo / dn2;
                }
                let rdn3 = rlx * dn3;
                if dn3.abs() > rmxbl.abs() {
                    rmxbl = dn3;
                    self.vmxbl = 'D';
                    self.imxbl = ibl;
                    self.ismxbl = is;
                }
                if rdn3 > dhi {
                    rlx = dhi / dn3;
                }
                if rdn3 < dlo {
                    rlx = dlo / dn3;
                }
                let rdn4 = rlx * dn4;
                if dn4.abs() > rmxbl.abs() {
                    rmxbl = duedg;
                    self.vmxbl = 'U';
                    self.imxbl = ibl;
                    self.ismxbl = is;
                }
                if rdn4 > dhi {
                    rlx = dhi / dn4;
                }
                if rdn4 < dlo {
                    rlx = dlo / dn4;
                }
            }
        }
        self.rmsbl = (rmsbl / (4.0 * (self.nbl[1] + self.nbl[2]) as f64)).sqrt();
        self.rmxbl = rmxbl;
        self.rlx = rlx;

        if self.lalfa {
            self.cl += rlx * dac;
        } else {
            self.alfa += rlx * dac;
            self.adeg = self.alfa / DTOR;
        }

        for is in 1..=2 {
            for ibl in 2..=self.nbl[is] {
                let iv = self.isys[is][ibl];
                let vd = self.vdel[iv];
                let dctau = vd[0][0] - dac * vd[0][1];
                let dthet = vd[1][0] - dac * vd[1][1];
                let dmass = vd[2][0] - dac * vd[2][1];
                let duedg = unew[is][ibl] + dac * u_ac[is][ibl] - self.uedg[is][ibl];
                let ddstr = (dmass - self.dstr[is][ibl] * duedg) / self.uedg[is][ibl];
                self.ctau[is][ibl] += rlx * dctau;
                self.thet[is][ibl] += rlx * dthet;
                self.dstr[is][ibl] += rlx * ddstr;
                self.uedg[is][ibl] += rlx * duedg;
                let dswaki = if ibl > self.iblte[is] { self.wgap[ibl - self.iblte[is]] } else { 0.0 };
                if ibl >= self.itran[is] {
                    self.ctau[is][ibl] = self.ctau[is][ibl].min(0.25);
                }
                let hklim = if ibl <= self.iblte[is] { 1.02 } else { 1.00005 };
                let ue = self.uedg[is][ibl];
                let msq = ue * ue * hstinv / (self.gamm1 * (1.0 - 0.5 * ue * ue * hstinv));
                let mut dsw = self.dstr[is][ibl] - dswaki;
                dslim(&mut dsw, self.thet[is][ibl], msq, hklim);
                self.dstr[is][ibl] = dsw + dswaki;
                self.mass[is][ibl] = self.dstr[is][ibl] * self.uedg[is][ibl];
            }
            for ibl in 3..=self.iblte[is] {
                if self.uedg[is][ibl - 1] > 0.0 && self.uedg[is][ibl] <= 0.0 {
                    self.uedg[is][ibl] = self.uedg[is][ibl - 1];
                    self.mass[is][ibl] = self.dstr[is][ibl] * self.uedg[is][ibl];
                }
            }
        }
        for kbl in 1..=self.nbl[2] - self.iblte[2] {
            let (a, b) = (self.iblte[1] + kbl, self.iblte[2] + kbl);
            self.ctau[1][a] = self.ctau[2][b];
            self.thet[1][a] = self.thet[2][b];
            self.dstr[1][a] = self.dstr[2][b];
            self.uedg[1][a] = self.uedg[2][b];
            self.tau[1][a] = self.tau[2][b];
            self.dis[1][a] = self.dis[2][b];
            self.ctq[1][a] = self.ctq[2][b];
            self.delt[1][a] = self.delt[2][b];
            self.tstr[1][a] = self.tstr[2][b];
        }
    }
}
