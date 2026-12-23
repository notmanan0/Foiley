//! Operating points: Mach/Re scaling (MRCL, COMSET), specified alpha / CL
//! (SPECAL, SPECCL), the viscous iteration (VISCAL), forces (CLCALC,
//! CDCALC) and wake packets shared across sweep threads.

use super::*;

impl XFoil {

    /// Mach and Reynolds numbers from unit-CL values (MRCL). Returns M_CLS, sets R_CLS.
    pub fn mrcl(&mut self, cls: f64, r_cls: &mut f64) -> f64 {
        let cla = cls.max(0.000001);
        if self.retyp < 1 || self.retyp > 3 {
            self.retyp = 1;
        }
        if self.matyp < 1 || self.matyp > 3 {
            self.matyp = 1;
        }
        let mut m_cls;
        match self.matyp {
            2 => {
                self.minf = self.minf1 / cla.sqrt();
                m_cls = -0.5 * self.minf / cla;
            }
            _ => {
                self.minf = self.minf1;
                m_cls = 0.0;
            }
        }
        match self.retyp {
            2 => {
                self.reinf = self.reinf1 / cla.sqrt();
                *r_cls = -0.5 * self.reinf / cla;
            }
            3 => {
                self.reinf = self.reinf1 / cla;
                *r_cls = -self.reinf / cla;
            }
            _ => {
                self.reinf = self.reinf1;
                *r_cls = 0.0;
            }
        }
        if self.minf >= 0.99 {
            if self.verbose {
                crate::outln!("\n MRCL: CL too low for chosen Mach(CL) dependence\n      Aritificially limiting Mach to  0.99");
            }
            self.minf = 0.99;
            m_cls = 0.0;
        }
        let mut rrat = 1.0;
        if self.reinf1 > 0.0 {
            rrat = self.reinf / self.reinf1;
        }
        if rrat > 100.0 {
            self.reinf = self.reinf1 * 100.0;
            *r_cls = 0.0;
        }
        m_cls
    }

    /// Karman-Tsien parameters (COMSET).
    pub fn comset(&mut self) {
        let beta = (1.0 - self.minf * self.minf).sqrt();
        let beta_msq = -0.5 / beta;
        self.tklam = self.minf * self.minf / ((1.0 + beta) * (1.0 + beta));
        self.tkl_msq = 1.0 / ((1.0 + beta) * (1.0 + beta)) - 2.0 * self.tklam / (1.0 + beta) * beta_msq;
        if self.minf == 0.0 {
            self.cpstar = -999.0;
            self.qstar = 999.0;
        } else {
            let g = self.gamma;
            let gm1 = self.gamm1;
            let m2 = self.minf * self.minf;
            self.cpstar = 2.0 / (g * m2) * (((1.0 + 0.5 * gm1 * m2) / (1.0 + 0.5 * gm1)).powf(g / gm1) - 1.0);
            self.qstar = self.qinf / self.minf * ((1.0 + 0.5 * gm1 * m2) / (1.0 + 0.5 * gm1)).sqrt();
        }
    }

    /// TE gap geometry and TE panel strengths (TECALC).
    pub fn tecalc(&mut self) {
        let n = self.n;
        let dxte = self.x[1] - self.x[n];
        let dyte = self.y[1] - self.y[n];
        let dxs = 0.5 * (-self.xp[1] + self.xp[n]);
        let dys = 0.5 * (-self.yp[1] + self.yp[n]);
        self.ante = dxs * dyte - dys * dxte;
        self.aste = dxs * dxte + dys * dyte;
        self.dste = (dxte * dxte + dyte * dyte).sqrt();
        self.sharp = self.dste < 0.0001 * self.chord;
        let (scs, sds) = if self.sharp { (1.0, 0.0) } else { (self.ante / self.dste, self.aste / self.dste) };
        self.sigte = 0.5 * (self.gam[1] - self.gam[n]) * scs;
        self.gamte = -0.5 * (self.gam[1] - self.gam[n]) * sds;
    }

    /// Integrate surface pressures for CL, CM, CDP (CLCALC) using current gam.
    pub fn clcalc(&mut self) {
        let r = clcalc(
            self.n, &self.x, &self.y, &self.gam, &self.gam_a, self.alfa, self.minf, self.qinf, self.xcmref, self.ycmref,
        );
        self.cl = r.0;
        self.cm = r.1;
        self.cdp = r.2;
        self.cl_alf = r.3;
        self.cl_msq = r.4;
    }

    /// Viscous drag via Squire-Young and friction drag (CDCALC).
    pub fn cdcalc(&mut self) {
        let sa = self.alfa.sin();
        let ca = self.alfa.cos();
        if self.lvisc && self.lblini {
            let nb2 = self.nbl[2];
            let thwake = self.thet[2][nb2];
            let urat = self.uedg[2][nb2] / self.qinf;
            let uewake = self.uedg[2][nb2] * (1.0 - self.tklam) / (1.0 - self.tklam * urat * urat);
            let shwake = self.dstr[2][nb2] / self.thet[2][nb2];
            self.cd = 2.0 * thwake * (uewake / self.qinf).powf(0.5 * (5.0 + shwake));
        } else {
            self.cd = 0.0;
        }
        let mut cdf = 0.0;
        for is in 1..=2 {
            for ibl in 3..=self.iblte[is] {
                let i = self.ipan[is][ibl];
                let im = self.ipan[is][ibl - 1];
                let dx = (self.x[i] - self.x[im]) * ca + (self.y[i] - self.y[im]) * sa;
                cdf += 0.5 * (self.tau[is][ibl] + self.tau[is][ibl - 1]) * dx * 2.0 / (self.qinf * self.qinf);
            }
        }
        self.cdf = cdf;
    }

    pub(crate) fn set_gam_from_alfa(&mut self) {
        let cosa = self.alfa.cos();
        let sina = self.alfa.sin();
        for i in 1..=self.n {
            self.gam[i] = cosa * self.gamu[1][i] + sina * self.gamu[2][i];
            self.gam_a[i] = -sina * self.gamu[1][i] + cosa * self.gamu[2][i];
        }
        self.psio = cosa * self.gamu[1][self.n + 1] + sina * self.gamu[2][self.n + 1];
    }

    /// Converge to specified alpha (SPECAL).
    pub fn specal(&mut self) {
        #[cfg(feature = "phase-timing")]
        let _timer = crate::phase_timing::enter(crate::phase_timing::Phase::Spec);
        if !self.lgamu || !self.lqaij {
            self.ggcalc();
        }
        self.cosa = self.alfa.cos();
        self.sina = self.alfa.sin();
        self.set_gam_from_alfa();
        self.tecalc();
        self.qiset();

        let mut clm = 1.0;
        let mut reinf_clm = 0.0;
        let mut minf_clm = self.mrcl(clm, &mut reinf_clm);
        self.comset();
        self.clcalc();
        let mut ok = false;
        for _itcl in 0..20 {
            let msq_clm = 2.0 * self.minf * minf_clm;
            let dclm = (self.cl - clm) / (1.0 - self.cl_msq * msq_clm);
            let clm1 = clm;
            let mut rlx = 1.0;
            for _irlx in 0..12 {
                clm = clm1 + rlx * dclm;
                minf_clm = self.mrcl(clm, &mut reinf_clm);
                if self.matyp == 1 || self.minf == 0.0 || minf_clm != 0.0 {
                    break;
                }
                rlx *= 0.5;
            }
            self.comset();
            self.clcalc();
            if dclm.abs() <= 1.0e-6 {
                ok = true;
                break;
            }
        }
        if !ok && self.verbose {
            crate::outln!(" SPECAL:  Minf convergence failed");
        }
        let cl = self.cl;
        let mut rcl = 0.0;
        self.minf_cl = self.mrcl(cl, &mut rcl);
        self.reinf_cl = rcl;
        self.comset();
        self.clcalc();
        let n = self.n;
        let nw = self.nw;
        if self.lvisc {
            cpcalc(n + nw, &self.qvis, self.qinf, self.minf, &mut self.cpv);
            cpcalc(n + nw, &self.qinv, self.qinf, self.minf, &mut self.cpi);
        } else {
            cpcalc(n, &self.qinv, self.qinf, self.minf, &mut self.cpi);
        }
    }

    /// Converge to specified inviscid CL (SPECCL).
    pub fn speccl(&mut self) {
        #[cfg(feature = "phase-timing")]
        let _timer = crate::phase_timing::enter(crate::phase_timing::Phase::Spec);
        if !self.lgamu || !self.lqaij {
            self.ggcalc();
        }
        let mut rcl = 0.0;
        self.minf_cl = self.mrcl(self.clspec, &mut rcl);
        self.reinf_cl = rcl;
        self.comset();
        self.set_gam_from_alfa();
        self.clcalc();
        let mut ok = false;
        for _ in 0..20 {
            let dalfa = (self.clspec - self.cl) / self.cl_alf;
            self.alfa += dalfa;
            self.set_gam_from_alfa();
            self.clcalc();
            if dalfa.abs() <= 1.0e-6 {
                ok = true;
                break;
            }
        }
        if !ok && self.verbose {
            crate::outln!(" SPECCL:  CL convergence failed");
        }
        self.tecalc();
        self.qiset();
        let n = self.n;
        let nw = self.nw;
        if self.lvisc {
            cpcalc(n + nw, &self.qvis, self.qinf, self.minf, &mut self.cpv);
            cpcalc(n + nw, &self.qinv, self.qinf, self.minf, &mut self.cpi);
        } else {
            cpcalc(n, &self.qinv, self.qinf, self.minf, &mut self.cpi);
        }
    }

    /// Converge viscous operating point (VISCAL). Returns true if converged.
    pub fn viscal(&mut self, niter: usize) -> bool {
        #[cfg(feature = "phase-timing")]
        let _timer = crate::phase_timing::enter(crate::phase_timing::Phase::Viscal);
        const EPS1: f64 = 1.0e-4;
        // Preserve tolerance-based wake retention and initialise each engine's
        // surface back-substitutions before borrowing another engine's wake.
        let cache = self.wake_cache.as_ref().filter(|_| !self.lwake && self.lalfa).cloned();
        if self.ladij {
            if let Some(pack) = cache.as_ref().and_then(|c| c.get(self)) {
                #[cfg(feature = "phase-timing")]
                crate::phase_timing::wake_hit();
                self.install_wake((*pack).clone());
            }
        }
        if !self.lwake {
            self.xywake();
        }
        self.qwcalc();
        self.qiset();
        if !self.lipan {
            if self.lblini {
                self.gamqv();
            }
            self.stfind();
            self.iblpan();
            self.xicalc();
            self.iblsys();
        }
        self.uicalc();
        if !self.lblini {
            for is in 1..=2 {
                for ibl in 1..=self.nbl[is] {
                    self.uedg[is][ibl] = self.uinv[is][ibl];
                }
            }
        }
        let n = self.n;
        let nw = self.nw;
        if self.lvconv {
            self.qvfue();
            if self.lvisc {
                cpcalc(n + nw, &self.qvis, self.qinf, self.minf, &mut self.cpv);
                cpcalc(n + nw, &self.qinv, self.qinf, self.minf, &mut self.cpi);
            } else {
                cpcalc(n, &self.qinv, self.qinf, self.minf, &mut self.cpi);
            }
            self.gamqv();
            self.clcalc();
            self.cdcalc();
        }
        if !self.lwdij || !self.ladij {
            self.qdcalc();
            if let Some(cache) = cache {
                cache.save(self);
            }
        }
        if self.verbose {
            crate::outln!("\n Solving BL system ...");
        }
        let mut conv = false;
        self.viscal_iters = 0;
        // DIJ is fixed during this loop. Always assemble UEM on entry, after
        // any wake rebuild or precomputed wake installation. STMOVE changes
        // the station mapping only when stagnation crosses a panel boundary.
        let mut reuse_uem = false;
        let mut history: Vec<f64> = Vec::new();
        for iter in 1..=niter {
            self.viscal_iters = iter;
            self.setbl_with_uem(reuse_uem);
            self.blsolv();
            self.update();
            if self.lalfa {
                let cl = self.cl;
                let mut rcl = 0.0;
                self.minf_cl = self.mrcl(cl, &mut rcl);
                self.reinf_cl = rcl;
                self.comset();
            } else {
                self.qiset();
                self.uicalc();
            }
            self.qvfue();
            self.gamqv();
            let previous_ist = self.ist;
            self.stmove();
            reuse_uem = self.ist == previous_ist;
            self.clcalc();
            self.cdcalc();
            if self.verbose {
                if self.rlx < 1.0 {
                    crate::outln!(
                        "\n {:3}   rms: {}   max: {}   {} at {:4}{:3}   RLX:{:6.3}",
                        iter,
                        crate::fmt::e_fmt(self.rmsbl, 10, 4),
                        crate::fmt::e_fmt(self.rmxbl, 10, 4),
                        self.vmxbl,
                        self.imxbl,
                        self.ismxbl,
                        self.rlx
                    );
                } else {
                    crate::outln!(
                        "\n {:3}   rms: {}   max: {}   {} at {:4}{:3}",
                        iter,
                        crate::fmt::e_fmt(self.rmsbl, 10, 4),
                        crate::fmt::e_fmt(self.rmxbl, 10, 4),
                        self.vmxbl,
                        self.imxbl,
                        self.ismxbl
                    );
                }
            }
            if self.solver_version == SolverVersion::Xfoil697 {
                self.cdp = self.cd - self.cdf;
            }
            if self.verbose {
                crate::outln!("       a ={:7.3}      CL ={:8.4}", self.alfa / DTOR, self.cl);
                crate::outln!("      Cm ={:8.4}     CD ={:9.5}   =>   CDf ={:9.5}    CDp ={:9.5}", self.cm, self.cd, self.cdf, self.cd - self.cdf);
            }
            if self.rmsbl < EPS1 {
                self.lvconv = true;
                self.avisc = self.alfa;
                self.mvisc = self.minf;
                conv = true;
                break;
            }
            if self.cancel.is_cancelled() {
                break;
            }
            if let Some(stall) = self.stall {
                history.push(self.rmsbl);
                if stall.hopeless(&history) {
                    break;
                }
            }
        }
        if !conv && self.verbose {
            crate::outln!(" VISCAL:  Convergence failed");
        }
        cpcalc(n + nw, &self.qinv, self.qinf, self.minf, &mut self.cpi);
        cpcalc(n + nw, &self.qvis, self.qinf, self.minf, &mut self.cpv);
        #[cfg(feature = "phase-timing")]
        crate::phase_timing::iterations(conv, self.viscal_iters);
        conv
    }

    /// Minimum Cp (FCPMIN).
    pub fn fcpmin(&mut self) {
        let n = self.n;
        self.xcpmni = self.x[1];
        self.xcpmnv = self.x[1];
        self.cpmni = self.cpi[1];
        self.cpmnv = self.cpv[1];
        for i in 2..=n + self.nw {
            if self.cpi[i] < self.cpmni {
                self.xcpmni = self.x[i];
                self.cpmni = self.cpi[i];
            }
            if self.cpv[i] < self.cpmnv {
                self.xcpmnv = self.x[i];
                self.cpmnv = self.cpv[i];
            }
        }
        if self.lvisc {
            self.cpmn = self.cpmnv;
        } else {
            self.cpmn = self.cpmni;
            self.cpmnv = self.cpmni;
            self.xcpmnv = self.xcpmni;
        }
    }
}

/// Compressible Cp from speed (CPCALC). Returns true if density went negative.
pub fn cpcalc(n: usize, q: &[f64], qinf: f64, minf: f64, cp: &mut [f64]) -> bool {
    let beta = (1.0 - minf * minf).sqrt();
    let bfac = 0.5 * minf * minf / (1.0 + beta);
    let mut denneg = false;
    for i in 1..=n {
        let cpinc = 1.0 - (q[i] / qinf) * (q[i] / qinf);
        let den = beta + bfac * cpinc;
        cp[i] = cpinc / den;
        if den <= 0.0 {
            denneg = true;
        }
    }
    denneg
}

/// CLCALC: returns (cl, cm, cdp, cl_alf, cl_msq).
#[allow(clippy::too_many_arguments)]
pub fn clcalc(
    n: usize,
    x: &[f64],
    y: &[f64],
    gam: &[f64],
    gam_a: &[f64],
    alfa: f64,
    minf: f64,
    qinf: f64,
    xref: f64,
    yref: f64,
) -> (f64, f64, f64, f64, f64) {
    let sa = alfa.sin();
    let ca = alfa.cos();
    let beta = (1.0 - minf * minf).sqrt();
    let beta_msq = -0.5 / beta;
    let bfac = 0.5 * minf * minf / (1.0 + beta);
    let bfac_msq = 0.5 / (1.0 + beta) - bfac / (1.0 + beta) * beta_msq;
    let mut cl = 0.0;
    let mut cm = 0.0;
    let mut cdp = 0.0;
    let mut cl_alf = 0.0;
    let mut cl_msq = 0.0;
    let i = 1;
    let cginc = 1.0 - (gam[i] / qinf) * (gam[i] / qinf);
    let mut cpg1 = cginc / (beta + bfac * cginc);
    let mut cpg1_msq = -cpg1 / (beta + bfac * cginc) * (beta_msq + bfac_msq * cginc);
    let cpi_gam = -2.0 * gam[i] / (qinf * qinf);
    let cpc_cpi = (1.0 - bfac * cpg1) / (beta + bfac * cginc);
    let mut cpg1_alf = cpc_cpi * cpi_gam * gam_a[i];
    for i in 1..=n {
        let ip = if i == n { 1 } else { i + 1 };
        let cginc = 1.0 - (gam[ip] / qinf) * (gam[ip] / qinf);
        let cpg2 = cginc / (beta + bfac * cginc);
        let cpg2_msq = -cpg2 / (beta + bfac * cginc) * (beta_msq + bfac_msq * cginc);
        let cpi_gam = -2.0 * gam[ip] / (qinf * qinf);
        let cpc_cpi = (1.0 - bfac * cpg2) / (beta + bfac * cginc);
        let cpg2_alf = cpc_cpi * cpi_gam * gam_a[ip];

        let dx = (x[ip] - x[i]) * ca + (y[ip] - y[i]) * sa;
        let dy = (y[ip] - y[i]) * ca - (x[ip] - x[i]) * sa;
        let dg = cpg2 - cpg1;
        let ax = (0.5 * (x[ip] + x[i]) - xref) * ca + (0.5 * (y[ip] + y[i]) - yref) * sa;
        let ay = (0.5 * (y[ip] + y[i]) - yref) * ca - (0.5 * (x[ip] + x[i]) - xref) * sa;
        let ag = 0.5 * (cpg2 + cpg1);
        let dx_alf = -(x[ip] - x[i]) * sa + (y[ip] - y[i]) * ca;
        let ag_alf = 0.5 * (cpg2_alf + cpg1_alf);
        let ag_msq = 0.5 * (cpg2_msq + cpg1_msq);
        cl += dx * ag;
        cdp -= dy * ag;
        cm -= dx * (ag * ax + dg * dx / 12.0) + dy * (ag * ay + dg * dy / 12.0);
        cl_alf += dx * ag_alf + ag * dx_alf;
        cl_msq += dx * ag_msq;
        cpg1 = cpg2;
        cpg1_alf = cpg2_alf;
        cpg1_msq = cpg2_msq;
    }
    (cl, cm, cdp, cl_alf, cl_msq)
}

/// Wake geometry and wake source-influence data for one angle of attack
/// (everything XYWAKE + QWCALC + QDCALC produce that depends on alpha).
/// Used to precompute the next sweep point on a helper thread.
#[derive(Clone, Debug)]
pub struct WakePack {
    pub alfa: f64,
    pub nw: usize,
    pub n: usize,
    pub x: Vec<f64>,
    pub y: Vec<f64>,
    pub s: Vec<f64>,
    pub nx: Vec<f64>,
    pub ny: Vec<f64>,
    pub apanel: Vec<f64>,
    pub q1: Vec<f64>,
    pub q2: Vec<f64>,
    pub dij: Mat,
}
