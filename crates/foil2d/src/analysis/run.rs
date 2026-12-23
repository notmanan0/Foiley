//! Solving: prepared geometry, the marching solver with convergence
//! recovery, polars (types 1-4, 6), single points and point lists.

use super::*;

/// Immutable pre-paneled, pre-factored geometry (`pangen` + `ggcalc` +
/// invariant surface `ladij` block) that can be shared read-only across all
/// Reynolds numbers, polar branches, and recovery attempts of one foil.
///
/// Building it once per foil does not change a bit of the results.
#[derive(Clone)]
pub struct PreparedFoil {
    base: XFoil,
    /// wake packets shared by every Reynolds number of fixed-speed polars
    wakes: std::sync::Arc<crate::wake_cache::WakeCache>,
    pub nodes: usize,
    pub node_hash: u64,
    pub geom_hash: foiley_core::hash::Hash32,
}

impl PreparedFoil {
    pub fn new(foil: &Foil, paneling: &NodeInput, wake_length: f64) -> Result<Self, FoilError> {
        let mut xf = foil.engine_nodes(paneling)?;
        let nodes = xf.n;
        let node_hash = node_hash(&xf.x[1..=xf.n], &xf.y[1..=xf.n]);
        xf.set_wake_length(wake_length);
        let _ = catch_unwind(AssertUnwindSafe(|| xf.prepare_inviscid_surface()));
        let wakes = crate::wake_cache::WakeCache::new(crate::wake_cache::DEFAULT_BYTES);
        Ok(PreparedFoil { base: xf, wakes, nodes, node_hash, geom_hash: foil.geom_hash() })
    }

    pub fn configure(&self, st: &AnalysisSettings, re: f64) -> XFoil {
        let mut xf = self.base.clone();
        configure_engine_params(&mut xf, st, re);
        if st.polar_type == PolarType::FixedSpeed && !crate::wake_cache::exact_mode() {
            xf.wake_cache = Some(self.wakes.clone());
        }
        xf
    }
}

pub(crate) fn configure_engine_params(xf: &mut XFoil, st: &AnalysisSettings, re: f64) {
    xf.lvisc = st.viscous;
    xf.reinf1 = re;
    xf.minf1 = st.mach;
    xf.acrit = st.ncrit;
    xf.acrit_bot = st.bottom_ncrit();
    if (xf.waklen - st.wake_length).abs() > 1e-12 {
        xf.set_wake_length(st.wake_length);
    }
    xf.bl.par.dlcon = st.wake_dissipation;
    xf.xstrip[1] = st.xtr_top;
    xf.xstrip[2] = st.xtr_bot;
    xf.itmax = st.max_iter;
    xf.vaccel = st.vaccel;
    xf.xcmref = st.cm_ref.0;
    xf.ycmref = st.cm_ref.1;
    let (ma, re_t) = match st.polar_type {
        PolarType::FixedLift => (2, 2),
        PolarType::RubberChord => (1, 3),
        _ => (1, 1),
    };
    xf.matyp = ma;
    xf.retyp = re_t;
    let mut r = 0.0;
    xf.mrcl(1.0, &mut r);
    xf.comset();
    xf.lvconv = false;
    xf.lblini = false;
    xf.lipan = false;
    xf.lwake = false;
    if !crate::wake_cache::exact_mode() && std::env::var("FOILEY_STALL").map_or(true, |v| v != "0") {
        xf.stall = Some(crate::wake_cache::Stall::default());
    }
}

/// Configure a fresh engine for these settings.
pub(crate) fn setup_engine(foil: &Foil, st: &AnalysisSettings, re: f64) -> Result<XFoil, FoilError> {
    let mut xf = foil.engine_nodes(&st.paneling)?;
    xf.set_wake_length(st.wake_length);
    configure_engine_params(&mut xf, st, re);
    Ok(xf)
}

/// Solve one point with panic isolation; returns None on failure/NaN.
pub(crate) fn try_solve(xf: &mut XFoil, lalfa: bool, spec: f64, iters: usize) -> Option<FoilPoint> {
    let r = catch_unwind(AssertUnwindSafe(|| solve_point(xf, lalfa, spec, iters)));
    #[cfg(feature = "phase-timing")]
    if r.is_ok() {
        crate::rawdump::point(xf);
    }
    match r {
        Ok(sp) if sp.converged => {
            let q = sp.point;
            if q.cl.is_finite() && q.cd.is_finite() && q.cm.is_finite() && q.alpha.is_finite() {
                Some(to_foil_point(xf, &sp.point))
            } else {
                None
            }
        }
        _ => None,
    }
}

pub(crate) fn to_foil_point(xf: &XFoil, q: &crate::xpol::PolarPoint) -> FoilPoint {
    let cdf = if xf.lvisc { xf.cdf } else { 0.0 };
    FoilPoint {
        alpha: q.alpha,
        cl: q.cl,
        cd: q.cd,
        cdp: q.cdp,
        cdf,
        cm: q.cm,
        xtr_top: if xf.lvisc { q.xtr_top } else { 1.0 },
        xtr_bot: if xf.lvisc { q.xtr_bot } else { 1.0 },
        itr_top: q.itr_top,
        itr_bot: q.itr_bot,
        cpmin: q.cpmin,
        re: if xf.lvisc { xf.reinf } else { 0.0 },
        mach: xf.minf,
        iterations: if xf.lvisc { xf.viscal_iters as u32 } else { 0 },
        recovered: false,
        recovery: crate::polar::Recovery::None,
        flap: 0.0,
    }
}

/// Spec value in engine units (alpha in radians).
pub(crate) fn eng(lalfa: bool, v: f64) -> f64 {
    if lalfa {
        v * DTOR
    } else {
        v
    }
}

/// Where a marcher gets a clean engine state at its Reynolds number.
pub(crate) enum Fresh<'a> {
    /// a prepared foil configured for the settings
    Prepared(&'a PreparedFoil),
    /// a copy of a solved-geometry engine, re-scaled to the Reynolds number
    Base(&'a XFoil),
}

/// Re-scale a geometry-ready engine to Reynolds number `re` with a cold BL.
pub(crate) fn reset_re(xf: &mut XFoil, re: f64) {
    xf.reinf1 = re;
    let mut r = 0.0;
    xf.mrcl(1.0, &mut r);
    xf.comset();
    xf.lvconv = false;
    xf.lblini = false;
    xf.lipan = false;
    xf.lwake = false;
}

/// Context shared by the points of one marching chunk.
pub(crate) struct Marcher<'a> {
    src: Fresh<'a>,
    st: &'a AnalysisSettings,
    re: f64,
    lalfa: bool,
    xf: XFoil,
    last_ok: Option<f64>,
    prog: Progress,
}

impl<'a> Marcher<'a> {
    fn new(prepared: &'a PreparedFoil, st: &'a AnalysisSettings, re: f64, lalfa: bool) -> Self {
        Self::from(Fresh::Prepared(prepared), st, re, lalfa)
    }

    fn from(src: Fresh<'a>, st: &'a AnalysisSettings, re: f64, lalfa: bool) -> Self {
        let mut m = Marcher { src, st, re, lalfa, xf: XFoil::default(), last_ok: None, prog: Progress::none() };
        m.xf = m.fresh();
        m
    }

    fn fresh(&self) -> XFoil {
        match self.src {
            Fresh::Prepared(p) => p.configure(self.st, self.re),
            Fresh::Base(b) => {
                let mut xf = b.clone();
                reset_re(&mut xf, self.re);
                xf
            }
        }
    }

    fn reset_bl(&mut self) {
        self.xf.lblini = false;
        self.xf.lipan = false;
        self.xf.lvconv = false;
    }

    fn rebuild(&mut self) {
        self.xf = self.fresh();
        self.xf.cancel = self.prog.clone();
        self.last_ok = None;
    }

    /// Like [`Marcher::rebuild`], for a recovery attempt: a slow iteration
    /// may still converge, so it gets all of its iterations.
    fn rebuild_patient(&mut self) {
        self.rebuild();
        self.xf.stall = None;
    }

    /// Solve `v` (alpha deg or CL), with recovery.  Returns the point and log notes.
    fn solve(&mut self, v: f64, prog: &Progress) -> Option<FoilPoint> {
        let it = self.st.max_iter;
        self.prog = prog.clone();
        self.xf.cancel = prog.clone();
        if let Some(p) = try_solve(&mut self.xf, self.lalfa, eng(self.lalfa, v), it) {
            self.last_ok = Some(v);
            return Some(p);
        }
        if !self.st.viscous || !self.st.recover || prog.is_cancelled() {
            self.rebuild();
            return None;
        }
        // 1. fresh BL from inviscid solution, more iterations
        self.reset_bl();
        let stall = self.xf.stall.take();
        let retry = try_solve(&mut self.xf, self.lalfa, eng(self.lalfa, v), it * 2);
        self.xf.stall = stall;
        if let Some(mut p) = retry {
            p.recovered = true;
            p.recovery = crate::polar::Recovery::ReinitBl;
            prog.debug(format!("recovered {} by re-initialising the boundary layer", self.fmt(v)));
            self.last_ok = Some(v);
            return Some(p);
        }
        // 2. march in sub-steps from the last converged point, or from
        //    neighbouring points that converge from a cold start.
        //    Exact prefix checkpointing: solve `start` ONCE per starting point
        //    and reuse that bit-identical checkpoint for both nsub=2 and nsub=4.
        let unit = if self.lalfa { 1.0 } else { 0.1 };
        let mut starts: Vec<f64> = Vec::new();
        if let Some(s) = self.last_ok {
            if (s - v).abs() > 1e-9 {
                starts.push(s);
            }
        }
        // positive k = towards zero lift (usually easier), negative = away
        let dir = if v < 0.0 { -1.0 } else { 1.0 };
        for k in [1.0, -1.0, 2.0, -2.0, 4.0] {
            starts.push(v - k * unit * dir);
        }
        let mut tries = 0usize;
        for &start in &starts {
            if tries >= 6 || prog.is_cancelled() {
                break;
            }
            self.rebuild_patient();
            let start_ok = try_solve(&mut self.xf, self.lalfa, eng(self.lalfa, start), it).is_some();
            if !start_ok {
                tries += 2;
                continue;
            }
            let start_ckpt = self.xf.clone();
            for nsub in [2usize, 4usize] {
                if tries >= 6 || prog.is_cancelled() {
                    break;
                }
                tries += 1;
                if nsub == 4 {
                    self.xf = start_ckpt.clone();
                }
                let mut ok = true;
                for k in 1..nsub {
                    if prog.is_cancelled() {
                        self.rebuild();
                        return None;
                    }
                    let vk = start + (v - start) * k as f64 / nsub as f64;
                    if try_solve(&mut self.xf, self.lalfa, eng(self.lalfa, vk), it).is_none() {
                        ok = false;
                        break;
                    }
                }
                if !ok {
                    continue;
                }
                if let Some(mut p) = try_solve(&mut self.xf, self.lalfa, eng(self.lalfa, v), it) {
                    p.recovered = true;
                    p.recovery = crate::polar::Recovery::March { substeps: nsub as u32, attempts: tries as u32 };
                    self.xf.stall = stall;
                    prog.debug(format!("recovered {} by marching in {nsub} sub-steps from {}", self.fmt(v), self.fmt(start)));
                    self.last_ok = Some(v);
                    return Some(p);
                }
            }
        }
        // 3. give up; leave a clean state for the next point
        self.rebuild();
        None
    }

    fn fmt(&self, v: f64) -> String {
        if self.lalfa {
            format!("alpha={v:.2}")
        } else {
            format!("CL={v:.3}")
        }
    }
}

/// Order sweep values so marching starts at the value nearest zero and
/// moves outwards: returns chunks (each to be marched in order).
pub(crate) fn march_order(values: &[f64], from_zero: bool) -> Vec<Vec<f64>> {
    if values.is_empty() {
        return vec![];
    }
    if !from_zero {
        return vec![values.to_vec()];
    }
    let mut v = values.to_vec();
    v.sort_by(|a, b| a.total_cmp(b));
    v.dedup_by(|a, b| (*a - *b).abs() < 1e-9);
    let i0 = (0..v.len()).min_by(|&a, &b| v[a].abs().total_cmp(&v[b].abs())).unwrap();
    let up: Vec<f64> = v[i0..].to_vec();
    let down: Vec<f64> = v[..=i0].iter().rev().cloned().collect();
    let mut out = vec![up];
    if down.len() > 1 {
        out.push(down);
    }
    out
}

/// Split marching chunks further for parallel execution: a chunk
/// [a0, a1, ..., an] becomes [a0..ak], [ak..]: each later piece repeats its
/// first point, which is solved cold, recovering by marching if needed.
pub(crate) fn split_chunks(chunks: Vec<Vec<f64>>, pieces: usize) -> Vec<(Vec<f64>, bool)> {
    let mut out = Vec::new();
    let total: usize = chunks.iter().map(|c| c.len()).sum();
    for c in chunks {
        let k = ((pieces * c.len()) as f64 / total.max(1) as f64).round().max(1.0) as usize;
        let len = c.len().div_ceil(k).max(6);
        let mut first = true;
        let mut i = 0;
        while i < c.len() {
            let j = (i + len).min(c.len());
            out.push((c[i..j].to_vec(), first));
            first = false;
            i = j;
        }
    }
    out
}

/// Run a polar.  Progress counts one unit per operating point.
pub fn analyze(foil: &Foil, st: &AnalysisSettings, sweep: &Sweep, prog: &Progress) -> Result<(FoilPolar, Vec<PointDetail>), FoilError> {
    foil.validate()?;
    st.validate().map_err(FoilError::Geometry)?;
    let prepared = PreparedFoil::new(foil, &st.paneling, st.wake_length)?;
    analyze_with_prepared(foil, &prepared, st, sweep, prog)
}

/// Like [`analyze`], reusing a pre-paneled and pre-factored [`PreparedFoil`].
pub fn analyze_with_prepared(foil: &Foil, prepared: &PreparedFoil, st: &AnalysisSettings, sweep: &Sweep, prog: &Progress) -> Result<(FoilPolar, Vec<PointDetail>), FoilError> {
    st.validate().map_err(FoilError::Geometry)?;
    sweep.validate().map_err(FoilError::Geometry)?;
    crate::set_quiet(true);
    let mut polar = FoilPolar {
        name: st.polar_name(),
        foil: foil.name.clone(),
        polar_type: st.polar_type.number(),
        re: st.re,
        mach: st.mach,
        ncrit: st.ncrit,
        ncrit_bot: st.bottom_ncrit(),
        xtr_top: st.xtr_top,
        xtr_bot: st.xtr_bot,
        viscous: st.viscous,
        points: vec![],
        failed: vec![],
        flap_deg: 0.0,
        settings: Some(st.clone()),
        foil_hash: Some(prepared.geom_hash),
        manifest: Some(foiley_core::provenance::RunManifest::new(foiley_core::provenance::hash_json("foiley.settings2d.v1", st), prepared.geom_hash)),
        legacy: false,
        nodes: prepared.nodes,
        node_hash: prepared.node_hash,
    };
    match (st.polar_type, sweep) {
        (PolarType::FixedAlpha, Sweep::Re { .. }) | (PolarType::FlapSweep, Sweep::Flap { .. }) => {}
        (PolarType::FixedAlpha, _) => return Err(FoilError::Geometry("a type 4 polar (fixed alpha) needs a sweep of the Reynolds number".into())),
        (PolarType::FlapSweep, _) => return Err(FoilError::Geometry("a type 6 polar (fixed alpha) needs a sweep of the flap angle".into())),
        (_, Sweep::Re { .. } | Sweep::Flap { .. }) => return Err(FoilError::Geometry("this sweep kind needs a type 4 (Re) or type 6 (flap) polar".into())),
        _ => {}
    }
    let values = sweep.values();
    if values.is_empty() {
        return Ok((polar, vec![]));
    }
    let total = values.len();
    prog.stage(format!("{}: {} ({} points)", foil.name, polar.name, total));
    let done = std::sync::atomic::AtomicUsize::new(0);
    let tick = |prog: &Progress| {
        let d = done.fetch_add(1, std::sync::atomic::Ordering::Relaxed) + 1;
        prog.set(d as f64 / total as f64);
    };

    let mut details = Vec::new();
    match (st.polar_type, sweep) {
        (PolarType::FixedAlpha, Sweep::Re { .. }) => {
            // march Re from high (easy) to low
            let mut res: Vec<f64> = values.clone();
            res.sort_by(|a, b| b.total_cmp(a));
            let mut m = Marcher::new(prepared, st, res[0], true);
            for re in res {
                prog.check()?;
                m.re = re;
                m.xf.reinf1 = re;
                let mut r = 0.0;
                m.xf.mrcl(1.0, &mut r);
                m.xf.lvconv = false;
                match m.solve(st.alpha_fixed, prog) {
                    Some(p) => {
                        prog.count_ok();
                        if st.keep_details {
                            details.push(extract_detail(&m.xf, p));
                        }
                        polar.insert(p)
                    }
                    None => {
                        prog.count_failed();
                        prog.warn(format!("{}: Re={re:.0} did not converge", foil.name));
                        polar.failed.push(re);
                    }
                }
                tick(prog);
            }
        }
        (PolarType::FlapSweep, Sweep::Flap { .. }) => {
            // each flap angle is a different geometry: independent, parallel
            let results: Vec<Result<SweepValue, FoilError>> = values
                .par_iter()
                .map(|&d| {
                    crate::set_quiet(true);
                    prog.check()?;
                    let f = foil.with_flap(st.flap_hinge.0, st.flap_hinge.1, d)?;
                    let fp = PreparedFoil::new(&f, &st.paneling, st.wake_length)?;
                    let mut m = Marcher::new(&fp, st, st.re, true);
                    let mut r = None;
                    // march alpha from 0 to the fixed alpha for robustness
                    let n = (st.alpha_fixed.abs() / 2.0).ceil() as usize;
                    for k in 1..=n {
                        let _ = m.solve(st.alpha_fixed * k as f64 / n as f64 - st.alpha_fixed / n as f64, prog);
                    }
                    if let Some(mut p) = m.solve(st.alpha_fixed, prog) {
                        p.alpha = st.alpha_fixed;
                        let det = if st.keep_details { Some(extract_detail(&m.xf, p)) } else { None };
                        r = Some((p, det));
                    }
                    tick(prog);
                    Ok((d, r))
                })
                .collect();
            for r in results {
                let (d, res) = r?;
                match res {
                    Some((mut p, det)) => {
                        prog.count_ok();
                        p.flap = d;
                        if let Some(mut dd) = det {
                            dd.point = p;
                            details.push(dd);
                        }
                        polar.insert(p);
                    }
                    None => {
                        prog.count_failed();
                        polar.failed.push(d);
                    }
                }
            }
        }
        _ => {
            let lalfa = sweep.is_alpha();
            let chunks = march_order(&values, st.from_zero);
            let threads = rayon::current_num_threads();
            let pieces = if st.parallel && total >= 16 { (threads / 2).clamp(1, 8) } else { 1 };
            let jobs = if pieces > 1 { split_chunks(chunks, pieces) } else { chunks.into_iter().map(|c| (c, true)).collect() };
            let results: Vec<Result<Vec<SweepValue>, FoilError>> = jobs
                .par_iter()
                .map(|(chunk, _anchored)| {
                    crate::set_quiet(true);
                    let mut m = Marcher::new(prepared, st, st.re, lalfa);
                    let mut out = Vec::with_capacity(chunk.len());
                    for &v in chunk {
                        prog.check()?;
                        let r = m.solve(v, prog).map(|p| {
                            let d = if st.keep_details { Some(extract_detail(&m.xf, p)) } else { None };
                            (p, d)
                        });
                        match &r {
                            Some((p, _)) => {
                                prog.count_ok();
                                prog.debug(format!("{} {}: CL={:.4} CD={:.5} Cm={:.4}", foil.name, m.fmt(v), p.cl, p.cd, p.cm));
                            }
                            None => {
                                prog.count_failed();
                                prog.warn(format!("{} {}: not converged after recovery attempts (skipped)", foil.name, m.fmt(v)));
                            }
                        }
                        out.push((v, r));
                        tick(prog);
                    }
                    Ok(out)
                })
                .collect();
            for r in results {
                for (v, res) in r? {
                    match res {
                        Some((p, d)) => {
                            if p.cd >= st.min_cd || !st.viscous {
                                if let Some(d) = d {
                                    details.push(d);
                                }
                                polar.insert(p);
                            }
                        }
                        None => {
                            if !polar.failed.iter().any(|f| (f - v).abs() < 1e-9) {
                                polar.failed.push(v);
                            }
                        }
                    }
                }
            }
            // a point solved by two chunks may have failed in one: drop it from `failed`
            polar.failed.retain(|f| !polar.points.iter().any(|p| if lalfa { (p.alpha - f).abs() < 1e-6 } else { (p.cl - f).abs() < 1e-6 }));
            polar.failed.sort_by(|a, b| a.total_cmp(b));
        }
    }
    details.sort_by(|a, b| (a.point.alpha + a.point.flap).total_cmp(&(b.point.alpha + b.point.flap)));
    prog.set(1.0);
    if st.viscous && matches!(st.polar_type, PolarType::FixedLift | PolarType::RubberChord) {
        let held: Vec<String> = polar.points.iter().filter(|p| p.re >= 99.9 * st.re).map(|p| format!("{:.2}", p.alpha)).collect();
        if !held.is_empty() {
            prog.warn(format!("{} / {}: CL is too low for Re(CL) at alpha {}: Re is held at 100 times {:.0} there", foil.name, polar.name, held.join(", "), st.re));
        }
    }
    let nf = polar.failed.len();
    if nf > 0 {
        prog.warn(format!("{} / {}: {} of {} points did not converge", foil.name, polar.name, nf, total));
    }
    Ok((polar, details))
}

/// Solve a single operating point and return full distributions.
pub fn analyze_point(foil: &Foil, st: &AnalysisSettings, alpha_or_cl: f64, is_alpha: bool, prog: &Progress) -> Result<Option<PointDetail>, FoilError> {
    foil.validate()?;
    st.validate().map_err(FoilError::Geometry)?;
    crate::set_quiet(true);
    let prepared = PreparedFoil::new(foil, &st.paneling, st.wake_length)?;
    let mut m = Marcher::new(&prepared, st, st.re, is_alpha);
    prog.stage(format!("{}: solving {}", foil.name, m.fmt(alpha_or_cl)));
    // warm up from zero for high angles
    if is_alpha && alpha_or_cl.abs() > 6.0 && st.viscous {
        let n = (alpha_or_cl.abs() / 3.0).floor() as usize;
        for k in 1..=n {
            prog.check()?;
            let _ = m.solve(alpha_or_cl * k as f64 / (n + 1) as f64, prog);
            prog.set(k as f64 / (n + 1) as f64);
        }
    }
    let r = m.solve(alpha_or_cl, prog).map(|p| extract_detail(&m.xf, p));
    prog.set(1.0);
    Ok(r)
}

/// Solve a single operating point and return only the scalar [`FoilPoint`]
/// (avoids allocating Cp/BL surface distribution vectors; used by the optimiser).
pub fn analyze_point_summary(foil: &Foil, st: &AnalysisSettings, alpha_or_cl: f64, is_alpha: bool, prog: &Progress) -> Result<Option<FoilPoint>, FoilError> {
    foil.validate()?;
    st.validate().map_err(FoilError::Geometry)?;
    crate::set_quiet(true);
    let prepared = PreparedFoil::new(foil, &st.paneling, st.wake_length)?;
    let mut m = Marcher::new(&prepared, st, st.re, is_alpha);
    if is_alpha && alpha_or_cl.abs() > 6.0 && st.viscous {
        let n = (alpha_or_cl.abs() / 3.0).floor() as usize;
        for k in 1..=n {
            prog.check()?;
            let _ = m.solve(alpha_or_cl * k as f64 / (n + 1) as f64, prog);
        }
    }
    Ok(m.solve(alpha_or_cl, prog))
}

/// Solve several `(re, alpha_or_cl, is_alpha)` fixed-Reynolds operating points
/// on one foil, reusing the paneled geometry and inviscid influence matrix
/// across all points.
pub fn analyze_points(foil: &Foil, st: &AnalysisSettings, specs: &[(f64, f64, bool)], prog: &Progress) -> Result<Vec<Option<FoilPoint>>, FoilError> {
    analyze_points_impl(foil, st, specs, prog, false)
}

/// Like [`analyze_points`], stopping as soon as any operating point fails to
/// converge (used by the optimiser to reject infeasible candidates early).
pub fn analyze_points_early_exit(foil: &Foil, st: &AnalysisSettings, specs: &[(f64, f64, bool)], prog: &Progress) -> Result<Vec<Option<FoilPoint>>, FoilError> {
    analyze_points_impl(foil, st, specs, prog, true)
}

pub(crate) fn analyze_points_impl(foil: &Foil, st: &AnalysisSettings, specs: &[(f64, f64, bool)], prog: &Progress, early_exit: bool) -> Result<Vec<Option<FoilPoint>>, FoilError> {
    foil.validate()?;
    if specs.is_empty() {
        return Ok(Vec::new());
    }
    let mut fixed = AnalysisSettings { polar_type: PolarType::FixedSpeed, ..st.clone() };
    for &(re, val, _) in specs {
        if !val.is_finite() {
            return Err(FoilError::Geometry("operating point value must be finite".into()));
        }
        fixed.re = re;
        fixed.validate().map_err(FoilError::Geometry)?;
    }
    crate::set_quiet(true);
    let mut base_xf = setup_engine(foil, &fixed, specs[0].0)?;
    // Build the geometry-only inviscid panel matrix AND invariant surface DIJ once.
    let gg_ok = catch_unwind(AssertUnwindSafe(|| {
        base_xf.prepare_inviscid_surface();
    }))
    .is_ok();
    if !gg_ok {
        return Ok(vec![None; specs.len()]);
    }
    let mut out = Vec::with_capacity(specs.len());
    for &(re, v, is_alpha) in specs {
        prog.check()?;
        let mut m = Marcher::from(Fresh::Base(&base_xf), &fixed, re, is_alpha);
        // warm up from zero for high angles, matching analyze_point
        if is_alpha && v.abs() > 6.0 && fixed.viscous {
            let n = (v.abs() / 3.0).floor() as usize;
            for k in 1..=n {
                let _ = m.solve(v * k as f64 / (n + 1) as f64, prog);
            }
        }
        let pt = m.solve(v, prog);
        prog.check()?;
        let failed = pt.is_none();
        out.push(pt);
        if early_exit && failed {
            out.resize(specs.len(), None);
            break;
        }
    }
    Ok(out)
}

/// Inviscid helper used in tests and quick previews.
pub fn inviscid_cl(foil: &Foil, alpha_deg: f64) -> Option<f64> {
    let st = AnalysisSettings { viscous: false, ..Default::default() };
    let mut xf = setup_engine(foil, &st, 0.0).ok()?;
    let r = catch_unwind(AssertUnwindSafe(|| solve_point(&mut xf, true, alpha_deg * DTOR, 1))).ok()?;
    r.converged.then(|| polar_point(&xf).cl)
}
