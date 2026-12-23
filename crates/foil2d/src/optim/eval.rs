//! Candidate evaluation (single and multipoint, with constraints) and the
//! Pareto archive.

use super::*;

/// One evaluated design.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Candidate {
    pub genes: Vec<f64>,
    pub foil: Foil,
    pub cl: f64,
    pub cd: f64,
    pub cm: f64,
    pub cpmin: f64,
    /// Value of each enabled objective (same order as the enabled specs, or
    /// the objective rows in multi-point mode).
    pub objectives: Vec<f64>,
    /// Per enabled objective, the score being minimised (-value for
    /// maximise, distance outside the tolerance band for targets).
    pub scores: Vec<f64>,
    /// Converged analysis on a valid geometry satisfying geometric constraints.
    pub feasible: bool,
    /// Per-row evaluation in multi-point mode (empty in single-point mode).
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub op_points: Vec<OpPointEval>,
    /// Thickness-to-chord ratio at `spar.x` when a spar constraint is active.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub spar_thickness: Option<f64>,
    /// Total normalised drag-cap constraint violation (0.0 when all caps met).
    #[serde(default)]
    pub violation: f64,
}

impl Candidate {
    /// True when the candidate converged, met geometric constraints and
    /// satisfied every drag cap (`<= original`, `<= max CD`).
    pub fn constraints_met(&self) -> bool {
        self.feasible && self.violation == 0.0 && self.violation.is_finite()
    }

    /// Constrained dominance (Deb): feasible with zero violation beats any
    /// violation; smaller violation beats larger; equal zero violation uses
    /// standard Pareto dominance on `scores`.
    pub(crate) fn dominates(&self, b: &Candidate) -> bool {
        if !self.feasible {
            return false;
        }
        if !b.feasible {
            return true;
        }
        if self.violation > 0.0 || b.violation > 0.0 {
            return self.violation < b.violation;
        }
        let mut better = false;
        for (x, y) in self.scores.iter().zip(&b.scores) {
            if x > y {
                return false;
            }
            if x < y {
                better = true;
            }
        }
        better
    }
}

#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct OptimResult {
    /// Best compromise: lowest scalarised score (the only objective when
    /// a single one is enabled).
    pub best: Option<Candidate>,
    /// Non-dominated archive.
    pub pareto: Vec<Candidate>,
    /// (iteration, metric of `best`), iteration 0 = initial population.
    /// Single-point: first enabled objective value; multi-point: weighted CD
    /// ratio relative to original (1.0 = original, < 1.0 = lower drag).
    pub history: Vec<(usize, f64)>,
    pub evaluations: usize,
    /// Evaluation of the original (base) foil for original-vs-candidate comparison.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub baseline: Option<BaselineEval>,
}

// ---------------------------------------------------------------- evaluation

pub(crate) enum EvalMode {
    Single {
        specs: Vec<ObjectiveSpec>,
        scales: Vec<f64>,
    },
    Multi {
        ops: Vec<OperatingPoint>,
        base_cd: Vec<f64>,
        /// Indices into `ops` that form Pareto score dimensions (`Minimise`/`Target`).
        /// When empty (all rows are drag caps), all rows collapse into one weighted CD ratio.
        obj_rows: Vec<usize>,
        /// Normalised scale per score dimension so `sum(score / scale)` is O(1).
        scales: Vec<f64>,
        /// Sum of cap weights (for normalising drag-cap violations).
        cap_weight: f64,
    },
}

pub(crate) struct Ctx<'a> {
    pub(crate) base: &'a Foil,
    pub(crate) s: &'a OptimSettings,
    pub(crate) mode: EvalMode,
    pub(crate) prog: &'a Progress,
    pub(crate) done: AtomicUsize,
    pub(crate) total: usize,
    /// Exact bit-level gene memoization cache (avoids re-solving duplicate GA/MOPSO candidates).
    pub(crate) cache: std::sync::Mutex<std::collections::HashMap<Vec<u64>, Candidate>>,
}

impl Ctx<'_> {
    pub(crate) fn score_dim(&self) -> usize {
        match &self.mode {
            EvalMode::Single { specs, .. } => specs.len(),
            EvalMode::Multi { scales, .. } => scales.len(),
        }
    }

    pub(crate) fn infeasible(&self, genes: Vec<f64>, foil: Foil, spar_thickness: Option<f64>, op_points: Vec<OpPointEval>) -> Candidate {
        let k = self.score_dim();
        Candidate {
            genes,
            foil,
            cl: 0.0,
            cd: 0.0,
            cm: 0.0,
            cpmin: 0.0,
            objectives: vec![f64::NAN; k],
            scores: vec![LARGE; k],
            feasible: false,
            op_points,
            spar_thickness,
            violation: LARGE,
        }
    }

    pub(crate) fn evaluate(&self, genes: Vec<f64>) -> Result<Candidate, FoilError> {
        crate::set_quiet(true);
        self.prog.check()?;
        let key: Vec<u64> = genes.iter().map(|v| v.to_bits()).collect();
        if let Some(hit) = self.cache.lock().unwrap().get(&key).cloned() {
            self.record_eval(&hit)?;
            return Ok(hit);
        }
        let c = self.evaluate_inner(genes)?;
        self.cache.lock().unwrap().insert(key, c.clone());
        self.record_eval(&c)?;
        Ok(c)
    }

    pub(crate) fn record_eval(&self, c: &Candidate) -> Result<(), FoilError> {
        if c.feasible {
            self.prog.count_ok();
        } else {
            self.prog.count_failed();
        }
        let d = self.done.fetch_add(1, Ordering::Relaxed) + 1;
        self.prog.set(d as f64 / self.total.max(1) as f64);
        self.prog.check()?;
        Ok(())
    }

    pub(crate) fn score_multi_evals(&self, genes: Vec<f64>, foil: Foil, spar_thickness: Option<f64>, op_points: Vec<OpPointEval>) -> Candidate {
        let EvalMode::Multi { ops, base_cd, obj_rows, .. } = &self.mode else {
            unreachable!();
        };
        let all_ok = op_points.len() == ops.len()
            && op_points.iter().zip(ops).all(|(ev, op)| {
                ev.converged
                    && ev.cd > 0.0
                    && [ev.alpha, ev.cl, ev.cd, ev.cm, ev.cpmin].iter().all(|v| v.is_finite())
                    && (ev.cl - op.cl).abs() < 0.015
                    && ev.alpha.abs() < 30.0
            });
        if !all_ok {
            return self.infeasible(genes, foil, spar_thickness, op_points);
        }
        let mut violation = 0.0;
        let mut any_cap_violated = false;
        for (i, (ev, op)) in op_points.iter().zip(ops).enumerate() {
            let limit = match op.goal {
                DragGoal::AtMostOriginal => Some(base_cd[i]),
                DragGoal::AtMost { cd } => Some(cd),
                _ => None,
            };
            if let Some(lim) = limit {
                if ev.cd > lim + 1e-9 {
                    any_cap_violated = true;
                    let rel = (ev.cd - lim) / lim.max(1e-6);
                    // Keep violation strictly positive even for tiny positive weights.
                    let weighted = (op.weight * rel).max(rel * 1e-12);
                    violation += if weighted > 0.0 && weighted.is_finite() { weighted } else { rel.max(f64::MIN_POSITIVE) };
                }
            }
        }
        if any_cap_violated && (violation <= 0.0 || !violation.is_finite()) {
            violation = f64::MIN_POSITIVE;
        }
        let (objectives, scores) = if !obj_rows.is_empty() {
            let mut objs = Vec::with_capacity(obj_rows.len());
            let mut scs = Vec::with_capacity(obj_rows.len());
            for &i in obj_rows {
                let ev = &op_points[i];
                objs.push(ev.cd);
                scs.push(match ops[i].goal {
                    DragGoal::Minimise => ev.cd,
                    DragGoal::Target { cd } => (ev.cd - cd).abs(),
                    _ => ev.cd,
                });
            }
            (objs, scs)
        } else {
            let wsum: f64 = ops.iter().map(|o| o.weight).sum::<f64>().max(1e-12);
            let ratio: f64 = op_points.iter().enumerate().map(|(i, ev)| ops[i].weight * ev.cd / base_cd[i].max(1e-6)).sum::<f64>() / wsum;
            (vec![ratio], vec![ratio])
        };
        let rep_i = obj_rows.first().copied().unwrap_or(0);
        let rep = &op_points[rep_i];
        Candidate {
            genes,
            foil,
            cl: rep.cl,
            cd: rep.cd,
            cm: rep.cm,
            cpmin: rep.cpmin,
            objectives,
            scores,
            feasible: true,
            op_points,
            spar_thickness,
            violation,
        }
    }

    pub(crate) fn evaluate_inner(&self, genes: Vec<f64>) -> Result<Candidate, FoilError> {
        let foil = match apply_genes(self.base, self.s, &genes) {
            Ok(f) => f,
            Err(FoilError::Cancelled) => return Err(FoilError::Cancelled),
            Err(_) => return Ok(self.infeasible(genes, self.base.clone(), None, Vec::new())),
        };
        let spar_thickness = self.s.spar.map(|sp| foil.thickness_at(sp.x));
        if let (Some(sp), Some(t)) = (self.s.spar, spar_thickness) {
            if t + 1e-6 < sp.min_thickness {
                return Ok(self.infeasible(genes, foil, spar_thickness, Vec::new()));
            }
        }
        match &self.mode {
            EvalMode::Single { specs, .. } => {
                let cancel_view = self.prog.sub(0.0, 0.0);
                let pt = match crate::analysis::analyze_point_summary(&foil, &self.s.analysis, self.s.alpha, true, &cancel_view) {
                    Ok(Some(p)) => p,
                    Ok(None) => return Ok(self.infeasible(genes, foil, spar_thickness, Vec::new())),
                    Err(FoilError::Cancelled) => return Err(FoilError::Cancelled),
                    Err(_) => return Ok(self.infeasible(genes, foil, spar_thickness, Vec::new())),
                };
                let vals: Vec<f64> = specs.iter().map(|o| o.objective.value(pt.cl, pt.cd, pt.cm, pt.cpmin)).collect();
                let ok = (pt.cd > 0.0 || !self.s.analysis.viscous) && [pt.cl, pt.cd, pt.cm, pt.cpmin].iter().all(|v| v.is_finite()) && vals.iter().all(|v| v.is_finite());
                if !ok {
                    return Ok(self.infeasible(genes, foil, spar_thickness, Vec::new()));
                }
                let scores = specs.iter().zip(&vals).map(|(o, &v)| o.goal.score(v)).collect();
                Ok(Candidate {
                    genes,
                    foil,
                    cl: pt.cl,
                    cd: pt.cd,
                    cm: pt.cm,
                    cpmin: pt.cpmin,
                    objectives: vals,
                    scores,
                    feasible: true,
                    op_points: Vec::new(),
                    spar_thickness,
                    violation: 0.0,
                })
            }
            EvalMode::Multi { ops, .. } => {
                let specs: Vec<(f64, f64, bool)> = ops.iter().map(|op| (op.re, op.cl, false)).collect();
                // Zero-span sub-view shares only cancellation with the optimiser progress handle.
                let cancel_view = self.prog.sub(0.0, 0.0);
                let pts = match crate::analysis::analyze_points_early_exit(&foil, &self.s.analysis, &specs, &cancel_view) {
                    Ok(v) => v,
                    Err(FoilError::Cancelled) => return Err(FoilError::Cancelled),
                    Err(_) => return Ok(self.infeasible(genes, foil, spar_thickness, Vec::new())),
                };
                let op_points: Vec<OpPointEval> = ops
                    .iter()
                    .enumerate()
                    .zip(pts)
                    .map(|((i, op), pt)| make_op_eval(i, op, pt))
                    .collect();
                Ok(self.score_multi_evals(genes, foil, spar_thickness, op_points))
            }
        }
    }

    pub(crate) fn evaluate_all(&self, genes: Vec<Vec<f64>>) -> Result<Vec<Candidate>, FoilError> {
        genes.into_par_iter().map(|g| self.evaluate(g)).collect()
    }

    /// Scalarised score (lower is better) among feasible candidates.
    pub(crate) fn scalar(&self, c: &Candidate) -> f64 {
        if !c.feasible {
            return LARGE;
        }
        match &self.mode {
            EvalMode::Single { scales, .. } => c.scores.iter().zip(scales).map(|(s, k)| s / k).sum(),
            EvalMode::Multi { scales, cap_weight, .. } => {
                let obj: f64 = c.scores.iter().zip(scales).map(|(s, k)| s / k).sum();
                if !c.constraints_met() {
                    1.0e4 + 1.0e3 * (c.violation / cap_weight.max(1e-12)) + obj
                } else {
                    obj
                }
            }
        }
    }

    /// Strict feasibility-first ordering (smaller is better):
    /// constraint-satisfying < cap-violating (by smaller violation) < infeasible.
    pub(crate) fn compare_candidate(&self, a: &Candidate, b: &Candidate) -> std::cmp::Ordering {
        match (a.feasible, b.feasible) {
            (true, false) => return std::cmp::Ordering::Less,
            (false, true) => return std::cmp::Ordering::Greater,
            (false, false) => return std::cmp::Ordering::Equal,
            (true, true) => {}
        }
        match (a.constraints_met(), b.constraints_met()) {
            (true, false) => std::cmp::Ordering::Less,
            (false, true) => std::cmp::Ordering::Greater,
            (false, false) => a.violation.total_cmp(&b.violation),
            (true, true) => self.scalar(a).total_cmp(&self.scalar(b)),
        }
    }

    /// Metric recorded in `OptimResult::history` for `best`.
    pub(crate) fn history_metric(&self, best: Option<&Candidate>) -> f64 {
        let Some(b) = best else { return f64::NAN };
        if !b.constraints_met() {
            return f64::NAN;
        }
        match &self.mode {
            EvalMode::Single { .. } => b.objectives.first().copied().unwrap_or(f64::NAN),
            EvalMode::Multi { scales, .. } => b.scores.iter().zip(scales).map(|(s, k)| s / k).sum(),
        }
    }

    /// All enabled objectives satisfied (only possible with target goals).
    pub(crate) fn satisfied(&self, c: &Candidate) -> bool {
        if !c.constraints_met() {
            return false;
        }
        match &self.mode {
            EvalMode::Single { specs, .. } => specs.iter().zip(&c.scores).all(|(o, &sc)| matches!(o.goal, Goal::Target { .. }) && sc == 0.0),
            EvalMode::Multi { ops, .. } => !ops.is_empty() && ops.iter().all(|o| matches!(o.goal, DragGoal::Target { .. })) && c.scores.iter().all(|&sc| sc <= 1e-5),
        }
    }
}

pub(crate) fn make_op_eval(index: usize, op: &OperatingPoint, pt: Option<crate::polar::FoilPoint>) -> OpPointEval {
    let label = op.display_label(index);
    match pt {
        Some(p) => OpPointEval {
            label,
            re: op.re,
            target_cl: op.cl,
            goal: op.goal,
            weight: op.weight,
            converged: true,
            alpha: p.alpha,
            cl: p.cl,
            cd: p.cd,
            cm: p.cm,
            cpmin: p.cpmin,
            xtr_top: p.xtr_top,
            xtr_bot: p.xtr_bot,
        },
        None => OpPointEval {
            label,
            re: op.re,
            target_cl: op.cl,
            goal: op.goal,
            weight: op.weight,
            converged: false,
            alpha: f64::NAN,
            cl: f64::NAN,
            cd: f64::NAN,
            cm: f64::NAN,
            cpmin: f64::NAN,
            xtr_top: f64::NAN,
            xtr_bot: f64::NAN,
        },
    }
}

/// Insert a candidate into a non-dominated archive.
pub(crate) fn archive_insert(archive: &mut Vec<Candidate>, c: &Candidate) -> bool {
    if !c.feasible {
        return false;
    }
    if archive.iter().any(|a| a.dominates(c) || (a.violation == c.violation && a.scores == c.scores)) {
        return false;
    }
    archive.retain(|a| !c.dominates(a));
    archive.push(c.clone());
    true
}

/// Trim the archive to `max` members, removing the most crowded ones
/// (smallest distance to a neighbour in normalised score space).
pub(crate) fn archive_trim(archive: &mut Vec<Candidate>, max: usize) {
    let max = max.max(1);
    while archive.len() > max {
        let k = archive[0].scores.len();
        let mut lo = vec![f64::MAX; k];
        let mut hi = vec![f64::MIN; k];
        for a in archive.iter() {
            for j in 0..k {
                lo[j] = lo[j].min(a.scores[j]);
                hi[j] = hi[j].max(a.scores[j]);
            }
        }
        let norm = |a: &Candidate, b: &Candidate| -> f64 {
            (0..k).map(|j| ((a.scores[j] - b.scores[j]) / (hi[j] - lo[j]).max(1e-12)).powi(2)).sum::<f64>()
        };
        let mut worst = 0;
        let mut dmin = f64::MAX;
        for i in 0..archive.len() {
            // keep the extremes of each objective
            if (0..k).any(|j| archive[i].scores[j] == lo[j]) {
                continue;
            }
            let d = (0..archive.len()).filter(|&o| o != i).map(|o| norm(&archive[i], &archive[o])).fold(f64::MAX, f64::min);
            if d < dmin {
                dmin = d;
                worst = i;
            }
        }
        if dmin == f64::MAX {
            worst = archive.len() - 1;
        }
        archive.remove(worst);
    }
}
