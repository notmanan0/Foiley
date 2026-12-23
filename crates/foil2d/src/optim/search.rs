//! The search: MOPSO and the genetic algorithm.

use super::*;

pub(crate) struct Particle {
    pub(crate) pos: Vec<f64>,
    pub(crate) vel: Vec<f64>,
    /// personal bests (position, scores, violation)
    pub(crate) best: Vec<(Vec<f64>, Vec<f64>, f64)>,
    pub(crate) cand: Option<Candidate>,
}

impl Particle {
    pub(crate) fn random(rng: &mut Rng, base: &Foil, s: &OptimSettings, bounds: &[(f64, f64)], nbest: usize) -> Particle {
        let pos = random_feasible_genes(rng, base, s, bounds);
        let vel = bounds.iter().map(|&(lo, hi)| {
            let dv = (hi - lo) / 2.0;
            rng.range(-dv / 2.0, dv / 2.0)
        });
        let vel = vel.collect();
        Particle { best: vec![(pos.clone(), Vec::new(), f64::INFINITY); nbest], pos, vel, cand: None }
    }

    pub(crate) fn around(rng: &mut Rng, base: &Foil, s: &OptimSettings, bounds: &[(f64, f64)], center: &[f64], scale: f64, nbest: usize) -> Particle {
        let pos = local_feasible_genes(rng, base, s, bounds, center, scale);
        let vel = bounds
            .iter()
            .map(|&(lo, hi)| {
                let dv = (hi - lo) * 0.25 * scale;
                rng.range(-dv, dv)
            })
            .collect();
        Particle { best: vec![(pos.clone(), Vec::new(), f64::INFINITY); nbest], pos, vel, cand: None }
    }

    /// Constrained xflr5 `updateBest`: replace the first personal best that
    /// the current feasible position improves on (lower violation, or better in
    /// any objective once constraints are met).
    pub(crate) fn update_best(&mut self) {
        let Some(c) = &self.cand else { return };
        if !c.feasible {
            return;
        }
        for b in self.best.iter_mut() {
            let better = if b.1.is_empty() {
                true
            } else if c.violation > 0.0 || b.2 > 0.0 {
                c.violation < b.2
            } else {
                b.1.iter().zip(&c.scores).any(|(o, n)| o > n)
            };
            if better {
                b.0 = self.pos.clone();
                b.1 = c.scores.clone();
                b.2 = c.violation;
                return;
            }
        }
    }
}

/// Run the optimisation.  `on_iteration` is called after the initial
/// population (iteration 0) and after every iteration with a snapshot.
pub fn optimise(base: &Foil, s: &OptimSettings, prog: &Progress, on_iteration: &(dyn Fn(usize, &OptimResult) + Sync)) -> Result<OptimResult, FoilError> {
    base.validate()?;
    s.validate().map_err(FoilError::Geometry)?;
    s.analysis.validate().map_err(FoilError::Geometry)?;
    if s.dimension() == 0 {
        return Err(FoilError::Geometry("no design variables (bumps per side = 0 and no flap)".into()));
    }
    let multipoint = s.is_multipoint();
    let ops = if multipoint {
        if !s.analysis.viscous {
            return Err(FoilError::Geometry("operating-point drag optimisation requires viscous analysis".into()));
        }
        let ops = s.enabled_operating_points();
        if ops.is_empty() {
            return Err(FoilError::Geometry("no operating point is enabled".into()));
        }
        ops
    } else {
        Vec::new()
    };
    let single_specs = if multipoint {
        Vec::new()
    } else {
        let sp = s.enabled();
        if sp.is_empty() {
            return Err(FoilError::Geometry("no optimisation objective is enabled".into()));
        }
        if let Some(o) = sp.iter().find(|o| !s.analysis.viscous && matches!(o.objective, Objective::Cd | Objective::ClCd)) {
            return Err(FoilError::Geometry(format!("the objective {} needs a viscous analysis: an inviscid foil has no drag", o.objective.label())));
        }
        sp
    };

    let pop = s.population.max(2);
    let total = pop * (s.iterations + 1); // bounded by validate()
    let bounds = s.bounds();
    let mut rng = Rng::new(s.seed);
    let algo = s.algorithm.label();
    // Solve baseline and candidates in the exact same unit-chord frame so
    // dimensional or translated base foils produce consistent baseline drag
    // and `AtMostOriginal` caps.
    let (base_frame, _, _, _, _) = unit_chord_base(base)?;
    let base_max_t = base_frame.props().thickness;
    let base_spar_t = s.spar.map(|sp| base_frame.thickness_at(sp.x));
    let neutral_is_base = s.flap.is_none_or(|(lo, hi)| lo.min(hi) <= 0.0 && 0.0 <= lo.max(hi));

    if let (Some(sp), Some(t)) = (s.spar, base_spar_t) {
        if t + 1e-6 < sp.min_thickness {
            prog.warn(format!(
                "original foil '{}' is thinner ({:.2}%) than the spar minimum ({:.2}%) at x/c {:.2}",
                base.name,
                t * 100.0,
                sp.min_thickness * 100.0,
                sp.x
            ));
        }
    }

    // Evaluate baseline (original foil) first for multi-point mode so we know
    // original drag per row (required for `AtMostOriginal` and scaling).
    let (mut ctx, baseline, cached_base_evals) = if multipoint {
        prog.stage(format!("{algo}: evaluating original foil across {} operating points", ops.len()));
        prog.info(format!("{algo} multi-point optimisation of {}: {} variables, {} operating point(s), population {pop}, {} iterations", base.name, s.dimension(), ops.len(), s.iterations));
        if let (Some(sp), Some(t)) = (s.spar, base_spar_t) {
            prog.info(format!("spar constraint: t/c >= {:.2}% at x/c = {:.2} (original {:.2}%)", sp.min_thickness * 100.0, sp.x, t * 100.0));
        }
        let specs: Vec<(f64, f64, bool)> = ops.iter().map(|op| (op.re, op.cl, false)).collect();
        let base_pts = analyze_points(&base_frame, &s.analysis, &specs, prog)?;
        let op_evals: Vec<OpPointEval> = ops
            .iter()
            .enumerate()
            .zip(base_pts)
            .map(|((i, op), pt)| make_op_eval(i, op, pt))
            .collect();
        for (i, (op, ev)) in ops.iter().zip(&op_evals).enumerate() {
            let valid = ev.converged && ev.cd > 0.0 && ev.cd.is_finite() && (ev.cl - op.cl).abs() < 0.015;
            if !valid {
                let lbl = op.display_label(i);
                if matches!(op.goal, DragGoal::AtMostOriginal) {
                    return Err(FoilError::Geometry(format!(
                        "original foil '{}' did not converge at '{}' (Re {:.0}, CL {:.3}), which has a '<= original' drag goal",
                        base.name, lbl, op.re, op.cl
                    )));
                }
                prog.warn(format!("original foil '{}' did not converge at '{}' (Re {:.0}, CL {:.3})", base.name, lbl, op.re, op.cl));
            }
        }
        let base_cd: Vec<f64> = ops
            .iter()
            .zip(&op_evals)
            .map(|(op, ev)| {
                if ev.converged && ev.cd > 1e-6 && ev.cd.is_finite() {
                    ev.cd
                } else if let DragGoal::AtMost { cd } | DragGoal::Target { cd } = op.goal {
                    cd.max(1e-4)
                } else {
                    0.01
                }
            })
            .collect();
        let obj_rows: Vec<usize> = ops.iter().enumerate().filter(|(_, o)| !o.goal.is_cap()).map(|(i, _)| i).collect();
        let scales: Vec<f64> = if !obj_rows.is_empty() {
            let wsum: f64 = obj_rows.iter().map(|&i| ops[i].weight).sum::<f64>().max(1e-12);
            obj_rows.iter().map(|&i| base_cd[i] * wsum / ops[i].weight).collect()
        } else {
            vec![1.0]
        };
        let cap_weight: f64 = ops.iter().filter(|o| o.goal.is_cap()).map(|o| o.weight).sum::<f64>().max(1.0);
        let rep_i = obj_rows.first().copied().unwrap_or(0);
        let rep = &op_evals[rep_i];
        let baseline = BaselineEval {
            foil_name: base.name.clone(),
            cl: rep.cl,
            cd: rep.cd,
            cm: rep.cm,
            cpmin: rep.cpmin,
            converged: op_evals.iter().all(|e| e.converged),
            op_points: op_evals.clone(),
            spar_thickness: base_spar_t,
            max_thickness: base_max_t,
        };
        let ctx = Ctx {
            base,
            s,
            mode: EvalMode::Multi { ops, base_cd, obj_rows, scales, cap_weight },
            prog,
            done: AtomicUsize::new(0),
            total,
            cache: std::sync::Mutex::new(std::collections::HashMap::new()),
        };
        (ctx, Some(baseline), Some(op_evals))
    } else {
        prog.stage(format!("{algo}: evaluating initial population"));
        prog.info(format!("{algo} optimisation of {}: {} variables, {} objective(s), population {pop}, {} iterations", base.name, s.dimension(), single_specs.len(), s.iterations));
        let ctx = Ctx {
            base,
            s,
            mode: EvalMode::Single { scales: vec![1.0; single_specs.len()], specs: single_specs.clone() },
            prog,
            done: AtomicUsize::new(0),
            total,
            cache: std::sync::Mutex::new(std::collections::HashMap::new()),
        };
        (ctx, None, None)
    };

    // initial population: the base foil plus random designs (in multi-point mode,
    // half explore locally around the base foil so constrained runs improve promptly)
    let neutral = s.neutral_genes();
    let mut init = vec![neutral.clone()];
    let local_count = if multipoint { (pop - 1) / 2 } else { 0 };
    for k in 0..(pop - 1) {
        if k < local_count {
            init.push(local_feasible_genes(&mut rng, base, s, &bounds, &neutral, 0.35));
        } else {
            init.push(random_feasible_genes(&mut rng, base, s, &bounds));
        }
    }
    let cands = if let (Some(base_evals), true) = (cached_base_evals, neutral_is_base) {
        // Reuse the already-solved unit-chord baseline operating points for
        // cands[0] when neutral_genes() reproduces base_frame (saves 1 candidate
        // evaluation and guarantees exact agreement with AtMostOriginal).
        let c0 = match apply_genes(base, s, &init[0]) {
            Ok(foil) => {
                let spar_ok = s.spar.is_none_or(|sp| base_spar_t.unwrap_or(0.0) + 1e-6 >= sp.min_thickness);
                if spar_ok {
                    ctx.score_multi_evals(init[0].clone(), foil, base_spar_t, base_evals)
                } else {
                    ctx.infeasible(init[0].clone(), foil, base_spar_t, base_evals)
                }
            }
            Err(_) => ctx.infeasible(init[0].clone(), base_frame.clone(), base_spar_t, base_evals),
        };
        ctx.record_eval(&c0)?;
        let mut rest = ctx.evaluate_all(init[1..].to_vec())?;
        let mut all = Vec::with_capacity(pop);
        all.push(c0);
        all.append(&mut rest);
        all
    } else {
        ctx.evaluate_all(init.clone())?
    };

    // Single-point normalisation scales and baseline from cands[0] (or unit-chord base foil).
    let baseline = if let Some(b) = baseline {
        b
    } else {
        let c0 = &cands[0];
        if let EvalMode::Single { specs, scales } = &mut ctx.mode {
            *scales = specs
                .iter()
                .enumerate()
                .map(|(j, o)| {
                    let v = if c0.feasible { c0.objectives[j].abs() } else { 0.0 };
                    match o.goal {
                        Goal::Target { value, tolerance } => v.max(value.abs()).max(tolerance.abs()).max(1e-6),
                        _ => if v > 1e-6 { v } else { 1.0 },
                    }
                })
                .collect();
        }
        if !c0.feasible {
            prog.warn(format!("the base foil did not converge at alpha = {}", s.alpha));
        }
        if neutral_is_base && c0.feasible {
            BaselineEval {
                foil_name: base.name.clone(),
                cl: c0.cl,
                cd: c0.cd,
                cm: c0.cm,
                cpmin: c0.cpmin,
                converged: true,
                op_points: Vec::new(),
                spar_thickness: base_spar_t,
                max_thickness: base_max_t,
            }
        } else {
            let pt = analyze_point(&base_frame, &s.analysis, s.alpha, true, &Progress::none()).ok().flatten().map(|d| d.point);
            match pt {
                Some(p) => BaselineEval {
                    foil_name: base.name.clone(),
                    cl: p.cl,
                    cd: p.cd,
                    cm: p.cm,
                    cpmin: p.cpmin,
                    converged: true,
                    op_points: Vec::new(),
                    spar_thickness: base_spar_t,
                    max_thickness: base_max_t,
                },
                None => BaselineEval {
                    foil_name: base.name.clone(),
                    spar_thickness: base_spar_t,
                    max_thickness: base_max_t,
                    ..Default::default()
                },
            }
        }
    };

    let mut result = OptimResult { baseline: Some(baseline), ..Default::default() };
    let mut archive: Vec<Candidate> = Vec::new();
    // Track the best constraint-satisfying compromise independently of archive
    // crowding so crowding trim can never discard it and infeasible/cap-violating
    // candidates are never delivered as `result.best` or `result.pareto`.
    let mut best_feasible: Option<Candidate> = None;
    let update_best = |best_feasible: &mut Option<Candidate>, c: &Candidate, ctx: &Ctx| {
        if c.constraints_met() && best_feasible.as_ref().is_none_or(|b| ctx.scalar(c) < ctx.scalar(b)) {
            *best_feasible = Some(c.clone());
        }
    };
    for c in &cands {
        archive_insert(&mut archive, c);
        update_best(&mut best_feasible, c, &ctx);
    }
    archive_trim(&mut archive, s.archive_size);

    let report = |it: usize, archive: &[Candidate], best_feasible: Option<&Candidate>, result: &mut OptimResult, ctx: &Ctx| -> bool {
        let delivered_pareto: Vec<Candidate> = archive.iter().filter(|a| a.constraints_met()).cloned().collect();
        result.best = best_feasible.cloned();
        result.pareto = delivered_pareto;
        result.evaluations = ctx.done.load(Ordering::Relaxed);
        let v = ctx.history_metric(result.best.as_ref());
        result.history.push((it, v));
        match &ctx.mode {
            EvalMode::Single { specs, .. } => {
                ctx.prog.stage(format!("{algo} iteration {it}/{} - best {} {}", s.iterations, specs[0].objective.label(), fmt_val(v)));
            }
            EvalMode::Multi { .. } => {
                let status = match &result.best {
                    Some(_) => format!("weighted CD {:.3}x orig", v),
                    None if archive.iter().any(|a| a.feasible) => "seeking feasible drag caps".into(),
                    None => "no converged design".into(),
                };
                ctx.prog.stage(format!("{algo} iteration {it}/{} - {status}", s.iterations));
            }
        }
        on_iteration(it, result);
        best_feasible.is_some_and(|b| ctx.satisfied(b)) || result.pareto.iter().any(|a| ctx.satisfied(a))
    };

    let mut done = report(0, &archive, best_feasible.as_ref(), &mut result, &ctx);

    match s.algorithm {
        Algorithm::Mopso => {
            let nbest = ctx.score_dim().clamp(1, 3);
            let mut swarm: Vec<Particle> = init
                .into_iter()
                .zip(cands)
                .map(|(g, c)| {
                    let mut p = Particle::random(&mut rng, base, s, &bounds, nbest);
                    p.pos = g;
                    p.best = vec![(p.pos.clone(), Vec::new(), f64::INFINITY); nbest];
                    p.cand = Some(c);
                    p.update_best();
                    p
                })
                .collect();
            let mut it = 1;
            while it <= s.iterations && !done {
                prog.check()?;
                // move (serial: all random draws happen here)
                for p in swarm.iter_mut() {
                    let feasible = p.cand.as_ref().map(|c| c.feasible).unwrap_or(false);
                    let in_front = p.cand.as_ref().map(|c| archive.iter().any(|a| a.genes == c.genes)).unwrap_or(false);
                    let regen = (rng.f64() < s.regen_probability && !in_front) || !feasible || archive.is_empty();
                    if regen {
                        let np = if multipoint && !archive.is_empty() && rng.f64() < 0.6 {
                            let anchor = &archive[rng.below(archive.len())].genes;
                            Particle::around(&mut rng, base, s, &bounds, anchor, 0.30, nbest)
                        } else {
                            Particle::random(&mut rng, base, s, &bounds, nbest)
                        };
                        p.pos = np.pos;
                        p.vel = np.vel;
                        p.best = np.best;
                        continue;
                    }
                    let gbest = &archive[rng.below(archive.len())].genes;
                    let valid: Vec<usize> = (0..p.best.len()).filter(|&i| !p.best[i].1.is_empty()).collect();
                    let pbest = if valid.is_empty() { p.pos.clone() } else { p.best[valid[rng.below(valid.len())]].0.clone() };
                    for j in 0..p.pos.len() {
                        let (r1, r2) = (rng.f64(), rng.f64());
                        let mut v = s.inertia * p.vel[j] + s.cognitive * r1 * (pbest[j] - p.pos[j]) + s.social * r2 * (gbest[j] - p.pos[j]);
                        let np = p.pos[j] + v;
                        if np < bounds[j].0 || np > bounds[j].1 {
                            v = -v;
                        }
                        p.vel[j] = v;
                        p.pos[j] += v;
                    }
                    clamp_genes(&mut p.pos, &bounds);
                }
                // evaluate (parallel)
                let cands = ctx.evaluate_all(swarm.iter().map(|p| p.pos.clone()).collect())?;
                for (p, c) in swarm.iter_mut().zip(cands) {
                    update_best(&mut best_feasible, &c, &ctx);
                    p.cand = Some(c);
                    p.update_best();
                    archive_insert(&mut archive, p.cand.as_ref().unwrap());
                }
                archive_trim(&mut archive, s.archive_size);
                done = report(it, &archive, best_feasible.as_ref(), &mut result, &ctx);
                it += 1;
            }
        }
        Algorithm::Genetic => {
            let mut popn: Vec<Candidate> = cands;
            let mut elite: Candidate = popn.iter().min_by(|a, b| ctx.compare_candidate(a, b)).cloned().unwrap();
            let mut it = 1;
            while it <= s.iterations && !done {
                prog.check()?;
                // Feasibility-first rank-based selection: constraint-satisfying
                // designs always rank ahead of cap violators without a large
                // penalty swamping selection pressure among feasible candidates.
                let mut feas_idx: Vec<usize> = (0..popn.len()).filter(|&i| popn[i].feasible).collect();
                feas_idx.sort_by(|&a, &b| ctx.compare_candidate(&popn[a], &popn[b]));
                let m = feas_idx.len();
                let mut w = vec![0.0; popn.len()];
                for (rank, &idx) in feas_idx.iter().enumerate() {
                    w[idx] = (m - rank) as f64;
                }
                let wsum: f64 = w.iter().sum();
                let mut genes: Vec<Vec<f64>> = (0..pop)
                    .map(|_| {
                        if wsum <= 0.0 {
                            return random_feasible_genes(&mut rng, base, s, &bounds);
                        }
                        let mut r = rng.f64() * wsum;
                        for (i, wi) in w.iter().enumerate() {
                            r -= wi;
                            if r <= 0.0 && *wi > 0.0 {
                                return popn[i].genes.clone();
                            }
                        }
                        popn[w.iter().rposition(|&x| x > 0.0).unwrap_or(0)].genes.clone()
                    })
                    .collect();
                // blend crossover on random pairs
                let alpha = 0.5;
                let mut order: Vec<usize> = (0..pop).collect();
                for i in (1..pop).rev() {
                    order.swap(i, rng.below(i + 1));
                }
                for pair in order.chunks(2) {
                    if pair.len() < 2 || rng.f64() >= s.crossover {
                        continue;
                    }
                    let (a, b) = (genes[pair[0]].clone(), genes[pair[1]].clone());
                    for child in pair {
                        let g = &mut genes[*child];
                        for j in 0..g.len() {
                            let f = rng.range(-alpha, 1.0 + alpha);
                            g[j] = f * a[j] + (1.0 - f) * b[j];
                        }
                    }
                }
                // Gaussian mutation
                for g in genes.iter_mut() {
                    for j in 0..g.len() {
                        if rng.f64() < s.mutation_probability {
                            let half = 0.5 * (bounds[j].1 - bounds[j].0);
                            g[j] += rng.normal() * s.mutation_sigma * half;
                        }
                    }
                    clamp_genes(g, &bounds);
                }
                popn = ctx.evaluate_all(genes)?;
                // elitism: the best design so far (feasibility-first) replaces the worst child
                let (iw, _) = popn.iter().enumerate().max_by(|a, b| ctx.compare_candidate(a.1, b.1)).unwrap();
                let (ib, cb) = popn.iter().enumerate().min_by(|a, b| ctx.compare_candidate(a.1, b.1)).unwrap();
                if ctx.compare_candidate(cb, &elite) == std::cmp::Ordering::Less {
                    elite = popn[ib].clone();
                } else {
                    popn[iw] = elite.clone();
                }
                for c in &popn {
                    archive_insert(&mut archive, c);
                    update_best(&mut best_feasible, c, &ctx);
                }
                archive_trim(&mut archive, s.archive_size);
                done = report(it, &archive, best_feasible.as_ref(), &mut result, &ctx);
                it += 1;
            }
        }
    }
    prog.set(1.0);
    if let Some(b) = &result.best {
        match &ctx.mode {
            EvalMode::Single { specs, .. } => {
                let parts: Vec<String> = specs.iter().zip(&b.objectives).map(|(o, v)| format!("{} {}", o.objective.label(), fmt_val(*v))).collect();
                prog.info(format!("{algo} finished after {} evaluations: {}", result.evaluations, parts.join(", ")));
            }
            EvalMode::Multi { .. } => {
                let parts: Vec<String> = b.op_points.iter().map(|e| format!("{} CD {:.5}", e.label, e.cd)).collect();
                prog.info(format!("{algo} finished after {} evaluations: {}", result.evaluations, parts.join(", ")));
            }
        }
    } else if multipoint {
        prog.warn(format!("{algo} finished without any design satisfying all constraints"));
    } else {
        prog.warn(format!("{algo} finished without any converged design"));
    }
    Ok(result)
}

pub(crate) fn fmt_val(v: f64) -> String {
    if !v.is_finite() {
        "-".into()
    } else if v.abs() >= 10.0 {
        format!("{v:.1}")
    } else {
        format!("{v:.4}")
    }
}
