use super::context::{make_system_at, mesh_options, system_mach, wind_dir, wind_normal, Ctx};
use super::results::{PlaneOpp, PlanePolar, RawLoads};
use super::types::{ControlTarget, PlanePolarDef, PolarKind, G};
use crate::evaluator::Evaluator;
use crate::foildb::{Envelope, FoilDb};
use crate::geom::Plane;
use crate::mesh::{build, Mesh, MeshOptions};
use crate::stability::{self, StabilityResult};
use crate::PlaneError;
use foiley_core::linalg::Diagnostics;
use foiley_core::{Progress, Vec3};
use std::collections::HashMap;

/// "viscous drag clamped to the 2D polar envelope on N strip(s): a in Re,
/// b in CL, c in both", or None when nothing was clamped.
pub fn envelope_warning(counts: &[usize; 5], what: &str) -> Option<String> {
    let n: usize = counts[1..4].iter().sum();
    if n == 0 {
        return None;
    }
    let parts: Vec<String> = [(1, "in Re"), (2, "in CL"), (3, "in both")].iter().filter(|(k, _)| counts[*k] > 0).map(|(k, l)| format!("{} {l}", counts[*k])).collect();
    Some(format!("viscous drag clamped to the 2D polar envelope on {n} {what}(s): {}", parts.join(", ")))
}

/// With `strict_envelope`, why a point fails (any clamped or polar-less strip).
pub fn envelope_failure(def: &PlanePolarDef, o: &PlaneOpp) -> Option<String> {
    if !(def.strict_envelope || def.kind == PolarKind::TrimmedGlide) || !def.viscous {
        return None;
    }
    let mut counts = [0usize; 5];
    for s in &o.strips {
        counts[(s.envelope as usize).min(4)] += 1;
    }
    let bad: usize = counts[1..].iter().sum();
    let flap = o.strips.iter().filter(|s| s.flap_clamped).count();
    if bad == 0 && flap == 0 {
        return None;
    }
    let mut parts: Vec<String> = Envelope::KINDS[1..].iter().filter(|e| counts[**e as usize] > 0).map(|e| format!("{} {}", counts[*e as usize], e.label())).collect();
    if flap > 0 {
        parts.push(format!("{flap} without a polar family at their flap angle"));
    }
    Some(format!("strict envelope: {} strip(s) outside the 2D polars ({})", o.strips.iter().filter(|s| s.envelope != 0 || s.flap_clamped).count(), parts.join(", ")))
}

/// Run the stability analysis for a point, recording a failure on the point
/// (`stability_error` plus a warning) instead of dropping it.  Only a
/// cancellation propagates.
fn attach_stability(opp: &mut PlaneOpp, res: Result<StabilityResult, PlaneError>) -> Result<(), PlaneError> {
    match res {
        Ok(s) => opp.stability = Some(s),
        Err(PlaneError::Cancelled) => return Err(PlaneError::Cancelled),
        Err(e) => {
            let msg = format!("stability analysis failed: {e}");
            opp.warnings.push(msg.clone());
            opp.stability_error = Some(msg);
        }
    }
    Ok(())
}

/// Stability needs a mass; say so on the point when it is missing.
fn stability_needs_mass(opp: &mut PlaneOpp) {
    let msg = "stability derivatives not computed: the plane has no mass (set masses or an inertia override)".to_string();
    opp.warnings.push(msg.clone());
    opp.stability_error = Some(msg);
}

/// Why an operating point is not reportable, if any coefficient is not finite.
pub fn nonfinite_reason(o: &PlaneOpp) -> Option<String> {
    let vals = [("alpha", o.alpha), ("V", o.velocity), ("CL", o.cl), ("CD", o.cd), ("CY", o.cy.unwrap_or(0.0)), ("Cm", o.cm), ("Cl", o.cr.unwrap_or(0.0)), ("Cn", o.cn.unwrap_or(0.0)), ("lift", o.lift), ("drag", o.drag)];
    let bad: Vec<&str> = vals.iter().filter(|(_, v)| !v.is_finite()).map(|(n, _)| *n).collect();
    if bad.is_empty() {
        None
    } else {
        Some(format!("non-finite {}", bad.join(", ")))
    }
}

/// Tolerance on |resultant - weight| / weight for the T3 speed balance.
pub const GLIDE_TOL: f64 = 1e-4;
/// Passes of the T3 speed balance before the point is declared unconverged.
pub const GLIDE_MAX_ITER: usize = 50;

/// Speed at which lift equals weight for the loads at unit speed.
fn balance_speed(ctx: &Ctx, raw1: &RawLoads, alpha: f64, mass: f64) -> Option<f64> {
    let l1 = (raw1.force + raw1.induced_force).dot(wind_normal(alpha)) * ctx.def.fluid.rho;
    if l1 <= 1e-12 || mass <= 0.0 {
        return None;
    }
    Some((mass * G / l1).sqrt())
}

/// With `strict_wake`, why a point fails (its relaxed wake did not converge).
pub fn wake_failure(def: &PlanePolarDef, o: &PlaneOpp) -> Option<String> {
    if !def.strict_wake {
        return None;
    }
    o.diagnostics.as_ref().and_then(|d| d.wake.as_ref()).and_then(|w| w.warning()).map(|w| format!("strict wake: {w}"))
}

/// Why a computed point is not reportable (non-finite, strict envelope, strict wake).
fn point_failure(def: &PlanePolarDef, o: &PlaneOpp) -> Option<String> {
    let mach = def.fluid.mach(o.velocity);
    let supersonic = (mach >= 1.0).then(|| format!("Mach {mach:.2}: the 3D methods are subsonic"));
    nonfinite_reason(o).or(supersonic).or_else(|| envelope_failure(def, o)).or_else(|| wake_failure(def, o))
}

/// Loads of one state through the evaluator, reduced to an operating point,
/// with its diagnostics, relaxed wake lines and wake report.
#[allow(clippy::too_many_arguments)]
pub(crate) fn evaluate(ctx: &Ctx, ev: &Evaluator, cog: Vec3, alpha: f64, beta: f64, v: f64, mass: f64, prog: &Progress) -> Result<PlaneOpp, PlaneError> {
    let wd = wind_dir(alpha, beta);
    let (raw, wrep) = ev.loads(wd, v, Vec3::ZERO, prog)?;
    let mut opp = ctx.reduce(ev.mesh(), &raw, cog, alpha, beta, v, mass, None);
    if ctx.def.diagnostics != Diagnostics::Off {
        opp.diagnostics = Some(ev.sys.point_diagnostics(&raw, wd * v, Vec3::ZERO, ctx.s_ref, wrep.relaxed));
    }
    if wrep.relaxed {
        opp.wake = ev.wake_lines(wd, v, Vec3::ZERO);
        if let Some(w) = wrep.warning() {
            opp.warnings.push(w);
        }
        opp.diagnostics.get_or_insert_with(Default::default).wake = Some(wrep);
    }
    Ok(opp)
}

/// Flap and tilt settings must name flaps and wings the plane has: the mesh
/// would leave any other out without a word.
fn check_controls(plane: &Plane, db: &FoilDb, def: &PlanePolarDef) -> Result<(), PlaneError> {
    let mut targets: Vec<ControlTarget> = def.flaps.iter().filter(|f| f.1 != 0.0).map(|&((wing, index), _)| ControlTarget::Flap { wing, index }).collect();
    match def.kind {
        PolarKind::Control => targets.extend(def.ranges.iter().filter(|r| r.min != 0.0 || r.max != 0.0).map(|r| r.target)),
        PolarKind::Stability => targets.extend(def.gains.iter().filter(|g| g.1 != 0.0).map(|g| g.0)),
        _ => {}
    }
    let mut flaps: Option<Vec<usize>> = None;
    for t in targets {
        let (wing, flap) = match t {
            ControlTarget::Flap { wing, index } => (wing, Some(index)),
            ControlTarget::Tilt { wing } => (wing, None),
            _ => continue,
        };
        let Some(w) = plane.wings.get(wing) else {
            return Err(PlaneError::Input(format!("{} is set, but the plane has {} wing(s)", t.label(plane), plane.wings.len())));
        };
        let Some(index) = flap else { continue };
        let flaps = match &flaps {
            Some(f) => f,
            None => {
                let mesh = build(plane, db, &MeshOptions { allow_missing_foils: true, ..Default::default() })?;
                flaps.insert((0..plane.wings.len()).map(|w| mesh.flaps.iter().filter(|f| f.wing == w).count()).collect())
            }
        };
        if index >= flaps[wing] {
            return Err(PlaneError::Input(match flaps[wing] {
                0 => format!("{} is set, but '{}' has no flap: give the foils at both ends of a section a hinge", t.label(plane), w.name),
                n => format!("{} is set, but '{}' has {n} flap(s)", t.label(plane), w.name),
            }));
        }
    }
    Ok(())
}

/// Warnings about wings that `PanelP1` cannot join to a body: those that pass
/// through one away from their root (a nacelle, a boom), and roots that do not
/// lie on it as a whole.
fn unjoined_wings(plane: &Plane, db: &FoilDb, def: &PlanePolarDef) -> Result<Vec<String>, PlaneError> {
    if def.method != crate::Method::PanelP1 || plane.fuses.is_empty() || !def.include_fuse {
        return Ok(vec![]);
    }
    let mesh = build(plane, db, &mesh_options(def, &HashMap::new(), &HashMap::new()))?;
    let list = |pairs: &[(usize, usize)], word: &str| pairs.iter().map(|&(w, b)| format!("'{}' {word} '{}'", plane.wings[w].name, plane.fuses[b].name)).collect::<Vec<_>>().join(", ");
    let mut out = Vec::new();
    let through = mesh.wings_in_bodies(plane);
    if !through.is_empty() {
        out.push(format!("PanelP1 cuts a wing at a body only at the root of a two-sided wing, not {}: the load there and the total lift are wrong. VLM2 can take a wing through a body", list(&through, "through")));
    }
    if !mesh.loose_roots.is_empty() {
        out.push(format!("PanelP1 could not join {}: the root section has to meet the body in one closed curve. The load there and the total lift can be far off; move the wing or the body, or use VLM2", list(&mesh.loose_roots, "to")));
    }
    Ok(out)
}

/// Run a 3D polar.  Points are streamed to `on_point` as they are computed.
pub fn run_polar(plane: &Plane, db: &FoilDb, def: &PlanePolarDef, prog: &Progress, on_point: &(dyn Fn(&PlaneOpp) + Sync)) -> Result<PlanePolar, PlaneError> {
    def.validate().map_err(PlaneError::Input)?;
    plane.validate().map_err(PlaneError::Geometry)?;
    check_controls(plane, db, def)?;
    let ctx = Ctx::new(plane, db, def)?;
    let mass = ctx.inertia.mass;
    if def.kind.needs_mass() && mass <= 0.0 {
        return Err(PlaneError::Input(format!("{} needs the plane mass: set structural/point masses or an inertia override", def.kind.label())));
    }
    let cog = if mass > 0.0 { ctx.inertia.cog } else { Vec3::ZERO };
    let name = if def.name.is_empty() { def.auto_name() } else { def.name.clone() };
    let mut polar = PlanePolar { name: name.clone(), plane: plane.name.clone(), def: Some(def.clone()), ref_dims: (ctx.s_ref, ctx.b_ref, ctx.c_ref), manifest: Some(crate::provenance::run_manifest(&ctx)), ..Default::default() };
    prog.stage(format!("{}: {}", plane.name, name));
    prog.info(format!("{} - {} - {}", plane.name, def.kind.label(), def.method.label()));
    if mass > 0.0 {
        prog.info(format!("mass {:.3} kg, CoG ({:.4}, {:.4}, {:.4}) m", mass, cog.x, cog.y, cog.z));
    }
    let unjoined = unjoined_wings(plane, db, def)?;
    for w in &unjoined {
        prog.warn(w.clone());
    }
    match def.kind {
        PolarKind::Control => run_control(&ctx, &mut polar, prog, on_point)?,
        PolarKind::Stability => run_stability(&ctx, &mut polar, prog, on_point)?,
        PolarKind::TrimmedGlide => crate::trimmed_glide::run(&ctx, &mut polar, prog, on_point)?,
        _ => {
            prog.stage("Meshing");
            let mesh = build(plane, db, &mesh_options(def, &HashMap::new(), &HashMap::new()))?;
            polar.unknowns = def.method.unknowns(mesh.panels.len());
            prog.info(format!("mesh: {} panels, {} strips", mesh.panels.len(), mesh.strips.len()));
            let ops: Vec<(f64, f64, f64)> = match def.kind {
                PolarKind::FixedSpeed | PolarKind::FixedLift | PolarKind::Glide => def.range.values().into_iter().map(|a| (a, def.beta, def.velocity)).collect(),
                PolarKind::FixedAlpha => def.range.values().into_iter().map(|v| (def.alpha, def.beta, v)).collect(),
                PolarKind::Sideslip => def.range.values().into_iter().map(|b| (def.alpha, b, def.velocity)).collect(),
                PolarKind::List => def.list.clone(),
                _ => unreachable!(),
            };
            let (evs, assigned) = sweep_evaluators(&ctx, &mesh, cog, mass, &ops, &prog.sub(0.0, 0.5))?;
            let rest = prog.sub(0.5, 1.0);
            let n = ops.len();
            let results: Vec<Result<Result<PlaneOpp, String>, PlaneError>> = {
                use rayon::prelude::*;
                ops.par_iter()
                    .enumerate()
                    .map(|(k, &(a, b, v))| {
                        rest.check()?;
                        let part = rest.part(k, n);
                        let r = solve_point(&ctx, &evs[assigned[k]], cog, mass, a, b, v, &part);
                        if !matches!(r, Err(PlaneError::Cancelled)) {
                            part.set(1.0);
                        }
                        match &r {
                            Ok(Ok(p)) => {
                                rest.count_ok();
                                rest.debug(format!("alpha={:.2} beta={:.2} V={:.2}: CL={:.4} CD={:.5} Cm={:.4}", p.alpha, p.beta, p.velocity, p.cl, p.cd, p.cm));
                                on_point(p);
                            }
                            Ok(Err(_)) => rest.count_failed(),
                            Err(_) => {}
                        }
                        r
                    })
                    .collect()
            };
            for (k, r) in results.into_iter().enumerate() {
                match r? {
                    Ok(p) => polar.points.push(p),
                    Err(why) => polar.failed.push(format!("alpha={:.2} beta={:.2} V={:.2}: {why}", ops[k].0, ops[k].1, ops[k].2)),
                }
            }
        }
    }
    let key = |p: &PlaneOpp| match def.kind {
        PolarKind::FixedAlpha | PolarKind::TrimmedGlide => p.velocity,
        PolarKind::Sideslip => p.beta,
        PolarKind::Control | PolarKind::Stability => p.ctrl,
        PolarKind::List => 0.0,
        _ => p.alpha,
    };
    if def.kind != PolarKind::List {
        polar.points.sort_by(|a, b| key(a).total_cmp(&key(b)));
    }
    for f in &polar.failed {
        prog.warn(f.clone());
    }
    for w in unjoined {
        polar.points.iter_mut().for_each(|p| p.warnings.push(w.clone()));
    }
    drop_strips(&mut polar);
    prog.set(1.0);
    Ok(polar)
}

/// Remove the span distributions when the definition does not keep them.
fn drop_strips(polar: &mut PlanePolar) {
    if polar.def.as_ref().is_some_and(|d| !d.keep_strips) {
        for p in &mut polar.points {
            p.strips = Vec::new();
        }
    }
}

fn evaluator_at<'a>(ctx: &Ctx, mesh: &'a Mesh, cog: Vec3, mach: f64, prog: &Progress) -> Result<Evaluator<'a>, PlaneError> {
    Ok(Evaluator::new(make_system_at(ctx.def, mesh, cog, ctx.c_ref, &ctx.plane.fuses, mach, prog)?, ctx.def, ctx.c_ref))
}

/// The evaluators a sweep over `ops` (alpha, beta, speed) needs, one per
/// compressibility factor, and the index of each point's evaluator.  Where
/// lift = weight sets the speed, the factor follows from the balance.
fn sweep_evaluators<'a>(ctx: &Ctx, mesh: &'a Mesh, cog: Vec3, mass: f64, ops: &[(f64, f64, f64)], prog: &Progress) -> Result<(Vec<Evaluator<'a>>, Vec<usize>), PlaneError> {
    let def = ctx.def;
    if matches!(def.kind, PolarKind::FixedSpeed | PolarKind::Sideslip) {
        return Ok((vec![evaluator_at(ctx, mesh, cog, def.fluid.mach(def.velocity), prog)?], vec![0; ops.len()]));
    }
    let balanced = matches!(def.kind, PolarKind::FixedLift | PolarKind::Glide);
    let mut wanted: Vec<f64> = ops.iter().map(|o| if balanced { 0.0 } else { system_mach(def, o.2) }).collect();
    let (mut machs, mut evs): (Vec<f64>, Vec<Evaluator>) = (Vec::new(), Vec::new());
    let index = |machs: &[f64], m: f64| machs.iter().position(|&x| x == m);
    loop {
        let mut new: Vec<f64> = Vec::new();
        for &m in &wanted {
            if index(&machs, m).is_none() && !new.contains(&m) {
                new.push(m);
            }
        }
        for (k, &m) in new.iter().enumerate() {
            evs.push(evaluator_at(ctx, mesh, cog, m, &prog.part(k, new.len()))?);
            machs.push(m);
        }
        let assigned: Vec<usize> = wanted.iter().map(|&m| index(&machs, m).unwrap()).collect();
        // a balance that keeps finding new factors has settled to within one step
        if !balanced || new.is_empty() || machs.len() > 20 {
            return Ok((evs, assigned));
        }
        for ((w, &(alpha, beta, _)), &e) in wanted.iter_mut().zip(ops).zip(&assigned) {
            let ev = &evs[e];
            let (raw, _) = ev.loads(wind_dir(alpha, beta), 1.0, Vec3::ZERO, prog)?;
            if let Some(v) = balance_speed(ctx, &raw, alpha, mass) {
                *w = system_mach(def, v);
            }
        }
    }
}

#[allow(clippy::too_many_arguments)]
/// Solve one operating point.  `Ok(Err(reason))` is a point that failed
/// (it goes to the polar's `failed` list); `Err` aborts the whole polar.
fn solve_point(ctx: &Ctx, ev: &Evaluator, cog: Vec3, mass: f64, alpha: f64, beta: f64, v_spec: f64, prog: &Progress) -> Result<Result<PlaneOpp, String>, PlaneError> {
    let def = ctx.def;
    let v = match def.kind {
        PolarKind::FixedLift | PolarKind::Glide => {
            // lift = weight from the loads at unit speed (a relaxed wake does
            // not depend on the speed, so the balance holds at the result)
            let (raw1, _) = ev.loads(wind_dir(alpha, beta), 1.0, Vec3::ZERO, prog)?;
            match balance_speed(ctx, &raw1, alpha, mass) {
                Some(v) => v,
                None => return Ok(Err("no positive lift for the speed balance".into())),
            }
        }
        _ => v_spec,
    };
    let mut opp = evaluate(ctx, ev, cog, alpha, beta, v, mass, prog)?;
    if def.kind == PolarKind::Glide {
        // speed from the total aerodynamic force (viscous drag depends on Re)
        let weight = mass * G;
        let residual = |o: &PlaneOpp| ((o.cl * o.cl + o.cd * o.cd).sqrt() * 0.5 * def.fluid.rho * o.velocity * o.velocity * ctx.s_ref - weight).abs() / weight;
        let mut res = residual(&opp);
        let mut pass = 0;
        while res >= GLIDE_TOL {
            if pass == GLIDE_MAX_ITER {
                return Ok(Err(format!("glide speed balance did not converge in {GLIDE_MAX_ITER} passes (|resultant - weight|/weight = {res:.2e})")));
            }
            pass += 1;
            let ca = (opp.cl * opp.cl + opp.cd * opp.cd).sqrt();
            if ca <= 1e-9 {
                return Ok(Err("no aerodynamic force for the glide speed balance".into()));
            }
            let vn = (2.0 * weight / (def.fluid.rho * ctx.s_ref * ca)).sqrt();
            opp = evaluate(ctx, ev, cog, alpha, beta, vn, mass, prog)?;
            res = residual(&opp);
        }
        opp.balance_residual = Some(res);
    }
    if let Some(why) = point_failure(def, &opp) {
        return Ok(Err(why));
    }
    if def.derivatives {
        if mass > 0.0 {
            let res = stability::analyse(ctx, ev, cog, alpha, beta, opp.velocity, prog);
            attach_stability(&mut opp, res)?;
        } else {
            stability_needs_mass(&mut opp);
        }
    }
    Ok(Ok(opp))
}

fn control_value(def: &PlanePolarDef, t: f64, target: ControlTarget) -> Option<f64> {
    def.ranges.iter().find(|r| r.target == target).map(|r| r.min + t * (r.max - r.min))
}

fn run_control(ctx: &Ctx, polar: &mut PlanePolar, prog: &Progress, on_point: &(dyn Fn(&PlaneOpp) + Sync)) -> Result<(), PlaneError> {
    let def = ctx.def;
    let ts = def.range.values();
    let n = ts.len();
    // Without a flap or tilt range one mesh serves every point, and one system
    // every point with the same CoG and compressibility factor.
    let geom_varies = def.ranges.iter().any(|r| matches!(r.target, ControlTarget::Flap { .. } | ControlTarget::Tilt { .. }));
    let speed_varies = def.ranges.iter().any(|r| r.target == ControlTarget::Velocity);
    let fixed_mesh = if geom_varies || ts.is_empty() { None } else { Some(build(ctx.plane, ctx.db, &mesh_options(def, &HashMap::new(), &HashMap::new()))?) };
    if let Some(m) = &fixed_mesh {
        polar.unknowns = def.method.unknowns(m.panels.len());
    }
    let mut fixed_system: Option<(Vec3, f64, Evaluator<'_>)> = None;
    for (k, &t) in ts.iter().enumerate() {
        prog.check()?;
        let sub = prog.part(k, n);
        sub.stage(format!("Control parameter {t:.3} ({}/{n})", k + 1));
        let v = control_value(def, t, ControlTarget::Velocity).unwrap_or(def.velocity);
        let a = control_value(def, t, ControlTarget::Alpha).unwrap_or(def.alpha);
        let b = control_value(def, t, ControlTarget::Beta).unwrap_or(def.beta);
        let mach = if speed_varies { system_mach(def, v) } else { def.fluid.mach(def.velocity) };
        let mut inertia = ctx.inertia;
        if let Some(m) = control_value(def, t, ControlTarget::Mass) {
            inertia.mass = m;
        }
        let (cx, cz) = (control_value(def, t, ControlTarget::CogX), control_value(def, t, ControlTarget::CogZ));
        if let Some(x) = cx {
            inertia.cog.x = x;
        }
        if let Some(z) = cz {
            inertia.cog.z = z;
        }
        // moments about the CoG as in T1 (the origin for a massless plane)
        let cog = if inertia.mass > 0.0 || cx.is_some() || cz.is_some() { inertia.cog } else { Vec3::ZERO };
        let finish_point = |mut o: PlaneOpp, ev: &Evaluator, polar: &mut PlanePolar| -> Result<(), PlaneError> {
            o.ctrl = t;
            if let Some(why) = point_failure(def, &o) {
                sub.set(1.0);
                prog.count_failed();
                polar.failed.push(format!("ctrl {t:.3}: {why}"));
                return Ok(());
            }
            if def.derivatives {
                if inertia.mass > 0.0 {
                    let mut c2 = ctx.clone();
                    c2.inertia = inertia;
                    attach_stability(&mut o, stability::analyse(&c2, ev, cog, a, b, v, &sub))?;
                } else {
                    stability_needs_mass(&mut o);
                }
            }
            sub.set(1.0);
            prog.count_ok();
            on_point(&o);
            polar.points.push(o);
            Ok(())
        };
        if let Some(mesh) = &fixed_mesh {
            if fixed_system.as_ref().is_none_or(|s| s.0 != cog || s.1 != mach) {
                fixed_system = Some((cog, mach, evaluator_at(ctx, mesh, cog, mach, &sub.sub(0.0, 0.9))?));
            }
            let ev = &fixed_system.as_ref().unwrap().2;
            let o = evaluate(ctx, ev, cog, a, b, v, inertia.mass, &sub)?;
            finish_point(o, ev, polar)?;
        } else {
            let mut flaps = HashMap::new();
            let mut tilts = HashMap::new();
            for r in &def.ranges {
                let val = r.min + t * (r.max - r.min);
                match r.target {
                    ControlTarget::Flap { wing, index } => {
                        flaps.insert((wing, index), val);
                    }
                    ControlTarget::Tilt { wing } => {
                        tilts.insert(wing, val);
                    }
                    _ => {}
                }
            }
            let mesh = build(ctx.plane, ctx.db, &mesh_options(def, &flaps, &tilts))?;
            polar.unknowns = def.method.unknowns(mesh.panels.len());
            let ev = evaluator_at(ctx, &mesh, cog, mach, &sub.sub(0.0, 0.9))?;
            let o = evaluate(ctx, &ev, cog, a, b, v, inertia.mass, &sub)?;
            finish_point(o, &ev, polar)?;
        }
    }
    Ok(())
}

/// Flap and tilt deflections of the T7 gains at control parameter `t`.
fn gain_deflections(def: &PlanePolarDef, t: f64) -> (HashMap<(usize, usize), f64>, HashMap<usize, f64>) {
    let mut flaps = HashMap::new();
    let mut tilts = HashMap::new();
    for (target, gain) in &def.gains {
        match target {
            ControlTarget::Flap { wing, index } => {
                flaps.insert((*wing, *index), gain * t);
            }
            ControlTarget::Tilt { wing } => {
                tilts.insert(*wing, gain * t);
            }
            _ => {}
        }
    }
    (flaps, tilts)
}

fn run_stability(ctx: &Ctx, polar: &mut PlanePolar, prog: &Progress, on_point: &(dyn Fn(&PlaneOpp) + Sync)) -> Result<(), PlaneError> {
    let def = ctx.def;
    let ts = def.range.values();
    let n = ts.len();
    let cog = ctx.inertia.cog;
    let mass = ctx.inertia.mass;
    for (k, &t) in ts.iter().enumerate() {
        prog.check()?;
        let sub = prog.part(k, n);
        sub.stage(format!("Stability: control {t:.3} ({}/{n}) - trimming", k + 1));
        let (flaps, tilts) = gain_deflections(def, t);
        let mesh = build(ctx.plane, ctx.db, &mesh_options(def, &flaps, &tilts))?;
        polar.unknowns = def.method.unknowns(mesh.panels.len());
        // the trim speed sets the compressibility factor, which moves the trim
        let mut mach = 0.0;
        let mut ev = evaluator_at(ctx, &mesh, cog, mach, &sub.sub(0.0, 0.7))?;
        let mut trimmed = stability::trim(ctx, &ev, def.beta, &sub)?;
        for _ in 0..4 {
            let Some(m) = trimmed.map(|(_, u0)| system_mach(def, u0)).filter(|&m| m != mach) else { break };
            mach = m;
            ev = evaluator_at(ctx, &mesh, cog, mach, &sub.sub(0.7, 0.7))?;
            trimmed = stability::trim(ctx, &ev, def.beta, &sub)?;
        }
        match trimmed {
            Some((alpha, u0)) => {
                let mut opp = evaluate(ctx, &ev, cog, alpha, def.beta, u0, mass, &sub)?;
                opp.ctrl = t;
                if let Some(why) = point_failure(def, &opp) {
                    prog.count_failed();
                    polar.failed.push(format!("ctrl {t:.3}: {why}"));
                    sub.set(1.0);
                    continue;
                }
                sub.stage(format!("Stability: control {t:.3} - derivatives and modes"));
                match stability::analyse(ctx, &ev, cog, alpha, def.beta, u0, &sub) {
                    Ok(mut s) => {
                        // control derivatives: rebuild with the control parameter nudged
                        let gmax = def.gains.iter().map(|g| g.1.abs()).fold(0.0, f64::max);
                        if gmax > 0.0 {
                            let dt = 0.5 / gmax;
                            let (f2, t2) = gain_deflections(def, t + dt);
                            let r = (|| -> Result<(), PlaneError> {
                                let m2 = build(ctx.plane, ctx.db, &mesh_options(def, &f2, &t2))?;
                                let ev2 = evaluator_at(ctx, &m2, cog, mach, &Progress::none())?;
                                stability::add_control_derivatives(ctx, &ev, &ev2, &mut s, dt, &sub)
                            })();
                            match r {
                                Ok(()) => {}
                                Err(PlaneError::Cancelled) => return Err(PlaneError::Cancelled),
                                Err(e) => opp.warnings.push(format!("control derivatives not computed: {e}")),
                            }
                        }
                        opp.stability = Some(s)
                    }
                    Err(e) => attach_stability(&mut opp, Err(e))?,
                }
                prog.count_ok();
                prog.info(format!("ctrl {t:.3}: trimmed at alpha={alpha:.3} deg, V={u0:.3} m/s, CL={:.4}", opp.cl));
                on_point(&opp);
                polar.points.push(opp);
            }
            None => {
                prog.count_failed();
                polar.failed.push(format!("ctrl {t:.3}: no trim found (Cm does not cross zero between -30 and 30 deg, or no positive lift at trim)"));
            }
        }
        sub.set(1.0);
    }
    Ok(())
}

#[cfg(test)]
mod station_tests {
    use super::super::results::StripResult;
    use super::super::types::Method;
    use super::*;
    use crate::geom::Plane;

    #[test]
    fn wing_stations_and_flight_regimes_extract_slow_cruise_fast() {
        let plane = Plane::default_plane("NACA 2412", "NACA 0009");
        let make_opp = |alpha: f64, v: f64, cl: f64, cd: f64, local_cl: f64| PlaneOpp {
            alpha,
            velocity: v,
            cl,
            cd,
            strips: vec![
                StripResult { wing: 0, span_pos: -0.75, chord: 0.245, cl: local_cl, re: v * 0.245 / 1.5e-5, cdv: 0.01, alpha_eff: alpha, ..Default::default() },
                StripResult { wing: 0, span_pos: 0.25, chord: 0.282, cl: local_cl * 1.05, re: v * 0.282 / 1.5e-5, cdv: 0.01, alpha_eff: alpha, ..Default::default() },
                StripResult { wing: 0, span_pos: 0.75, chord: 0.245, cl: local_cl, re: v * 0.245 / 1.5e-5, cdv: 0.01, alpha_eff: alpha, ..Default::default() },
                StripResult { wing: 0, span_pos: 1.35, chord: 0.201, cl: local_cl * 0.78, re: v * 0.201 / 1.5e-5, cdv: 0.01, alpha_eff: alpha, ..Default::default() },
            ],
            ..Default::default()
        };
        let polar = PlanePolar {
            name: "T2-Vlm2".into(),
            plane: plane.name.clone(),
            def: Some(PlanePolarDef { kind: PolarKind::FixedLift, method: Method::Vlm2, ..Default::default() }),
            points: vec![
                make_opp(0.0, 14.5, 0.16, 0.013, 0.18), // fast glide (L/D = 12.3)
                make_opp(2.0, 10.2, 0.34, 0.015, 0.38), // L/D = 22.7
                make_opp(4.0, 8.2, 0.52, 0.019, 0.58),  // cruise (best L/D = 27.4)
                make_opp(6.0, 7.1, 0.70, 0.028, 0.77),  // L/D = 25.0, CL^1.5/CD = 20.9
                make_opp(8.0, 6.4, 0.88, 0.038, 0.96),  // slow flight (max CL^1.5/CD = 21.7)
                make_opp(10.0, 5.9, 1.04, 0.056, 1.13), // higher drag -> CL^1.5/CD = 18.9
            ],
            ..Default::default()
        };

        let stations = polar.wing_stations(Some(&plane), 0);
        assert_eq!(stations.len(), 4);
        assert_eq!(stations[2].foil.as_deref(), Some("NACA 2412"));
        assert!((stations[2].span_frac - 0.5).abs() < 1e-6);

        let regimes = polar.pick_flight_regimes(0, 0.75);
        assert_eq!(regimes.len(), 3);
        assert_eq!(regimes[0].label, "Slow flight");
        assert_eq!(regimes[1].label, "Cruise");
        assert_eq!(regimes[2].label, "Fast glide");
        assert!((regimes[0].cl - 0.96).abs() < 1e-9);
        assert!((regimes[1].cl - 0.58).abs() < 1e-9);
        assert!((regimes[2].cl - 0.18).abs() < 1e-9);
        assert!(regimes[2].re > regimes[1].re && regimes[1].re > regimes[0].re);

        let op = regimes[1].to_operating_point(foiley_foil2d::optim::DragGoal::Minimise, 1.0);
        assert_eq!(op.label, "Cruise");
        assert!((op.cl - 0.58).abs() < 1e-3);
        assert!(op.re > 1.0e5);
        assert_eq!(regimes[0].default_goal, foiley_foil2d::optim::DragGoal::AtMostOriginal);
        assert_eq!(regimes[1].default_goal, foiley_foil2d::optim::DragGoal::Minimise);
    }

    #[test]
    fn regime_picking_handles_t4_speed_sweep_t1_t5_short_and_offset_fin() {
        use crate::geom::{Wing, WingKind, WingSection};
        use foiley_foil2d::optim::DragGoal;

        let make_pt = |alpha: f64, v: f64, beta: f64, cl: f64, cd: f64, local_cl: f64, y: f64| PlaneOpp {
            alpha,
            velocity: v,
            beta,
            cl,
            cd,
            strips: vec![StripResult { wing: 0, span_pos: y, chord: 0.25, cl: local_cl, re: v * 0.25 / 1.5e-5, cdv: 0.01, alpha_eff: alpha, ..Default::default() }],
            ..Default::default()
        };

        // T4 fixed-alpha speed sweep (10, 20, 30 m/s): slow flight is 10 m/s, fast glide 30 m/s
        let t4 = PlanePolar {
            name: "T4".into(),
            plane: "P".into(),
            def: Some(PlanePolarDef { kind: PolarKind::FixedAlpha, method: Method::Vlm2, ..Default::default() }),
            points: vec![
                make_pt(3.0, 10.0, 0.0, 0.450, 0.020, 0.48, 0.5),
                make_pt(3.0, 20.0, 0.0, 0.451, 0.017, 0.48, 0.5),
                make_pt(3.0, 30.0, 0.0, 0.452, 0.016, 0.48, 0.5),
            ],
            ..Default::default()
        };
        let r4 = t4.pick_flight_regimes(0, 0.5);
        assert_eq!(r4.len(), 3);
        assert_eq!(r4[0].label, "Slow flight");
        assert_eq!(r4[0].default_goal, DragGoal::AtMostOriginal);
        assert!((r4[0].velocity - 10.0).abs() < 1e-6);
        assert_eq!(r4[1].label, "Cruise");
        assert!((r4[1].velocity - 20.0).abs() < 1e-6);
        assert_eq!(r4[2].label, "Fast glide");
        assert!((r4[2].velocity - 30.0).abs() < 1e-6);

        // T1 fixed-speed sweep: labels reflect CL rather than misleading airspeed names
        let t1 = PlanePolar {
            name: "T1".into(),
            plane: "P".into(),
            def: Some(PlanePolarDef { kind: PolarKind::FixedSpeed, method: Method::Vlm2, ..Default::default() }),
            points: vec![
                make_pt(0.0, 15.0, 0.0, 0.20, 0.012, 0.22, 0.5),
                make_pt(4.0, 15.0, 0.0, 0.55, 0.018, 0.60, 0.5),
                make_pt(8.0, 15.0, 0.0, 0.90, 0.036, 0.98, 0.5),
            ],
            ..Default::default()
        };
        let r1 = t1.pick_flight_regimes(0, 0.5);
        assert_eq!(r1.len(), 3);
        assert_eq!(r1[0].label, "High CL");
        assert_eq!(r1[0].default_goal, DragGoal::AtMostOriginal);
        assert_eq!(r1[1].label, "Best L/D");
        assert_eq!(r1[2].label, "Low CL");

        // T5 sideslip with near-identical (Re, local Cl) collapses to 1 Cruise point (not 3 duplicates!)
        let t5 = PlanePolar {
            name: "T5".into(),
            plane: "P".into(),
            def: Some(PlanePolarDef { kind: PolarKind::Sideslip, method: Method::Vlm2, ..Default::default() }),
            points: vec![
                make_pt(3.0, 15.0, -5.0, 0.45, 0.020, 0.480, 0.5),
                make_pt(3.0, 15.0, 0.0, 0.45, 0.018, 0.482, 0.5),
                make_pt(3.0, 15.0, 5.0, 0.45, 0.020, 0.481, 0.5),
            ],
            ..Default::default()
        };
        let r5 = t5.pick_flight_regimes(0, 0.5);
        assert_eq!(r5.len(), 1);
        assert_eq!(r5[0].default_goal, DragGoal::Minimise);
        assert_eq!(r5[0].point_index, 1, "beta=0 should be kept");

        // Fewer than 3 positive-CL points must NOT pick a negative-CL point as Fast glide
        let mixed = PlanePolar {
            name: "T2".into(),
            plane: "P".into(),
            def: Some(PlanePolarDef { kind: PolarKind::FixedLift, method: Method::Vlm2, ..Default::default() }),
            points: vec![
                make_pt(-4.0, 15.0, 0.0, -0.25, 0.018, -0.22, 0.5),
                make_pt(2.0, 11.0, 0.0, 0.35, 0.015, 0.38, 0.5),
                make_pt(6.0, 7.5, 0.0, 0.75, 0.028, 0.80, 0.5),
            ],
            ..Default::default()
        };
        let rm = mixed.pick_flight_regimes(0, 0.5);
        assert_eq!(rm.len(), 2);
        assert!(rm.iter().all(|p| p.cl > 0.0));

        // Offset one-sided fin: span_frac stays in [0, 1] and Wing::foil_at blends cleanly
        let fin = Wing {
            name: "Fin".into(),
            kind: WingKind::Fin,
            two_sided: false,
            left_half: false,
            symmetric: true,
            close_inner: false,
            position: Vec3::ZERO,
            rx: 90.0,
            ry: 0.0,
            rz: 0.0,
            mass: 0.0,
            point_masses: vec![],
            sections: vec![
                WingSection::new(0.20, 0.22, 0.0, "Root"),
                WingSection::new(0.60, 0.14, 0.0, "Tip"),
            ],
        };
        let (fa, fb, ft) = fin.foil_at(0.30).expect("fin foil_at");
        assert_eq!((fa, fb), ("Root", "Tip"));
        assert!((ft - 0.25).abs() < 1e-12, "blend t = {ft}");
        assert_eq!(fin.dominant_foil_at(0.30), Some("Root"));
        assert_eq!(fin.dominant_foil_at(0.50), Some("Tip"));
        let mut pl = Plane::default_plane("NACA 2412", "NACA 0009");
        pl.wings.push(fin);
        let fin_idx = pl.wings.len() - 1;
        let fin_polar = PlanePolar {
            name: "Fin".into(),
            plane: pl.name.clone(),
            points: vec![
                PlaneOpp { alpha: 0.0, velocity: 12.0, cl: 0.3, cd: 0.02, strips: vec![], ..Default::default() },
                PlaneOpp {
                    alpha: 2.0,
                    velocity: 12.0,
                    cl: 0.5,
                    cd: 0.02,
                    strips: vec![
                        StripResult { wing: fin_idx, span_pos: 0.25, chord: 0.21, cl: 0.1, re: 1.5e5, ..Default::default() },
                        StripResult { wing: fin_idx, span_pos: 0.55, chord: 0.15, cl: 0.1, re: 1.1e5, ..Default::default() },
                    ],
                    ..Default::default()
                },
            ],
            ..Default::default()
        };
        assert_eq!(fin_polar.strip_wings(), vec![fin_idx]);
        let fsts = fin_polar.wing_stations(Some(&pl), fin_idx);
        assert_eq!(fsts.len(), 2);
        assert!((fsts[0].span_frac - 0.125).abs() < 1e-6, "got {}", fsts[0].span_frac);
        assert!((fsts[1].span_frac - 0.875).abs() < 1e-6, "got {}", fsts[1].span_frac);
    }
}
