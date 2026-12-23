use crate::args::{FoilCmd, Format, GenFamily};
use crate::io::{csv_escape, emit_foil, foil_polar_table, guard_paths, guard_save, load_project, load_save, parse_list, parse_n, parse_range, preflight_output, publish, resolve_foil, run_job, same_file, write_file, write_out, write_point_details};
use crate::progress_ui::Ui;
use foiley_aero3d::PlanePolar;
use foiley_app::{JobKind, JobManager, JobOutput, Project};
use foiley_foil2d::analysis::PolarType;
use foiley_foil2d::batch::BatchCase;
use foiley_foil2d::foil::Paneling;
use foiley_foil2d::{Foil, Sweep};
use std::path::PathBuf;

pub fn run(mgr: &mut JobManager, ui: &mut Ui, fc: FoilCmd) -> Result<(), String> {
    match fc {
        FoilCmd::Info { foils, project } => {
            let proj = load_project(&project)?;
            println!("{:24} {:>6} {:>8} {:>6} {:>8} {:>6} {:>8} {:>8} {:>8}", "foil", "points", "t/c", "x_t", "camber", "x_c", "LE rad", "TE gap", "TE ang");
            for s in &foils {
                let f = resolve_foil(s, &proj)?;
                let p = f.props();
                println!(
                    "{:24} {:>6} {:>7.2}% {:>6.3} {:>7.2}% {:>6.3} {:>8.5} {:>8.5} {:>8.2}",
                    f.name,
                    p.points,
                    p.thickness * 100.0,
                    p.x_thickness,
                    p.camber * 100.0,
                    p.x_camber,
                    p.le_radius,
                    p.te_gap,
                    p.te_angle
                );
            }
        }
        FoilCmd::Polar { src, x, ptype, alpha, cl, re_sweep, flap_sweep, at_alpha, hinge, details: details_dir, out } => {
            guard_paths(&[&out.out], &[&src.project, &src.foil_file()])?;
            let proj = load_project(&src.project)?;
            let foil = resolve_foil(&src.foil, &proj)?;
            let mut st = x.settings()?;
            st.polar_type = match ptype {
                1 => PolarType::FixedSpeed,
                2 => PolarType::FixedLift,
                3 => PolarType::RubberChord,
                4 => PolarType::FixedAlpha,
                6 => PolarType::FlapSweep,
                _ => return Err("--type must be 1, 2, 3, 4 or 6".into()),
            };
            st.alpha_fixed = at_alpha;
            let [hx, hy] = parse_n::<2>(&hinge, "--hinge needs x/c,y/t")?;
            st.flap_hinge = (hx, hy);
            let given: Vec<&str> = [("--alpha", alpha.is_some()), ("--cl", cl.is_some()), ("--re-sweep", re_sweep.is_some()), ("--flap-sweep", flap_sweep.is_some())].into_iter().filter(|g| g.1).map(|g| g.0).collect();
            if given.len() > 1 {
                return Err(format!("give one sweep, not {}", given.join(" and ")));
            }
            // a sweep names its polar type; 1 is the default of --type
            let needs = match ptype {
                4 => "--re-sweep",
                6 => "--flap-sweep",
                _ => "",
            };
            let fits = match given.first() {
                Some(g @ (&"--re-sweep" | &"--flap-sweep")) => ptype == 1 || *g == needs,
                _ => needs.is_empty(),
            };
            if !fits {
                return Err(if needs.is_empty() { format!("{} makes a type {} polar, not type {ptype}", given[0], if given[0] == "--re-sweep" { 4 } else { 6 }) } else { format!("a type {ptype} polar needs {needs} from:to:step (and --at-alpha)") });
            }
            let sweep = match (alpha, cl, re_sweep, flap_sweep) {
                (_, _, Some(r), _) => {
                    let (a, b, s) = parse_range(&r)?;
                    st.polar_type = PolarType::FixedAlpha;
                    Sweep::Re { from: a, to: b, step: s }
                }
                (_, _, _, Some(r)) => {
                    let (a, b, s) = parse_range(&r)?;
                    st.polar_type = PolarType::FlapSweep;
                    Sweep::Flap { from: a, to: b, step: s }
                }
                (_, Some(r), _, _) => {
                    let (a, b, s) = parse_range(&r)?;
                    Sweep::Cl { from: a, to: b, step: s }
                }
                (Some(r), _, _, _) if r.contains(',') => Sweep::AlphaList(parse_list(&r)?),
                (Some(r), _, _, _) => {
                    let (a, b, s) = parse_range(&r)?;
                    Sweep::Alpha { from: a, to: b, step: s }
                }
                _ => Sweep::Alpha { from: -5.0, to: 15.0, step: 0.5 },
            };
            if details_dir.is_some() {
                if matches!(st.polar_type, PolarType::FixedAlpha | PolarType::FlapSweep) {
                    return Err("--details names its files by alpha, which a type 4 or 6 polar holds fixed".into());
                }
                st.keep_details = true;
            }
            if out.format == Format::Xfoil && matches!(st.polar_type, PolarType::FixedAlpha | PolarType::FlapSweep) {
                return Err("XFoil's polar format holds one Reynolds number and no flap angle: use another --format for a type 4 or 6 polar".into());
            }
            if let JobOutput::FoilPolar { polar, details } = run_job(mgr, ui, &format!("{} polar", foil.name), JobKind::FoilPolar { foil, settings: st, sweep })? {
                let text = match out.format {
                    Format::Table => foil_polar_table(&polar),
                    Format::Csv => polar.to_csv(),
                    Format::Json => serde_json::to_string_pretty(&polar).unwrap(),
                    Format::Xfoil => polar.to_xfoil_text().map_err(|e| e.to_string())?,
                };
                write_out(&out, &text, &[&src.project, &src.foil_file()])?;
                if let Some(dir) = &details_dir {
                    let n = write_point_details(dir, &polar, &details)?;
                    note!("  wrote {n} point files to {}", dir.display());
                }
            }
        }
        FoilCmd::Point { src, x, alpha, cl, out } => {
            guard_paths(&[&out.out], &[&src.project, &src.foil_file()])?;
            let proj = load_project(&src.project)?;
            let foil = resolve_foil(&src.foil, &proj)?;
            let st = x.settings()?;
            let (value, is_alpha) = match (alpha, cl) {
                (Some(a), _) => (a, true),
                (None, Some(c)) => (c, false),
                _ => return Err("give --alpha or --cl".into()),
            };
            if let JobOutput::FoilPoint(d) = run_job(mgr, ui, "point", JobKind::FoilPoint { foil: foil.clone(), settings: st, value, is_alpha })? {
                let d = d.ok_or("the point did not converge (try another alpha, Re or Ncrit)")?;
                let text = match out.format {
                    Format::Json => serde_json::to_string_pretty(&d).unwrap(),
                    _ => {
                        let q = &d.point;
                        let mut s = format!("# {} alpha {:.3} CL {:.5} CD {:.6} CDp {:.6} Cm {:.5} Xtr {:.4}/{:.4}\n", foil.name, q.alpha, q.cl, q.cd, q.cdp, q.cm, q.xtr_top, q.xtr_bot);
                        s.push_str("x,y,Cp_inviscid,Cp_viscous\n");
                        for i in 0..d.x.len() {
                            s.push_str(&format!("{:.6},{:.6},{:.5},{:.5}\n", d.x[i], d.y[i], d.cp_inv[i], d.cp_visc[i]));
                        }
                        for (name, b) in [("top", &d.top), ("bottom", &d.bot), ("wake", &d.wake)] {
                            s.push_str(&format!("\n# boundary layer: {name}\nx,s,Ue/Vinf,dstar,theta,H,Cf,N_or_sqrtCtau\n"));
                            for i in 0..b.x.len() {
                                s.push_str(&format!("{:.6},{:.6},{:.5},{:.4e},{:.4e},{:.4},{:.5e},{:.4}\n", b.x[i], b.s[i], b.ue[i], b.dstar[i], b.theta[i], b.h[i], b.cf[i], b.n_or_ctau[i]));
                            }
                        }
                        s
                    }
                };
                write_out(&out, &text, &[&src.project, &src.foil_file()])?;
            }
        }
        FoilCmd::Batch { foils, project, re, mach, ncrit, alpha, x, out_dir, save } => {
            for f in &foils {
                guard_save(&save, &[&Some(PathBuf::from(f)).filter(|p| p.is_file())])?;
            }
            // foils are looked up in --project first, then in the project the
            // polars are added to
            let source = load_project(&project)?;
            let mut proj = load_save(&save)?.unwrap_or_else(|| source.clone());
            let fs: Vec<Foil> = foils.iter().map(|s| if source.foil(s).is_some() { resolve_foil(s, &source) } else { resolve_foil(s, &proj) }).collect::<Result<_, _>>()?;
            if fs.is_empty() {
                return Err("give at least one foil".into());
            }
            let res = if re.contains(':') {
                let (a, b, n) = parse_range(&re)?;
                if !(1.0..=1000.0).contains(&n) || n.fract() != 0.0 {
                    return Err(format!("--re from:to:count needs a whole count from 1 to 1000, not {n}"));
                }
                foiley_foil2d::batch::re_list_geometric(a, b, n as usize)
            } else {
                parse_list(&re)?
            };
            let cases = make_batch_cases(&res, &parse_list(&mach)?, &parse_list(&ncrit)?);
            let (a, b, s) = parse_range(&alpha)?;
            let st = x.settings()?;
            let wanted = fs.len() * cases.len();
            if let Some(d) = &out_dir {
                std::fs::create_dir_all(d).map_err(|e| format!("{}: {e}", d.display()))?;
            }
            if let Some(p) = &save {
                preflight_output(p, false)?;
            }
            if let JobOutput::Batch(pols) = run_job(mgr, ui, "batch", JobKind::Batch { foils: fs.clone(), cases, settings: st, sweep: Sweep::Alpha { from: a, to: b, step: s } })? {
                let empty = pols.iter().filter(|p| p.points.is_empty()).count();
                let failed = wanted.saturating_sub(pols.len()) + empty;
                if failed >= wanted {
                    return Err("no polar of the batch has a result (see the messages above); nothing was saved".into());
                }
                for p in &pols {
                    if let Some(d) = &out_dir {
                        write_file(&d.join(format!("{}.csv", p.export_stem())), p.to_csv())?;
                    } else {
                        print!("{}", foil_polar_table(p));
                    }
                }
                if let Some(path) = &save {
                    let mut stored = Vec::new();
                    for f in &fs {
                        let name = proj.place_foil(f);
                        if name != f.name {
                            note!("  the project has another foil '{}'; this one is stored as '{name}'", f.name);
                        }
                        stored.push((f.name.clone(), f.geom_hash(), name));
                    }
                    for mut p in pols {
                        if let Some((_, _, name)) = stored.iter().find(|(foil, hash, _)| *foil == p.foil && p.foil_hash.is_none_or(|h| h == *hash)) {
                            p.foil.clone_from(name);
                        }
                        proj.add_foil_polar(p);
                    }
                    proj.save(path)?;
                    note!("  saved {}", path.display());
                }
                if failed > 0 {
                    return Err(format!("{failed} of {wanted} polars have no result (see the messages above); the others are kept"));
                }
            }
        }
        FoilCmd::Optimize { src, x, alpha, objectives, op, from_3d_polar, wing, station, spar, algorithm, population, iterations, shape, bumps, amplitude, cst_order, cst_delta, flap, seed, name, save, out, pareto } => {
            guard_paths(&[&out, &pareto], &[&src.project, &src.foil_file(), &save])?;
            guard_paths(&[&save], &[&src.foil_file()])?;
            if let Some(p) = &out {
                preflight_output(p, true)?;
            }
            if let Some(p) = &pareto {
                preflight_output(p, true)?;
            }
            if let Some(p) = &save {
                preflight_output(p, false)?;
            }
            use foiley_foil2d::optim::{Algorithm, Goal, Objective, ObjectiveSpec, OptimSettings, Parameterization};
            let proj = load_project(&src.project)?;
            let mut preloaded_save = match &save {
                Some(p) if p.exists() && src.project.as_ref().is_none_or(|pr| !same_file(p, pr)) => Some(Project::load(p)?),
                _ => None,
            };
            let foil = resolve_foil(&src.foil, &proj)?;
            let mut st = OptimSettings {
                algorithm: match algorithm.to_lowercase().as_str() {
                    "ga" | "genetic" => Algorithm::Genetic,
                    "mopso" | "pso" => Algorithm::Mopso,
                    o => return Err(format!("--algorithm must be mopso or ga, not '{o}'")),
                },
                analysis: x.settings()?,
                alpha,
                population,
                iterations,
                parameterization: match shape.to_lowercase().as_str() {
                    "hh" | "hicks-henne" | "hickshenne" => Parameterization::HicksHenne,
                    "cst" => Parameterization::Cst,
                    o => return Err(format!("--shape must be hh or cst, not '{o}'")),
                },
                bumps_per_side: bumps,
                max_amplitude: amplitude,
                cst_order,
                cst_max_delta: cst_delta,
                seed,
                ..OptimSettings::default()
            };
            if let Some(sp_str) = spar {
                st.spar = Some(parse_spar(&sp_str)?);
            }
            if let Some(pol_spec) = from_3d_polar {
                let polar = select_3d_polar(&proj, Some(&pol_spec))?;
                let (chosen, regimes) = extract_3d_station_regimes(&proj, polar, wing, station.as_deref())?;
                note!(
                    "  3D station: {} / {} {} y = {:.3} m ({:.0}% span, c = {:.3} m, foil {})",
                    polar.plane,
                    polar.name,
                    chosen.wing_name,
                    chosen.span_pos,
                    chosen.span_frac * 100.0,
                    chosen.chord,
                    chosen.foil.as_deref().unwrap_or("-")
                );
                if let Some(def) = &polar.def {
                    let fam = &def.family;
                    let a = &st.analysis;
                    let differs = |s: Option<f64>, v: f64| s.is_some_and(|s| (s - v).abs() > 1e-9);
                    if differs(fam.mach, a.mach) || differs(fam.ncrit, a.ncrit) || differs(fam.xtr_top, a.xtr_top) || differs(fam.xtr_bot, a.xtr_bot) {
                        note!(
                            "  note: 3D polar used foil family {} but this run uses M={} Ncrit={} xtr={},{}; pass --mach/--ncrit/--xtr to match",
                            fam.describe(), a.mach, a.ncrit, a.xtr_top, a.xtr_bot
                        );
                    }
                }
                st.operating_points = regimes.iter().map(|sp| sp.to_default_operating_point()).collect();
            }
            for spec in &op {
                st.operating_points.push(parse_op_point(spec)?);
            }
            if let Some(f) = flap {
                let v = parse_list(&f)?;
                if v.len() != 2 {
                    return Err("--flap needs min,max".into());
                }
                st.flap = Some((v[0], v[1]));
            }
            if !st.is_multipoint() {
                st.objectives = objectives
                    .split(',')
                    .filter(|t| !t.trim().is_empty())
                    .map(|t| {
                        let parts: Vec<&str> = t.trim().split(':').collect();
                        let obj = match parts[0].to_lowercase().as_str() {
                            "cl" => Objective::Cl,
                            "cd" => Objective::Cd,
                            "cl/cd" | "ld" => Objective::ClCd,
                            "cpmin" => Objective::Cpmin,
                            "cm" => Objective::Cm,
                            o => return Err(format!("unknown objective '{o}'")),
                        };
                        let goal = match parts.get(1).map(|s| s.to_lowercase()) {
                            None if obj == Objective::Cd => Goal::Minimise,
                            None => Goal::Maximise,
                            Some(g) if g == "max" => Goal::Maximise,
                            Some(g) if g == "min" => Goal::Minimise,
                            Some(g) => Goal::Target { value: g.parse().map_err(|_| format!("bad target '{g}'"))?, tolerance: parts.get(2).map_or(Ok(1e-3), |t| t.parse()).map_err(|_| format!("bad tolerance in '{t}'"))? },
                        };
                        Ok(ObjectiveSpec { objective: obj, enabled: true, goal })
                    })
                    .collect::<Result<_, String>>()?;
            }
            st.validate()?;
            st.analysis.validate()?;
            let spar_opt = st.spar;
            if let JobOutput::Optimise(r) = run_job(mgr, ui, &format!("optimise {}", foil.name), JobKind::Optimise { foil: foil.clone(), settings: st })? {
                // an inviscid foil has no drag
                let ld = |c: &foiley_foil2d::optim::Candidate| if c.cd > 0.0 { c.cl / c.cd } else { 0.0 };
                let best = r.best.as_ref().filter(|c| c.constraints_met()).ok_or("no feasible design satisfied all constraints")?;
                if !best.op_points.is_empty() {
                    print_multipoint_summary(&r, spar_opt);
                } else {
                    println!("# {} evaluations, {} Pareto designs", r.evaluations, r.pareto.len());
                    println!("# base:  see `foiley foil point`; best: CL {:.4} CD {:.5} CL/CD {:.2} Cm {:.4} Cpmin {:.3}", best.cl, best.cd, ld(best), best.cm, best.cpmin);
                }
                let mut f = best.foil.clone();
                f.name = name.unwrap_or_else(|| format!("{} opt", foil.name));
                if let Some(p) = &pareto {
                    let s = if !best.op_points.is_empty() {
                        let mut h = String::from("index,violation,spar_tc");
                        for (k, ev) in best.op_points.iter().enumerate() {
                            h.push(',');
                            h.push_str(&csv_escape(&format!("cd_{k}_{}", ev.label)));
                        }
                        h.push('\n');
                        for (i, c) in r.pareto.iter().enumerate() {
                            h.push_str(&format!("{i},{:.6},{}", c.violation, c.spar_thickness.map(|t| format!("{t:.5}")).unwrap_or_default()));
                            for ev in &c.op_points {
                                h.push_str(&format!(",{:.6}", ev.cd));
                            }
                            h.push('\n');
                        }
                        h
                    } else {
                        let mut s = String::from("index,CL,CD,CL/CD,Cm,Cpmin\n");
                        for (i, c) in r.pareto.iter().enumerate() {
                            s.push_str(&format!("{i},{:.5},{:.6},{:.3},{:.5},{:.4}\n", c.cl, c.cd, ld(c), c.cm, c.cpmin));
                        }
                        s
                    };
                    publish(p, s.as_bytes(), &[&src.project, &src.foil_file(), &out, &save])?;
                }
                if let Some(o) = &out {
                    publish(o, f.to_dat().as_bytes(), &[&src.project, &src.foil_file(), &save, &pareto])?;
                }
                if let Some(path) = &save {
                    let mut save_proj = match preloaded_save.take() {
                        Some(p) => p,
                        None if src.project.as_ref().is_some_and(|pr| same_file(path, pr)) => proj,
                        None => Project::new("cli"),
                    };
                    let mut g = f.clone();
                    g.name = save_proj.unique_foil_name(&g.name);
                    let saved_name = g.name.clone();
                    save_proj.foils.push(g);
                    save_proj.save(path)?;
                    note!("  saved foil '{saved_name}' to {}", path.display());
                }
                if out.is_none() {
                    print!("{}", f.to_dat());
                }
            }
        }
        FoilCmd::Inverse { src, alpha, mode, segment, scale, bump, smooth, iterations, speed_csv, out } => {
            guard_paths(&[&out, &speed_csv], &[&src.project, &src.foil_file()])?;
            use foiley_foil2d::inverse::{modify, InverseMode, ModKind, Modification};
            let proj = load_project(&src.project)?;
            let foil = resolve_foil(&src.foil, &proj)?;
            let mode = if mode.to_lowercase().starts_with('f') { InverseMode::Full } else { InverseMode::Mixed };
            let parts: Vec<&str> = segment.split(',').collect();
            if parts.len() != 3 {
                return Err("--segment must be upper|lower,x_from,x_to".into());
            }
            let upper = parts[0].trim().to_lowercase().starts_with('u');
            let (x0, x1): (f64, f64) = (parts[1].trim().parse().map_err(|_| "bad x_from")?, parts[2].trim().parse().map_err(|_| "bad x_to")?);
            let kind = match (scale, bump, smooth) {
                (Some(f), _, _) => ModKind::Scale(f),
                (_, Some(a), _) => ModKind::Bump(a),
                (_, _, true) => ModKind::Smooth,
                _ => return Err("give --scale, --bump or --smooth".into()),
            };
            let pan = Paneling::default();
            let d0 = match run_job(mgr, ui, "speed distribution", JobKind::Inverse { foil: foil.clone(), alpha, mode, paneling: pan, target: None, iterations })? {
                JobOutput::Inverse(_, d) => d,
                _ => unreachable!(),
            };
            let (t, seg) = modify(&d0, &Modification { x_from: x0, x_to: x1, upper, kind });
            if seg.is_none() {
                return Err("the segment contains fewer than 2 points".into());
            }
            if let JobOutput::Inverse(Some(f), d1) = run_job(mgr, ui, "inverse design", JobKind::Inverse { foil: foil.clone(), alpha, mode, paneling: pan, target: Some((t.clone(), seg)), iterations })? {
                let p = f.props();
                note!("  new foil: t/c {:.2}% at {:.3}, camber {:.2}% at {:.3}, CL {:.4} at {alpha} deg", p.thickness * 100.0, p.x_thickness, p.camber * 100.0, p.x_camber, d1.cl);
                if let Some(path) = speed_csv {
                    let mut s = String::from("x,s,q_initial,q_target\n");
                    for (i, q) in d0.q.iter().enumerate() {
                        s.push_str(&format!("{:.6},{:.6},{:.6},{:.6}\n", d0.x[i], d0.s[i], q, t[i]));
                    }
                    publish(&path, s.as_bytes(), &[&src.project, &src.foil_file(), &out])?;
                }
                match &out {
                    Some(o) => publish(o, f.to_dat().as_bytes(), &[&src.project, &src.foil_file()])?,
                    None => print!("{}", f.to_dat()),
                }
            }
        }
        FoilCmd::Generate { family, name, mut save, out } => {
            let json_in = match &family {
                GenFamily::Cst { json, .. } => json.clone(),
                _ => None,
            };
            guard_paths(&[&out, &save], &[&json_in])?;
            let recipe = gen_recipe(&family)?;
            let f = Foil::from_recipe(&recipe, name.as_deref()).map_err(|e| e.to_string())?;
            if let GenFamily::Kt { exact: Some(list), .. } = &family {
                if let foiley_foil2d::Recipe::KarmanTrefftz(k) = &recipe {
                    note!("  exact inviscid solution (conformal map):");
                    for a in parse_list(list)? {
                        let s = k.exact(a).map_err(|e| e.to_string())?;
                        note!("    alpha {a:>6.2} deg: CL {:.5}  Cm(c/4) {:.5}", s.cl, s.cm);
                    }
                }
            }
            if let Some(path) = save.take() {
                let mut proj = if path.exists() { Project::load(&path)? } else { Project::new("cli") };
                let mut g = f.clone();
                g.name = proj.unique_foil_name(&g.name);
                note!("  added {} to {}", g.name, path.display());
                proj.foils.push(g);
                proj.save(&path)?;
                save = Some(path);
            }
            emit_foil(&f, &out, &[&save, &json_in])?;
        }
        FoilCmd::FitCst { src, order, json, out } => {
            guard_paths(&[&out], &[&src.project, &src.foil_file()])?;
            let proj = load_project(&src.project)?;
            let foil = resolve_foil(&src.foil, &proj)?;
            let (cst, fit) = foiley_foil2d::gen::cst::Cst::fit(&foil, order).map_err(|e| e.to_string())?;
            note!("  {}: CST order {order}, fit error rms {:.2e}, max {:.2e} (chord fractions)", foil.name, fit.rms, fit.max);
            let recipe = foiley_foil2d::Recipe::Cst(cst.clone());
            if json {
                println!("{}", serde_json::to_string_pretty(&recipe).map_err(|e| e.to_string())?);
            } else if out.is_none() {
                let row = |w: &[f64]| w.iter().map(|v| format!("{v:.6}")).collect::<Vec<_>>().join(",");
                println!("upper {}", row(&cst.upper));
                println!("lower {}", row(&cst.lower));
                println!("te    {:.6},{:.6}", cst.te_upper, cst.te_lower);
            }
            if out.is_some() {
                let f = Foil::from_recipe(&recipe, Some(&format!("{} CST{order}", foil.name))).map_err(|e| e.to_string())?;
                emit_foil(&f, &out, &[&src.project, &src.foil_file()])?;
            }
        }
        FoilCmd::Design { src, flap, te_gap, le_radius, thickness, camber, high_points, repanel, normalize, mix, name, out } => {
            guard_paths(&[&out], &[&src.project, &src.foil_file()])?;
            let proj = load_project(&src.project)?;
            let mut f = resolve_foil(&src.foil, &proj)?;
            let e = |r: Result<Foil, foiley_foil2d::FoilError>| r.map_err(|e| e.to_string());
            if normalize {
                f = f.normalized();
            }
            if let Some(m) = mix {
                let (other, t) = m.rsplit_once(',').ok_or("--mix needs FOIL,fraction")?;
                let g = resolve_foil(other, &proj)?;
                let t: f64 = t.trim().parse().map_err(|_| "bad mix fraction")?;
                f = e(Foil::interpolate(&f, &g, t, &f.name.clone()))?;
            }
            if thickness.is_some() || camber.is_some() {
                f = e(f.with_tc(thickness, camber))?;
            }
            if let Some(h) = high_points {
                let v = parse_list(&h)?;
                if v.len() != 2 {
                    return Err("--high-points needs xt,xc".into());
                }
                f = e(f.with_high_points(v[0], v[1]))?;
            }
            if let Some(g) = le_radius {
                let v = parse_list(&g)?;
                f = e(f.with_le_radius(v[0], *v.get(1).unwrap_or(&0.1)))?;
            }
            if let Some(g) = te_gap {
                let v = parse_list(&g)?;
                f = e(f.with_te_gap(v[0], *v.get(1).unwrap_or(&0.8)))?;
            }
            if let Some(fl) = flap {
                let v = parse_list(&fl)?;
                if v.len() != 3 {
                    return Err("--flap needs x/c,y/t,deg".into());
                }
                f = e(f.with_flap(v[0], v[1], v[2]))?;
            }
            if let Some(n) = repanel {
                f = e(f.repaneled(&Paneling { panels: n, ..Default::default() }))?;
            }
            if let Some(n) = name {
                f.name = n;
            }
            let p = f.props();
            note!("  {}: {} points, t/c {:.2}% at {:.3}, camber {:.2}% at {:.3}", f.name, p.points, p.thickness * 100.0, p.x_thickness, p.camber * 100.0, p.x_camber);
            match &out {
                Some(o) => publish(o, f.to_dat().as_bytes(), &[&src.project, &src.foil_file()])?,
                None => print!("{}", f.to_dat()),
            }
        }
    }
    Ok(())
}

pub fn make_batch_cases(res: &[f64], machs: &[f64], ncrits: &[f64]) -> Vec<BatchCase> {
    let mut cases = Vec::with_capacity(res.len() * machs.len() * ncrits.len());
    for &re in res {
        for &mach in machs {
            for &ncrit in ncrits {
                cases.push(BatchCase { re, mach, ncrit });
            }
        }
    }
    cases
}

/// The recipe a `foil generate` command describes.
pub fn gen_recipe(family: &GenFamily) -> Result<foiley_foil2d::Recipe, String> {
    use foiley_foil2d::gen::{cst::Cst, kt::KarmanTrefftz, parsec::Parsec, plate, Recipe};
    let n_nums = |s: &Option<String>, what: &str, n: usize| -> Result<Option<Vec<f64>>, String> {
        match s {
            None => Ok(None),
            Some(t) => {
                let v = parse_list(t)?;
                if v.len() != n {
                    return Err(format!("{what} needs {n} numbers"));
                }
                Ok(Some(v))
            }
        }
    };
    Ok(match family {
        GenFamily::Naca { designation } => Recipe::Naca { designation: designation.clone() },
        GenFamily::Cst { upper, lower, te, class, json } => {
            if let Some(path) = json {
                let text = std::fs::read_to_string(path).map_err(|e| format!("{}: {e}", path.display()))?;
                let v: serde_json::Value = serde_json::from_str(&text).map_err(|e| format!("{}: {e}", path.display()))?;
                return if v.get("family").is_some() {
                    match serde_json::from_value::<Recipe>(v) {
                        Ok(r @ Recipe::Cst(_)) => Ok(r),
                        Ok(_) => Err(format!("{}: not a CST recipe", path.display())),
                        Err(e) => Err(format!("{}: {e}", path.display())),
                    }
                } else {
                    serde_json::from_value::<Cst>(v).map(Recipe::Cst).map_err(|e| format!("{}: {e}", path.display()))
                };
            }
            let mut c = Cst::default();
            if let Some(u) = upper {
                c.upper = parse_list(u)?;
            }
            if let Some(l) = lower {
                c.lower = parse_list(l)?;
            }
            if let Some(v) = n_nums(te, "--te", 2)? {
                (c.te_upper, c.te_lower) = (v[0], v[1]);
            }
            if let Some(v) = n_nums(class, "--class", 2)? {
                (c.n1, c.n2) = (v[0], v[1]);
            }
            Recipe::Cst(c)
        }
        GenFamily::Parsec { rle, upper, lower, te } => {
            let mut p = Parsec::default();
            if let Some(r) = rle {
                p.r_le = *r;
            }
            if let Some(v) = n_nums(upper, "--upper", 3)? {
                (p.x_up, p.z_up, p.zxx_up) = (v[0], v[1], v[2]);
            }
            if let Some(v) = n_nums(lower, "--lower", 3)? {
                (p.x_lo, p.z_lo, p.zxx_lo) = (v[0], v[1], v[2]);
            }
            if let Some(v) = n_nums(te, "--te", 4)? {
                (p.z_te, p.dz_te, p.alpha_te, p.beta_te) = (v[0], v[1], v[2], v[3]);
            }
            Recipe::Parsec(p)
        }
        GenFamily::Kt { x_center, y_center, te_angle, .. } => Recipe::KarmanTrefftz(KarmanTrefftz { x_center: *x_center, y_center: *y_center, te_angle: *te_angle }),
        GenFamily::Plate { thickness, camber, kind, x_camber, te } => Recipe::Plate(plate::Plate {
            trailing_edge: match te.to_lowercase().as_str() {
                "square" | "blunt" => plate::PlateEdge::Square,
                "round" => plate::PlateEdge::Round,
                o => return Err(format!("--te must be square or round, not '{o}'")),
            },
            thickness: *thickness,
            camber: *camber,
            x_camber: *x_camber,
            kind: match kind.to_lowercase().as_str() {
                "arc" | "circular" | "circular-arc" => plate::PlateCamber::CircularArc,
                "parabolic" | "parabola" => plate::PlateCamber::Parabolic,
                o => return Err(format!("--kind must be arc or parabolic, not '{o}'")),
            },
        }),
    })
}

/// Parse `--spar "x/c,min_tc"` (fraction or `%`).
pub fn parse_spar(spec: &str) -> Result<foiley_foil2d::optim::SparConstraint, String> {
    let parts: Vec<&str> = spec.split([',', ':']).map(|t| t.trim()).collect();
    if parts.len() != 2 || parts[0].is_empty() || parts[1].is_empty() {
        return Err("--spar needs x/c,min_tc (e.g. 0.30,0.115 or 0.30,11.5%)".into());
    }
    let sx: f64 = parts[0].parse().map_err(|_| format!("bad spar x/c '{}'", parts[0]))?;
    let mt: f64 = if let Some(pct) = parts[1].strip_suffix('%') {
        pct.trim().parse::<f64>().map_err(|_| format!("bad spar thickness '{}'", parts[1]))? / 100.0
    } else {
        parts[1].parse().map_err(|_| format!("bad spar thickness '{}'", parts[1]))?
    };
    if !sx.is_finite() || !mt.is_finite() {
        return Err("--spar values must be finite".into());
    }
    Ok(foiley_foil2d::optim::SparConstraint { x: sx, min_thickness: mt })
}

/// Resolve a 3D polar with strip results from `proj`.
pub fn select_3d_polar<'a>(proj: &'a Project, spec: Option<&str>) -> Result<&'a PlanePolar, String> {
    let with_strips: Vec<&PlanePolar> = proj.plane_polars.iter().filter(|p| p.points.iter().any(|o| !o.strips.is_empty())).collect();
    if with_strips.is_empty() {
        return Err("no 3D polar with strip results in project".into());
    }
    match spec {
        None => Ok(*with_strips.last().unwrap()),
        Some(s) if s.eq_ignore_ascii_case("auto") => Ok(*with_strips.last().unwrap()),
        Some(s) => {
            let hits: Vec<&PlanePolar> = with_strips.into_iter().filter(|p| p.name == s || format!("{}/{}", p.plane, p.name) == s).collect();
            match hits.len() {
                1 => Ok(hits[0]),
                0 => Err(format!("no 3D polar matching '{s}' with strip results in project")),
                n => {
                    let names: Vec<String> = hits.iter().map(|p| format!("{}/{}", p.plane, p.name)).collect();
                    Err(format!("{n} 3D polars match '{s}' ({}); disambiguate with 'Plane/Polar'", names.join(", ")))
                }
            }
        }
    }
}

/// Pick a wing station on `polar` and extract representative flight regimes.
pub fn extract_3d_station_regimes(
    proj: &Project,
    polar: &PlanePolar,
    wing: usize,
    station: Option<&str>,
) -> Result<(foiley_aero3d::WingStation, Vec<foiley_aero3d::StationPoint>), String> {
    let plane = proj.planes.iter().find(|pl| pl.name == polar.plane);
    let stations = polar.wing_stations(plane, wing);
    if stations.is_empty() {
        return Err(format!("polar '{}' has no stations on wing {wing}", polar.name));
    }
    let chosen = match station {
        Some(st_str) if st_str.trim().ends_with('%') => {
            let pct: f64 = st_str.trim().trim_end_matches('%').trim().parse().map_err(|_| format!("bad --station '{st_str}'"))?;
            if !pct.is_finite() || !(0.0..=100.0).contains(&pct) {
                return Err(format!("--station '{st_str}' percentage must be between 0% and 100%"));
            }
            let frac = pct / 100.0;
            stations
                .iter()
                .filter(|s| s.span_pos >= 0.0)
                .min_by(|a, b| (a.span_frac - frac).abs().total_cmp(&(b.span_frac - frac).abs()))
                .unwrap_or(&stations[stations.len() / 2])
        }
        Some(st_str) => {
            let y: f64 = st_str.trim().parse().map_err(|_| format!("bad --station '{st_str}'"))?;
            if !y.is_finite() {
                return Err(format!("--station '{st_str}' must be a finite span position"));
            }
            stations.iter().min_by(|a, b| (a.span_pos - y).abs().total_cmp(&(b.span_pos - y).abs())).unwrap()
        }
        None => stations
            .iter()
            .filter(|s| s.span_pos >= 0.0)
            .min_by(|a, b| (a.span_frac - 0.45).abs().total_cmp(&(b.span_frac - 0.45).abs()))
            .unwrap_or(&stations[stations.len() / 2]),
    }
    .clone();
    let regimes = polar.pick_flight_regimes(wing, chosen.span_pos);
    if regimes.is_empty() {
        return Err(format!("could not extract valid operating points from 3D polar '{}' at y = {:.3} m", polar.name, chosen.span_pos));
    }
    Ok((chosen, regimes))
}

/// Parse `--op "[label:]Re:CL[:goal[:weight]]"`.
pub fn parse_op_point(spec: &str) -> Result<foiley_foil2d::optim::OperatingPoint, String> {
    use foiley_foil2d::optim::{DragGoal, OperatingPoint};
    let parts: Vec<&str> = spec.split(':').map(|t| t.trim()).collect();
    if parts.len() < 2 {
        return Err(format!("--op '{spec}' needs [label:]Re:CL[:min|max-orig|<=CD|=CD[:weight]]"));
    }
    let (label, rest) = if parts[0].parse::<f64>().is_ok() {
        (String::new(), &parts[..])
    } else {
        (parts[0].to_string(), &parts[1..])
    };
    if rest.len() < 2 || rest.len() > 4 {
        return Err(format!("--op '{spec}' needs [label:]Re:CL[:min|max-orig|<=CD|=CD[:weight]] (got {} trailing fields)", rest.len()));
    }
    let re: f64 = rest[0].parse().map_err(|_| format!("bad Reynolds number '{}' in --op '{spec}'", rest[0]))?;
    let cl: f64 = rest[1].parse().map_err(|_| format!("bad target CL '{}' in --op '{spec}'", rest[1]))?;
    if !re.is_finite() || !cl.is_finite() {
        return Err(format!("Re and CL in --op '{spec}' must be finite"));
    }
    let goal = match rest.get(2).map(|s| s.to_lowercase()) {
        None => DragGoal::Minimise,
        Some(g) if g.is_empty() || g == "min" || g == "minimise" || g == "minimize" || g == "min-drag" => DragGoal::Minimise,
        Some(g) if g == "max-orig" || g == "<=orig" || g == "<=original" || g == "orig" || g == "keep" => DragGoal::AtMostOriginal,
        Some(g) if g.starts_with("<=") => DragGoal::AtMost { cd: g[2..].trim().parse().map_err(|_| format!("bad max CD '{g}'"))? },
        Some(g) if g.starts_with('=') => DragGoal::Target { cd: g[1..].trim().parse().map_err(|_| format!("bad target CD '{g}'"))? },
        Some(g) if g.starts_with("target=") => DragGoal::Target { cd: g[7..].trim().parse().map_err(|_| format!("bad target CD '{g}'"))? },
        Some(g) => return Err(format!("unknown drag goal '{g}' in --op '{spec}' (use min, max-orig, <=CD or =CD)")),
    };
    let weight: f64 = match rest.get(3) {
        Some(w) if !w.is_empty() => w.parse().map_err(|_| format!("bad weight '{w}' in --op '{spec}'"))?,
        _ => 1.0,
    };
    if !weight.is_finite() {
        return Err(format!("weight in --op '{spec}' must be finite"));
    }
    Ok(OperatingPoint { label, enabled: true, re, cl, goal, weight })
}

pub fn print_multipoint_summary(r: &foiley_foil2d::optim::OptimResult, spar: Option<foiley_foil2d::optim::SparConstraint>) {
    note!("  {} evaluations, {} Pareto design(s)", r.evaluations, r.pareto.len());
    note!("  {:14} {:>9} {:>7} {:>11} {:>9} {:>9} {:>16} {:>7}", "Point", "Re", "CL", "Goal", "Orig CD", "Cand CD", "Delta", "alpha");
    let base_ops = r.baseline.as_ref().map(|b| b.op_points.as_slice()).unwrap_or(&[]);
    let cand = r.best.as_ref();
    let cand_ops = cand.map(|c| c.op_points.as_slice()).unwrap_or(&[]);
    for i in 0..base_ops.len().max(cand_ops.len()) {
        let (bo, co) = (base_ops.get(i), cand_ops.get(i));
        let lbl = co.or(bo).map(|e| e.label.as_str()).unwrap_or("-");
        let re = co.or(bo).map(|e| e.re).unwrap_or(0.0);
        let cl = co.or(bo).map(|e| e.target_cl).unwrap_or(0.0);
        let goal = co.or(bo).map(|e| e.goal.label()).unwrap_or("-");
        let o_str = bo.filter(|b| b.converged).map(|b| format!("{:.5}", b.cd)).unwrap_or_else(|| "-".into());
        let c_str = co.filter(|c| c.converged).map(|c| format!("{:.5}", c.cd)).unwrap_or_else(|| "-".into());
        let d_str = match (bo, co) {
            (Some(b), Some(c)) if b.converged && c.converged && b.cd > 1e-9 => format!("{:+.5} ({:+.1}%)", c.cd - b.cd, (c.cd - b.cd) / b.cd * 100.0),
            _ => "-".into(),
        };
        let a_str = co.filter(|c| c.converged).map(|c| format!("{:.2}°", c.alpha)).unwrap_or_else(|| "-".into());
        note!("  {:14} {:>9.0} {:>7.3} {:>11} {:>9} {:>9} {:>16} {:>7}", lbl, re, cl, goal, o_str, c_str, d_str, a_str);
    }
    if let Some(sp) = spar {
        if let (Some(b), Some(c)) = (r.baseline.as_ref().and_then(|b| b.spar_thickness), cand.and_then(|c| c.spar_thickness)) {
            note!(
                "  spar t/c @ x/c {:.2}: orig {:.2}% -> cand {:.2}% (min {:.2}% {})",
                sp.x, b * 100.0, c * 100.0, sp.min_thickness * 100.0, if c + 1e-6 >= sp.min_thickness { "OK" } else { "TOO THIN" }
            );
        }
    }
}
