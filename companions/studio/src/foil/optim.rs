//! Foil optimiser (MOPSO / genetic) panel and its results.

use super::*;

impl App {
    /// Currently displayed optimiser result (live running partial or finished
    /// result) paired with the frozen metadata of the job that produced it.
    pub(crate) fn live_optim(&self) -> Option<(OptimResult, OptimRunMeta)> {
        if let Some((id, meta)) = &self.fui.opt_job {
            if let Some(r) = self.jobs.get(*id).and_then(|j| j.partial.lock().unwrap().optim.clone()) {
                return Some((r, meta.clone()));
            }
        }
        self.fui.opt_result.clone()
    }

    pub(crate) fn save_optim_candidate(&mut self, cand: &Candidate, base_name: &str) -> String {
        self.snapshot_foil_geometry();
        let desired = if self.fui.opt_save_name.trim().is_empty() {
            format!("{base_name} opt")
        } else {
            self.fui.opt_save_name.trim().to_string()
        };
        let name = self.project.unique_foil_name(&desired);
        let mut f = cand.foil.clone();
        f.name = name.clone();
        if !cand.op_points.is_empty() {
            let summary: Vec<String> = cand.op_points.iter().map(|e| format!("{} CD {:.5}", e.label, e.cd)).collect();
            f.note = format!("optimised from {base_name}: {}", summary.join(", "));
        } else {
            f.note = format!("optimised from {base_name}: CL {:.3} CD {:.5}", cand.cl, cand.cd);
        }
        self.project.foils.push(f);
        self.fui.opt_save_name = self.project.unique_foil_name(&format!("{base_name} opt"));
        name
    }

    /// Check whether `origin` still points to a valid source plane, wing,
    /// matching wing section foil, and 3D polar definition.
    pub(crate) fn validate_rerun_origin(&self, origin: &SectionOptimOrigin, base_name: &str) -> Result<(foiley_aero3d::Plane, foiley_aero3d::PlanePolarDef, usize, String), String> {
        let source_plane = self
            .project
            .planes
            .iter()
            .find(|p| p.name == origin.plane)
            .cloned()
            .ok_or_else(|| format!("source plane '{}' is no longer in the project", origin.plane))?;
        let source_polar = self.project.plane_polars.iter().find(|p| p.plane == origin.plane && p.name == origin.polar_name);
        let def = source_polar
            .and_then(|p| p.def.clone())
            .or_else(|| origin.polar_def.clone())
            .ok_or_else(|| format!("source 3D polar '{}' definition is no longer available", origin.polar_name))?;
        let target_wing = if def.method == foiley_aero3d::Method::Llt && origin.wing == 0 {
            source_plane.wings.iter().position(|w| w.kind == foiley_aero3d::WingKind::Main).unwrap_or(0)
        } else {
            origin.wing
        };
        let wing = source_plane
            .wings
            .get(target_wing)
            .ok_or_else(|| format!("wing {} no longer exists on '{}'", target_wing, source_plane.name))?;
        let target_foil = if origin.foil.is_empty() { base_name.to_string() } else { origin.foil.clone() };
        let has_match = wing.sections.iter().any(|sec| sec.foil_right == target_foil || sec.foil_left == target_foil);
        if !has_match {
            return Err(format!("wing '{}' on '{}' no longer uses foil '{}'", wing.name, source_plane.name, target_foil));
        }
        Ok((source_plane, def, target_wing, target_foil))
    }

    /// Save the candidate as a new foil, duplicate the source 3D plane using that
    /// foil on the optimised wing, keep the original 3D polar visible, and rerun
    /// the same 3D analysis with matching transition settings so whole-aircraft
    /// performance can be compared directly.
    pub(crate) fn save_and_rerun_3d_study(&mut self, cand: &Candidate, meta: &OptimRunMeta) {
        if !cand.constraints_met() {
            self.notify("candidate violates a drag cap or spar constraint and cannot be saved for rerun", true);
            return;
        }
        let Some(origin) = meta.origin.clone() else {
            self.notify("no source 3D study linked to this run; save the foil and assign it in Plane design", true);
            return;
        };
        let (source_plane, def, target_wing, target_foil) = match self.validate_rerun_origin(&origin, &meta.base_foil) {
            Ok(v) => v,
            Err(e) => {
                self.notify(e, true);
                return;
            }
        };

        let new_foil = self.save_optim_candidate(cand, &meta.base_foil);
        let mut new_plane = source_plane.clone();
        new_plane.name = self.project.unique_plane_name(&format!("{} ({new_foil})", source_plane.name));

        let mut swapped = 0usize;
        if let Some(w) = new_plane.wings.get_mut(target_wing) {
            for sec in &mut w.sections {
                if sec.foil_right == target_foil {
                    sec.foil_right = new_foil.clone();
                    swapped += 1;
                }
                if sec.foil_left == target_foil {
                    sec.foil_left = new_foil.clone();
                    swapped += 1;
                }
            }
        }
        if swapped == 0 {
            self.notify(format!("no wing section matched '{target_foil}'"), true);
            return;
        }
        self.project.planes.push(new_plane.clone());
        self.sel_plane = self.project.planes.len() - 1;
        // Keep the original 3D polar visible for direct comparison on every plot.
        if self.project.plane_polars.iter().any(|p| p.plane == origin.plane && p.name == origin.polar_name) {
            self.pui.visible.insert((origin.plane.clone(), origin.polar_name.clone()));
        }
        let mut foil_defaults = HashMap::new();
        if let Some(src_an) = origin.source_analysis.clone() {
            foil_defaults.insert(new_foil.clone(), src_an);
        }
        let auto_polars = self.pui.auto_polars.max(6);
        let def_name = if def.name.is_empty() { def.auto_name() } else { def.name.clone() };
        self.module = crate::Module::PlaneAnalysis;
        self.notify(format!("saved '{new_foil}' -> rerunning {def_name} on '{}'", new_plane.name), false);
        self.run_3d_with_def(&new_plane, def, auto_polars, &foil_defaults);
    }

    pub(crate) fn optimiser_ui(
        &mut self,
        ui: &mut egui::Ui,
        foil: &Foil,
        preview: &mut Option<Result<Foil, String>>,
        save_new_cand: &mut Option<(Candidate, OptimRunMeta)>,
        save_and_rerun: &mut Option<(Candidate, OptimRunMeta)>,
    ) {
        hint(ui, "Optimise the foil shape with XFoil across one or several operating points (Re, target CL) with drag goals and a spar thickness floor. Every evaluation runs in the background.");

        // Mode toggle: Operating-point table (multi-point) vs Single alpha
        let prev_mp = self.fui.opt_multipoint;
        ui.horizontal(|ui| {
            ui.selectable_value(&mut self.fui.opt_multipoint, true, "Operating points");
            ui.selectable_value(&mut self.fui.opt_multipoint, false, "Single alpha");
        });
        if self.fui.opt_multipoint != prev_mp {
            if self.fui.opt_multipoint {
                self.fui.opt.operating_points = if self.fui.opt_points_saved.is_empty() {
                    OptimSettings::default_operating_points()
                } else {
                    std::mem::take(&mut self.fui.opt_points_saved)
                };
            } else {
                self.fui.opt_points_saved = std::mem::take(&mut self.fui.opt.operating_points);
            }
        }

        // "Use points from 3D analysis" panel
        if self.fui.opt_multipoint {
            self.picker_3d_ui(ui);
        }

        // Operating-point table (multi-point mode)
        if self.fui.opt_multipoint {
            ui.add_space(4.0);
            ui.label(RichText::new("Operating points").strong());
            let mut remove_row: Option<usize> = None;
            egui::ScrollArea::horizontal().id_salt("opt_table_scroll").show(ui, |ui| {
                egui::Grid::new("opt_pts").striped(true).spacing([4.0, 3.0]).show(ui, |ui| {
                    for h in ["", "Point", "Re", "CL", "Drag goal", "Wt", ""] {
                        ui.label(RichText::new(h).small().strong());
                    }
                    ui.end_row();
                    let n = self.fui.opt.operating_points.len();
                    for (i, op) in self.fui.opt.operating_points.iter_mut().enumerate() {
                        ui.checkbox(&mut op.enabled, "");
                        ui.add(egui::TextEdit::singleline(&mut op.label).desired_width(68.0).hint_text(format!("OP {}", i + 1)));
                        let re_sp = (op.re * 0.01).max(100.0);
                        ui.add(egui::DragValue::new(&mut op.re).speed(re_sp).range(1.001e3..=1e8).max_decimals(0));
                        ui.add(egui::DragValue::new(&mut op.cl).speed(0.01).range(-3.0..=3.5).fixed_decimals(3));
                        ui.horizontal(|ui| {
                            let mut gi = match op.goal {
                                DragGoal::Minimise => 0,
                                DragGoal::AtMostOriginal => 1,
                                DragGoal::AtMost { .. } => 2,
                                DragGoal::Target { .. } => 3,
                            };
                            if widgets::pick(ui, &format!("dgoal{i}"), &mut gi, &["minimise", "<= original", "<= max CD", "target CD"]) {
                                op.goal = match gi {
                                    0 => DragGoal::Minimise,
                                    1 => DragGoal::AtMostOriginal,
                                    2 => DragGoal::AtMost { cd: 0.012 },
                                    _ => DragGoal::Target { cd: 0.008 },
                                };
                            }
                            match &mut op.goal {
                                DragGoal::AtMost { cd } | DragGoal::Target { cd } => {
                                    ui.add(egui::DragValue::new(cd).speed(0.0001).range(0.0005..=0.5).fixed_decimals(5));
                                }
                                _ => {}
                            }
                        });
                        ui.add(egui::DragValue::new(&mut op.weight).speed(0.1).range(0.1..=20.0).fixed_decimals(1));
                        if n > 1 && ui.small_button("x").on_hover_text("remove row").clicked() {
                            remove_row = Some(i);
                        } else {
                            ui.label("");
                        }
                        ui.end_row();
                    }
                });
            });
            if let Some(i) = remove_row {
                self.fui.opt.operating_points.remove(i);
            }
            ui.horizontal(|ui| {
                if ui.small_button("+ Add point").clicked() {
                    let next = self.fui.opt.operating_points.last().cloned().unwrap_or_default();
                    self.fui.opt.operating_points.push(OperatingPoint { label: String::new(), ..next });
                }
                if ui.small_button("Glider defaults").on_hover_text("slow flight (<= orig), cruise (min), fast glide (min)").clicked() {
                    self.fui.opt.operating_points = OptimSettings::default_operating_points();
                    self.fui.opt_3d_origin = None;
                }
            });
        }

        // Minimum thickness at spar
        ui.add_space(4.0);
        let mut spar_on = self.fui.opt.spar.is_some();
        if ui.checkbox(&mut spar_on, RichText::new("Minimum thickness at spar").strong()).on_hover_text("reject candidates thinner than this at the spar chord station before calling XFoil").changed() {
            if spar_on {
                let cur = foil.thickness_at(0.30);
                let min_t = default_spar_min(cur);
                self.fui.opt.spar = Some(SparConstraint { x: 0.30, min_thickness: min_t });
            } else {
                self.fui.opt.spar = None;
            }
        }
        if let Some(sp) = &mut self.fui.opt.spar {
            let cur_t = foil.thickness_at(sp.x);
            egui::Grid::new("opt_spar").num_columns(2).show(ui, |ui| {
                num(ui, "  spar x/c", &mut sp.x, 0.01, 0.05..=0.80, "chordwise spar location");
                let mut min_pct = sp.min_thickness * 100.0;
                if num_u(ui, "  min thickness", &mut min_pct, 0.1, 0.5..=35.0, " %c", "minimum airfoil thickness t/c at spar x/c") {
                    sp.min_thickness = min_pct / 100.0;
                }
            });
            ui.horizontal(|ui| {
                hint(ui, &format!("{} thickness at x/c {:.2}: {:.2}%", foil.name, sp.x, cur_t * 100.0));
                if cur_t > 0.005 && ui.small_button("match").on_hover_text("set minimum thickness to the current foil's thickness at this spar station").clicked() {
                    sp.min_thickness = ((cur_t * 1000.0).floor() / 1000.0).max(0.005);
                }
            });
            if sp.min_thickness > cur_t + 1e-4 {
                ui.label(RichText::new("current foil is thinner than the spar floor (click 'match' or lower min thickness)").small().color(Color32::from_rgb(235, 165, 70)));
            }
        }

        ui.separator();
        let o = &mut self.fui.opt;
        ui.horizontal(|ui| {
            ui.selectable_value(&mut o.algorithm, Algorithm::Mopso, "particle swarm (MOPSO)");
            ui.selectable_value(&mut o.algorithm, Algorithm::Genetic, "genetic");
        });
        ui.horizontal(|ui| {
            ui.label("shape variables");
            ui.selectable_value(&mut o.parameterization, Parameterization::Cst, "CST weights");
            ui.selectable_value(&mut o.parameterization, Parameterization::HicksHenne, "Hicks-Henne bumps");
        });
        egui::Grid::new("opt").num_columns(2).show(ui, |ui| {
            if !self.fui.opt_multipoint {
                num(ui, "alpha (deg)", &mut o.alpha, 0.1, -10.0..=20.0, "operating point angle of attack");
                let sp = o.analysis.re * 0.01;
                num(ui, "Reynolds", &mut o.analysis.re, sp, 1e4..=1e8, "");
            }
            num(ui, "Ncrit", &mut o.analysis.ncrit, 0.1, 0.5..=15.0, "");
            num(ui, "Mach", &mut o.analysis.mach, 0.01, 0.0..=0.8, "");
            int(ui, "population", &mut o.population, 4..=100, "candidates per iteration (8-16 recommended)");
            int(ui, "iterations", &mut o.iterations, 1..=500, "");
            if o.parameterization == Parameterization::Cst {
                int(ui, "CST order", &mut o.cst_order, 1..=12, "order + 1 weight changes on each surface");
                num(ui, "max weight change", &mut o.cst_max_delta, 0.002, 0.002..=0.3, "largest change of a CST weight (0.05 moves a 12% section by roughly 0.5% of chord)");
            } else {
                int(ui, "bumps per side", &mut o.bumps_per_side, 1..=10, "Hicks-Henne functions on each surface");
                num(ui, "max bump (c)", &mut o.max_amplitude, 0.001, 0.0005..=0.05, "maximum bump amplitude, fraction of chord");
            }
            let mut fl = o.flap.is_some();
            if check(ui, "optimise a TE flap angle", &mut fl, "adds the flap deflection as a design variable") {
                o.flap = if fl { Some((0.0, 10.0)) } else { None };
            }
            if let Some((a, b)) = &mut o.flap {
                num(ui, "  flap min (deg)", a, 0.5, -30.0..=30.0, "");
                num(ui, "  flap max (deg)", b, 0.5, -30.0..=30.0, "");
            }
        });
        // Trips, bottom Ncrit and wake are inherited from a 3D station's polar but have
        // no control here; show them whenever they differ from the defaults.
        let d = AnalysisSettings::default();
        let a = &o.analysis;
        let hidden_changed = a.ncrit_bot.is_some()
            || a.xtr_top != d.xtr_top
            || a.xtr_bot != d.xtr_bot
            || a.wake_length != d.wake_length
            || a.wake_dissipation != d.wake_dissipation;
        if hidden_changed {
            let nb = a.ncrit_bot.map(|n| format!("Ncrit bottom {n:.1}, ")).unwrap_or_default();
            let text = format!("inherited from 3D polar: {nb}trips x/c {:.2}/{:.2}, wake {:.2}/{:.2}", a.xtr_top, a.xtr_bot, a.wake_length, a.wake_dissipation);
            ui.horizontal(|ui| {
                ui.label(RichText::new(text).weak());
                if ui.small_button("reset").on_hover_text("restore free transition and default wake").clicked() {
                    o.analysis.ncrit_bot = d.ncrit_bot;
                    o.analysis.xtr_top = d.xtr_top;
                    o.analysis.xtr_bot = d.xtr_bot;
                    o.analysis.wake_length = d.wake_length;
                    o.analysis.wake_dissipation = d.wake_dissipation;
                }
            });
        }

        if !self.fui.opt_multipoint {
            ui.label(RichText::new("objectives").strong());
            for (k, spec) in self.fui.opt.objectives.iter_mut().enumerate() {
                ui.horizontal(|ui| {
                    ui.checkbox(&mut spec.enabled, spec.objective.label());
                    let mut gi = match spec.goal {
                        Goal::Minimise => 0,
                        Goal::Maximise => 1,
                        Goal::Target { .. } => 2,
                    };
                    if widgets::pick(ui, &format!("goal{k}"), &mut gi, &["minimise", "maximise", "target"]) {
                        spec.goal = match gi {
                            0 => Goal::Minimise,
                            1 => Goal::Maximise,
                            _ => Goal::Target { value: 0.0, tolerance: 1e-3 },
                        };
                    }
                    if let Goal::Target { value, tolerance } = &mut spec.goal {
                        ui.add(egui::DragValue::new(value).speed(0.001).prefix("= "));
                        ui.add(egui::DragValue::new(tolerance).speed(0.0001).prefix("+/- "));
                    }
                });
            }
        }

        let running = self.fui.opt_job.as_ref().and_then(|(id, _)| self.jobs.get(*id)).map(|j| !j.status().is_finished()).unwrap_or(false);
        ui.add_enabled_ui(!running, |ui| {
            if ui.button(RichText::new("Run optimiser").strong()).clicked() {
                let st = self.fui.opt.clone();
                if let Err(e) = st.validate().and_then(|_| st.analysis.validate()) {
                    self.notify(e, true);
                } else {
                    if self.fui.opt_save_name.trim().is_empty() {
                        self.fui.opt_save_name = self.project.unique_foil_name(&format!("{} opt", foil.name));
                    }
                    let enabled_ops = st.enabled_operating_points();
                    let obj_ops: Vec<_> = enabled_ops.iter().filter(|o| !o.goal.is_cap()).collect();
                    let all_target_goals = !obj_ops.is_empty() && obj_ops.iter().all(|o| matches!(o.goal, DragGoal::Target { .. }));
                    // Only attach the 3D origin if this run actually optimises the linked station's foil.
                    let origin = self
                        .fui
                        .opt_3d_origin
                        .clone()
                        .filter(|orig| orig.foil.is_empty() || orig.foil == foil.name);
                    let meta = OptimRunMeta {
                        base_foil: foil.name.clone(),
                        spar: st.spar,
                        origin,
                        all_target_goals,
                    };
                    let k = JobKind::Optimise { foil: foil.clone(), settings: st };
                    let j = self.jobs.submit(format!("optimise {}", foil.name), k);
                    self.fui.opt_job = Some((j.id, meta.clone()));
                    self.fui.opt_result = None;
                    self.fui.opt_sel_pareto = None;
                    self.track_job(j.id, Pending::Optimise { id: j.id, meta: Box::new(meta) });
                }
            }
        });

        let live = self.live_optim();
        if let Some((r, meta)) = live {
            if let Some(cand) = selected_optim_candidate(&r, self.fui.opt_sel_pareto).cloned() {
                ui.separator();
                if cand.op_points.is_empty() {
                    ui.label(format!("best: CL {:.4}  CD {:.5}  CL/CD {:.1}  Cm {:.4}  ({} evals, {} Pareto)", cand.cl, cand.cd, cand.cl / cand.cd.max(1e-12), cand.cm, r.evaluations, r.pareto.len()));
                } else {
                    ui.label(format!("{} evals, {} Pareto (from {}) — see comparison table", r.evaluations, r.pareto.len(), meta.base_foil));
                }
                if self.fui.opt_save_name.trim().is_empty() {
                    self.fui.opt_save_name = self.project.unique_foil_name(&format!("{} opt", meta.base_foil));
                }
                ui.horizontal_wrapped(|ui| {
                    ui.add(egui::TextEdit::singleline(&mut self.fui.opt_save_name).desired_width(130.0).hint_text("new foil name"));
                    if ui.button("Save as new foil").on_hover_text("add the candidate airfoil to the project").clicked() {
                        *save_new_cand = Some((cand.clone(), meta.clone()));
                    }
                    if ui.button("Preview").on_hover_text("show the candidate as the orange preview").clicked() {
                        let mut f = cand.foil.clone();
                        f.note = format!("optimised candidate (CL {:.3} CD {:.5})", cand.cl, cand.cd);
                        *preview = Some(Ok(f));
                    }
                });
                if let Some(origin) = &meta.origin {
                    match self.validate_rerun_origin(origin, &meta.base_foil) {
                        Ok(_) => {
                            if ui
                                .button(RichText::new("Save foil & rerun 3D study").strong())
                                .on_hover_text(format!("save as a new foil, duplicate '{}' with it on '{}', and rerun '{}' alongside the original polar", origin.plane, origin.wing_name, origin.polar_name))
                                .clicked()
                            {
                                *save_and_rerun = Some((cand, meta));
                            }
                        }
                        Err(reason) => {
                            ui.add_enabled(false, egui::Button::new("Save foil & rerun 3D study")).on_disabled_hover_text(reason);
                        }
                    }
                }
            } else if !running {
                ui.separator();
                ui.label(RichText::new("No candidate satisfied all drag caps and spar constraints.").small().color(Color32::from_rgb(235, 90, 75)));
            }
        }
    }

    /// Bottom central panel for optimiser results: original-vs-candidate drag
    /// comparison table (every operating-point row + spar thickness) alongside
    /// the iteration convergence history plot.
    pub(crate) fn optim_results_panel(&mut self, ui: &mut egui::Ui, r: &OptimResult, meta: &OptimRunMeta, w: f32, hh: f32) {
        let is_multi = r.baseline.as_ref().is_some_and(|b| !b.op_points.is_empty())
            || r.best.as_ref().is_some_and(|b| !b.op_points.is_empty());

        if !is_multi {
            ui.allocate_ui_with_layout(egui::vec2(w, hh), egui::Layout::top_down(egui::Align::LEFT), |ui| {
                ui.label(RichText::new("Optimiser: best score per iteration").strong());
                Plot::new("opthist").height((hh - 24.0).max(80.0)).x_axis_label("iteration").show(ui, |pu| {
                    let pts: Vec<[f64; 2]> = r.history.iter().map(|(i, v)| [*i as f64, *v]).collect();
                    pu.line(Line::new("best", PlotPoints::from(pts.clone())).color(series_color(2)));
                    pu.points(Points::new("best", PlotPoints::from(pts)).radius(3.0_f32).color(series_color(2)));
                });
            });
            return;
        }

        let cand = selected_optim_candidate(r, self.fui.opt_sel_pareto);
        let table_w = (w * 0.64).clamp(260.0, (w - 140.0).max(260.0));
        let plot_w = (w - table_w - 10.0).max(120.0);

        ui.allocate_ui_with_layout(egui::vec2(table_w, hh), egui::Layout::top_down(egui::Align::LEFT), |ui| {
            ui.horizontal(|ui| {
                ui.label(RichText::new("Original vs candidate drag").strong());
                if r.pareto.len() > 1 {
                    let cur_label = match self.fui.opt_sel_pareto {
                        None => "best compromise".into(),
                        Some(i) => format!("Pareto #{}", i + 1),
                    };
                    egui::ComboBox::from_id_salt("opt_pareto_pick").width(120.0).selected_text(cur_label).show_ui(ui, |ui| {
                        ui.selectable_value(&mut self.fui.opt_sel_pareto, None, "best compromise");
                        for i in 0..r.pareto.len() {
                            ui.selectable_value(&mut self.fui.opt_sel_pareto, Some(i), format!("Pareto #{}", i + 1));
                        }
                    });
                }
                match cand {
                    Some(c) if c.constraints_met() => {
                        let base_ops = r.baseline.as_ref().map(|b| b.op_points.as_slice()).unwrap_or(&[]);
                        let all_improved_or_met = c.op_points.iter().enumerate().all(|(i, ev)| {
                            let bo = base_ops.get(i);
                            ev.meets_goal(bo).unwrap_or(true)
                                && match ev.goal {
                                    DragGoal::Minimise => bo.filter(|o| o.converged).is_none_or(|o| ev.cd <= o.cd + 1e-7),
                                    _ => true,
                                }
                        });
                        let badge = if all_improved_or_met { "all goals met" } else { "constraints met" };
                        ui.label(RichText::new(badge).small().color(Color32::from_rgb(80, 195, 100)));
                    }
                    Some(_) => {
                        ui.label(RichText::new("drag cap violated").small().color(Color32::from_rgb(235, 130, 60)));
                    }
                    None => {
                        ui.label(RichText::new("no feasible design").small().color(Color32::from_rgb(235, 90, 75)));
                    }
                }
            });
            let scroll_h = ui.available_height().max(80.0);
            egui::ScrollArea::both().id_salt("opt_cmp_scroll").max_height(scroll_h).show(ui, |ui| {
                let base_ops = r.baseline.as_ref().map(|b| b.op_points.as_slice()).unwrap_or(&[]);
                let cand_ops = cand.map(|c| c.op_points.as_slice()).unwrap_or(&[]);
                let nrows = base_ops.len().max(cand_ops.len());
                egui::Grid::new("opt_cmp_grid").striped(true).spacing([10.0, 4.0]).show(ui, |ui| {
                    for h in ["Point", "Re", "CL", "Goal", "Original CD", "Candidate CD", "Delta", "alpha"] {
                        ui.label(RichText::new(h).small().strong());
                    }
                    ui.end_row();
                    for i in 0..nrows {
                        let bo = base_ops.get(i);
                        let co = cand_ops.get(i);
                        let lbl = co.or(bo).map(|e| e.label.as_str()).unwrap_or("-");
                        let re = co.or(bo).map(|e| e.re).unwrap_or(0.0);
                        let cl = co.or(bo).map(|e| e.target_cl).unwrap_or(0.0);
                        let goal = co.or(bo).map(|e| e.goal).unwrap_or(DragGoal::Minimise);
                        ui.label(lbl);
                        ui.monospace(format!("{re:.0}"));
                        ui.monospace(format!("{cl:.3}"));
                        let goal_txt = match goal {
                            DragGoal::Minimise => "minimise".into(),
                            DragGoal::AtMostOriginal => "<= orig".into(),
                            DragGoal::AtMost { cd } => format!("<= {cd:.5}"),
                            DragGoal::Target { cd } => format!("= {cd:.5}"),
                        };
                        ui.label(RichText::new(goal_txt).small());
                        match bo {
                            Some(b) if b.converged => ui.monospace(format!("{:.5}", b.cd)),
                            _ => ui.label("-"),
                        };
                        match co {
                            Some(c) if c.converged => ui.monospace(format!("{:.5}", c.cd)),
                            _ => ui.label("-"),
                        };
                        match (bo, co) {
                            (Some(b), Some(c)) if b.converged && c.converged && b.cd > 1e-9 => {
                                let d = c.cd - b.cd;
                                let pct = d / b.cd * 100.0;
                                let met = c.meets_goal(Some(b)).unwrap_or(true);
                                let col = if !met {
                                    Color32::from_rgb(235, 90, 75)
                                } else if d < -1e-6 {
                                    Color32::from_rgb(80, 195, 100)
                                } else if d > 1e-6 {
                                    Color32::from_rgb(235, 165, 70)
                                } else {
                                    ui.visuals().text_color()
                                };
                                ui.label(RichText::new(format!("{d:+.5} ({pct:+.1}%)")).monospace().color(col));
                            }
                            _ => {
                                ui.label("-");
                            }
                        }
                        match co {
                            Some(c) if c.converged => ui.monospace(format!("{:.2}°", c.alpha)),
                            _ => ui.label("-"),
                        };
                        ui.end_row();
                    }
                });
                if let Some(sp) = meta.spar {
                    let bt = r.baseline.as_ref().and_then(|b| b.spar_thickness);
                    let ct = cand.and_then(|c| c.spar_thickness);
                    match (bt, ct) {
                        (Some(b), Some(c)) => {
                            let ok = c + 1e-6 >= sp.min_thickness;
                            let col = if ok { Color32::from_rgb(80, 195, 100) } else { Color32::from_rgb(235, 90, 75) };
                            ui.add_space(4.0);
                            ui.label(
                                RichText::new(format!(
                                    "Spar thickness at x/c {:.2}: original {:.2}%  ->  candidate {:.2}%  (min {:.2}% {})",
                                    sp.x,
                                    b * 100.0,
                                    c * 100.0,
                                    sp.min_thickness * 100.0,
                                    if ok { "OK" } else { "TOO THIN" }
                                ))
                                .small()
                                .color(col),
                            );
                        }
                        (Some(b), None) => {
                            ui.add_space(4.0);
                            ui.label(
                                RichText::new(format!(
                                    "Spar thickness at x/c {:.2}: original {:.2}% (min {:.2}%)",
                                    sp.x,
                                    b * 100.0,
                                    sp.min_thickness * 100.0,
                                ))
                                .small(),
                            );
                        }
                        _ => {}
                    }
                }
            });
        });

        ui.allocate_ui_with_layout(egui::vec2(plot_w, hh), egui::Layout::top_down(egui::Align::LEFT), |ui| {
            let title = if meta.all_target_goals { "Target CD error (normalised)" } else { "Weighted CD / original" };
            ui.label(RichText::new(title).strong());
            let plot_h = ui.available_height().max(80.0);
            Plot::new("opthist").height(plot_h).x_axis_label("iteration").show(ui, |pu| {
                let pts: Vec<[f64; 2]> = r.history.iter().filter(|(_, v)| v.is_finite()).map(|(i, v)| [*i as f64, *v]).collect();
                if !meta.all_target_goals {
                    pu.hline(egui_plot::HLine::new("original", 1.0).color(Color32::GRAY).style(egui_plot::LineStyle::dashed_dense()));
                }
                pu.line(Line::new("best", PlotPoints::from(pts.clone())).color(series_color(2)));
                pu.points(Points::new("best", PlotPoints::from(pts)).radius(3.0_f32).color(series_color(2)));
            });
        });
    }
}

pub(crate) fn selected_optim_candidate(r: &OptimResult, sel: Option<usize>) -> Option<&Candidate> {
    sel.and_then(|i| r.pareto.get(i)).or(r.best.as_ref()).filter(|c| c.constraints_met())
}
