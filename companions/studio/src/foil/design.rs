//! Foil design module: generators, geometry modifications and previews.

use super::*;

impl App {
    pub(crate) fn selected_foil(&self) -> Option<Foil> {
        self.sel_foil.as_ref().and_then(|n| self.project.foil(n)).cloned()
    }

    pub(crate) fn foil_picker(&mut self, ui: &mut egui::Ui) {
        let names: Vec<String> = self.project.foils.iter().map(|f| f.name.clone()).collect();
        egui::ComboBox::from_id_salt("foilpick").width(220.0).selected_text(self.sel_foil.clone().unwrap_or_else(|| "(no foil)".into())).show_ui(ui, |ui| {
            for n in names {
                if ui.selectable_label(self.sel_foil.as_deref() == Some(n.as_str()), &n).clicked() {
                    self.sel_foil = Some(n);
                    self.fui.preview = None;
                }
            }
        });
    }

    /// The Create section: pick a family, set its parameters with a live
    /// preview in the foil plot, then add it or replace the selected foil.
    pub(crate) fn generator_ui(&mut self, ui: &mut egui::Ui, selected: Option<&Foil>) {
        let fui = &mut self.fui;
        ui.horizontal(|ui| {
            ui.label("family");
            widgets::pick(ui, "genfam", &mut fui.gen.family, &GEN_FAMILIES);
            ui.checkbox(&mut fui.gen.show, "preview").on_hover_text("draw the new foil (dashed) in the plot");
        });
        let g = &mut fui.gen;
        match g.family {
            1 => {
                hint(ui, "y = x^N1 (1-x)^N2 sum A_i B_i(x) + x dz on each surface. A0 sets the LE radius (r = A0^2/2), the last weight the TE wedge.");
                let mut order = g.cst.order();
                egui::Grid::new("cstp").num_columns(2).show(ui, |ui| {
                    if int_keep(ui, "order", &mut order, 0..=30, "Bernstein polynomial order (order + 1 weights per surface)") {
                        for w in [&mut g.cst.upper, &mut g.cst.lower] {
                            let last = *w.last().unwrap_or(&0.1);
                            w.resize(order + 1, last);
                        }
                    }
                    num_keep(ui, "TE y upper", &mut g.cst.te_upper, 0.0002, -10.0..=10.0, "trailing-edge height of the upper surface");
                    num_keep(ui, "TE y lower", &mut g.cst.te_lower, 0.0002, -10.0..=10.0, "trailing-edge height of the lower surface");
                    num_keep(ui, "N1", &mut g.cst.n1, 0.01, 0.0..=1.0, "class exponent at the nose (0.5 = round; must be > 0)");
                    num_keep(ui, "N2", &mut g.cst.n2, 0.01, 0.0..=2.0, "class exponent at the tail (1 = sharp; must be > 0)");
                });
                egui::Grid::new("cstw").num_columns(3).striped(true).show(ui, |ui| {
                    ui.label("");
                    ui.label("upper");
                    ui.label("lower");
                    ui.end_row();
                    for i in 0..g.cst.upper.len().min(g.cst.lower.len()) {
                        ui.label(format!("A{i}"));
                        ui.add(egui::DragValue::new(&mut g.cst.upper[i]).speed(0.001).fixed_decimals(4));
                        ui.add(egui::DragValue::new(&mut g.cst.lower[i]).speed(0.001).fixed_decimals(4));
                        ui.end_row();
                    }
                });
                ui.horizontal(|ui| {
                    ui.add_enabled_ui(selected.is_some(), |ui| {
                        if ui.button("Fit to selected foil").on_hover_text("least-squares CST weights of this order for the selected foil").on_disabled_hover_text("select a foil first").clicked() {
                            if let Some(f) = selected {
                                match Cst::fit(f, g.fit_order) {
                                    Ok((c, fit)) => {
                                        g.cst = c;
                                        g.fit = Some(Ok((f.name.clone(), fit)));
                                    }
                                    Err(e) => g.fit = Some(Err(format!("{}: {e}", f.name))),
                                }
                            }
                        }
                    });
                    ui.label("order");
                    ui.add(egui::DragValue::new(&mut g.fit_order).range(0..=30).clamp_existing_to_range(false));
                });
                match &g.fit {
                    Some(Ok((n, fit))) => hint(ui, &format!("fit of {n}: rms {:.1e}, max {:.1e} (chord fractions)", fit.rms, fit.max)),
                    Some(Err(e)) => {
                        ui.label(RichText::new(format!("fit failed: {e}")).color(Color32::from_rgb(230, 80, 70)));
                    }
                    None => {}
                }
            }
            2 => {
                hint(ui, "z = sum a_n x^(n-1/2) per surface, from the LE radius, the crests and the trailing edge.");
                let p = &mut g.parsec;
                egui::Grid::new("parsec").num_columns(2).show(ui, |ui| {
                    num_keep(ui, "LE radius", &mut p.r_le, 0.0005, 0.0..=0.2, "leading-edge radius / chord");
                    num_keep(ui, "upper crest x", &mut p.x_up, 0.005, 0.01..=0.99, "");
                    num_keep(ui, "upper crest z", &mut p.z_up, 0.001, -1.0..=1.0, "");
                    num_keep(ui, "upper crest z''", &mut p.zxx_up, 0.01, -100.0..=100.0, "curvature at the crest (negative)");
                    num_keep(ui, "lower crest x", &mut p.x_lo, 0.005, 0.01..=0.99, "");
                    num_keep(ui, "lower crest z", &mut p.z_lo, 0.001, -1.0..=1.0, "");
                    num_keep(ui, "lower crest z''", &mut p.zxx_lo, 0.01, -100.0..=100.0, "curvature at the crest (positive)");
                    num_keep(ui, "TE height", &mut p.z_te, 0.001, -1.0..=1.0, "height of the trailing-edge midpoint");
                    num_keep(ui, "TE thickness", &mut p.dz_te, 0.0005, 0.0..=0.5, "");
                    num_keep(ui, "TE direction (deg)", &mut p.alpha_te, 0.1, -44.0..=44.0, "bisector angle below the chord line");
                    num_keep(ui, "TE wedge (deg)", &mut p.beta_te, 0.1, 0.0..=89.0, "included angle");
                });
            }
            3 => {
                hint(ui, "Conformal map of a circle through zeta = 1 centred at (-x, y); TE angle 0 gives the Joukowsky section. Its inviscid flow is known exactly: a reference for the panel solvers.");
                let k = &mut g.kt;
                egui::Grid::new("kt").num_columns(2).show(ui, |ui| {
                    num_keep(ui, "centre x offset", &mut k.x_center, 0.002, 0.001..=0.5, "leftward offset of the circle centre: thickness");
                    num_keep(ui, "centre y offset", &mut k.y_center, 0.002, -0.5..=0.5, "upward offset: camber");
                    num_keep(ui, "TE angle (deg)", &mut k.te_angle, 0.5, 0.0..=60.0, "");
                    num_keep(ui, "alpha (deg)", &mut g.kt_alpha, 0.1, -15.0..=15.0, "angle for the exact solution below");
                });
                // the exact solution costs about half a millisecond: solve it
                // once per parameter set, not on every repaint
                let key = (*k, g.kt_alpha);
                if g.kt_exact.as_ref().map(|c| c.0) != Some(key) {
                    g.kt_exact = Some((key, k.exact(g.kt_alpha).map(|s| (s.cl, s.cm)).map_err(|e| e.to_string())));
                }
                if let Some((_, Ok((cl, cm)))) = &g.kt_exact {
                    hint(ui, &format!("exact inviscid CL {cl:.4}, Cm(c/4) {cm:.4} at {:.1} deg", g.kt_alpha));
                }
            }
            4 => {
                let p = &mut g.plate;
                let mut t = p.thickness * 100.0;
                let mut c = p.camber * 100.0;
                let mut kind = usize::from(p.kind == PlateCamber::Parabolic);
                egui::Grid::new("plate").num_columns(2).show(ui, |ui| {
                    if num_keep(ui, "thickness (%c)", &mut t, 0.1, 0.2..=15.0, "constant plate thickness; the edges are semicircles") {
                        p.thickness = t / 100.0;
                    }
                    if num_keep(ui, "camber (%c)", &mut c, 0.1, -15.0..=15.0, "") {
                        p.camber = c / 100.0;
                    }
                    ui.label("camber line");
                    if widgets::pick(ui, "platekind", &mut kind, &["circular arc", "parabolic"]) {
                        p.kind = if kind == 1 { PlateCamber::Parabolic } else { PlateCamber::CircularArc };
                    }
                    ui.end_row();
                    if p.kind == PlateCamber::Parabolic {
                        num_keep(ui, "x of max camber", &mut p.x_camber, 0.01, 0.1..=0.9, "");
                    }
                    let mut te = usize::from(p.trailing_edge == PlateEdge::Round);
                    ui.label("trailing edge").on_hover_text("square: blunt, cut square to the plate (XFoil can analyse it); round: a semicircle, geometry only (XFoil's viscous solution does not converge on it)");
                    if widgets::pick(ui, "platete", &mut te, &["square", "round"]) {
                        p.trailing_edge = if te == 1 { PlateEdge::Round } else { PlateEdge::Square };
                    }
                    ui.end_row();
                });
            }
            _ => {
                ui.horizontal(|ui| {
                    ui.label("NACA");
                    ui.add(egui::TextEdit::singleline(&mut fui.naca).desired_width(150.0)).on_hover_text(NACA_HELP);
                });
                ui.checkbox(&mut g.closed_te, "closed trailing edge").on_hover_text("4- and 5-digit sections: x^4 coefficient -0.1036 instead of -0.1015");
                hint(ui, NACA_HELP);
            }
        }
        let res = fui.gen.preview(&fui.naca);
        let mut add = None;
        let mut replace = None;
        match &res {
            Ok(f) => {
                let p = f.props();
                hint(ui, &format!("{}: t/c {:.2}% at {:.3}, camber {:.2}% at {:.3}, LE radius {:.4}", f.name, p.thickness * 100.0, p.x_thickness, p.camber * 100.0, p.x_camber, p.le_radius));
                ui.horizontal(|ui| {
                    if ui.button("Add").on_hover_text("add as a new foil").clicked() {
                        add = Some(f.clone());
                    }
                    if let Some(sel) = selected {
                        if ui.button("Replace selected").on_hover_text(format!("give '{}' this shape (keeps its name and hinge; its polars are cleared)", sel.name)).clicked() {
                            replace = Some((sel.clone(), f.clone()));
                        }
                    }
                });
            }
            Err(e) => {
                ui.label(RichText::new(e).color(Color32::from_rgb(230, 80, 70)));
            }
        }
        if let Some(r) = selected.and_then(|f| f.recipe.as_ref()) {
            if ui.button(format!("Edit parameters of '{}'", selected.unwrap().name)).on_hover_text(format!("load its {} recipe into the editor", r.family_label())).clicked() {
                let r = r.clone();
                if let Err(e) = self.fui.gen.load(&r, &mut self.fui.naca) {
                    self.notify(e, true);
                }
            }
        }
        if let Some(mut f) = add {
            self.snapshot_foil_geometry();
            f.name = self.project.unique_foil_name(&f.name);
            self.sel_foil = Some(f.name.clone());
            self.project.foils.push(f);
        }
        if let Some((sel, mut f)) = replace {
            self.snapshot_foil_geometry();
            f.name = sel.name.clone();
            f.hinge = sel.hinge;
            self.project.upsert_foil(f);
            self.fui.preview = None;
            self.fui.preview_for = None;
            self.fui.qdist = None;
            self.fui.inv_target = None;
            self.fui.inv_src = None;
        }
    }

    pub fn foil_design(&mut self, ui: &mut egui::Ui) {
        egui::SidePanel::left("foil_design_left").resizable(true).default_width(390.0).show_inside(ui, |ui| {
            egui::ScrollArea::vertical().show(ui, |ui| {
                heading(ui, "Foil");
                self.foil_picker(ui);
                let foil = self.selected_foil();
                // a preview and a speed distribution belong to the foil and
                // geometry they were made from (and a distribution to its
                // solver settings): drop them as soon as any of that changes
                // (another foil selected or added, an edit, undo, redo),
                // before any panel or plot shows or applies them
                let geom = foil.as_ref().map(|f| (f.name.clone(), node_hash(&f.x, &f.y)));
                if self.fui.preview.is_some() && self.fui.preview_for != geom {
                    self.fui.preview = None;
                    self.fui.preview_for = None;
                }
                let key = geom.as_ref().map(|(n, h)| InvKey { foil: n.clone(), hash: *h, mode: self.fui.inv_mode, alpha: self.fui.inv_alpha, paneling: self.fui.repanel });
                if self.fui.inv_src.is_some() && self.fui.inv_src != key {
                    self.fui.qdist = None;
                    self.fui.inv_target = None;
                    self.fui.inv_src = None;
                }
                if let Some(f) = &foil {
                    let p = f.props();
                    egui::Grid::new("props").num_columns(2).striped(true).show(ui, |ui| {
                        let mut row = |a: &str, b: String| {
                            ui.label(a);
                            ui.label(b);
                            ui.end_row();
                        };
                        row("points", p.points.to_string());
                        row("max thickness", format!("{:.2}% at x/c {:.3}", p.thickness * 100.0, p.x_thickness));
                        row("max camber", format!("{:.2}% at x/c {:.3}", p.camber * 100.0, p.x_camber));
                        row("LE radius", format!("{:.4} c", p.le_radius));
                        row("TE gap / angle", format!("{:.4} c / {:.1} deg", p.te_gap, p.te_angle));
                        row("area", format!("{:.4} c^2", p.area));
                        if let Some((x, y)) = f.hinge {
                            row("control-surface hinge", format!("x/c {x:.2}, y/t {y:.2}"));
                        }
                    });
                    if !f.note.is_empty() {
                        hint(ui, &f.note);
                    }
                }
                ui.separator();
                heading(ui, "Create");
                self.generator_ui(ui, foil.as_ref());
                if ui.button("Load .dat files...").on_hover_text("Selig or Lednicer coordinate files; clockwise files are reordered automatically").clicked() {
                    if let Some(files) = crate::file_dialog(ui.ctx()).and_then(|dialog| dialog.add_filter("Airfoil", &["dat", "txt"]).pick_files()) {
                        self.snapshot_foil_geometry();
                        for p in files {
                            match Foil::load(&p) {
                                Ok(mut f) => {
                                    f.name = self.project.unique_foil_name(&f.name);
                                    self.sel_foil = Some(f.name.clone());
                                    self.project.foils.push(f);
                                }
                                Err(e) => self.notify(format!("{}: {e}", p.display()), true),
                            }
                        }
                    }
                }
                let Some(foil) = foil else { return };
                ui.separator();
                heading(ui, "Modify (preview, then apply)");
                hint(ui, "Each operation shows a preview (orange). Apply replaces the foil (its polars are cleared because they no longer match); 'Save as new' keeps the original.");
                let mut preview: Option<Result<Foil, String>> = None;
                let e = |r: Result<Foil, foiley_foil2d::FoilError>| r.map_err(|e| e.to_string());
                section(ui, "Trailing-edge flap", true, |ui| {
                    egui::Grid::new("flap").num_columns(2).show(ui, |ui| {
                        num(ui, "hinge x/c", &mut self.fui.flap[0], 0.01, 0.05..=0.98, "chordwise hinge position");
                        num(ui, "hinge y/t", &mut self.fui.flap[1], 0.01, 0.0..=1.0, "hinge height: 0 = lower surface, 1 = upper surface");
                        num(ui, "deflection (deg)", &mut self.fui.flap[2], 0.5, -45.0..=45.0, "positive = trailing edge down");
                    });
                    ui.horizontal(|ui| {
                        if ui.button("Preview").clicked() {
                            preview = Some(e(foil.with_flap(self.fui.flap[0], self.fui.flap[1], self.fui.flap[2])));
                        }
                        if ui.button("Mark as control surface").on_hover_text("Use this foil's hinge for 3D control surfaces: wings using it get deflectable flaps").clicked() {
                            let mut f = foil.clone();
                            f.hinge = Some((self.fui.flap[0], self.fui.flap[1]));
                            preview = Some(Ok(f));
                        }
                    });
                });
                section(ui, "Thickness and camber", false, |ui| {
                    egui::Grid::new("tc").num_columns(2).show(ui, |ui| {
                        num(ui, "max thickness (%c)", &mut self.fui.tc[0], 0.1, 0.5..=40.0, "new maximum thickness");
                        num(ui, "max camber (%c)", &mut self.fui.tc[1], 0.1, -10.0..=15.0, "new maximum camber (cannot be created on a symmetric foil - use interpolation)");
                        num(ui, "x of max thickness", &mut self.fui.high[0], 0.01, 0.05..=0.8, "move the point of maximum thickness");
                        num(ui, "x of max camber", &mut self.fui.high[1], 0.01, 0.05..=0.9, "move the point of maximum camber");
                    });
                    ui.horizontal(|ui| {
                        if ui.button("Set t & c").clicked() {
                            let p = foil.props();
                            let c = if p.camber.abs() > 1e-6 { Some(self.fui.tc[1] / 100.0) } else { None };
                            preview = Some(e(foil.with_tc(Some(self.fui.tc[0] / 100.0), c)));
                        }
                        if ui.button("Move max points").clicked() {
                            preview = Some(e(foil.with_high_points(self.fui.high[0], self.fui.high[1])));
                        }
                    });
                });
                section(ui, "Leading / trailing edge", false, |ui| {
                    egui::Grid::new("lete").num_columns(2).show(ui, |ui| {
                        num(ui, "LE radius factor", &mut self.fui.le[0], 0.01, 0.1..=5.0, "new/old leading-edge radius");
                        num(ui, "LE blend x/c", &mut self.fui.le[1], 0.01, 0.01..=0.5, "distance over which the change is blended");
                        num(ui, "TE gap (c)", &mut self.fui.te_gap[0], 0.001, 0.0..=0.05, "trailing-edge thickness");
                        num(ui, "TE blend x/c", &mut self.fui.te_gap[1], 0.01, 0.1..=1.0, "blending distance from the TE");
                    });
                    ui.horizontal(|ui| {
                        if ui.button("Set LE radius").clicked() {
                            preview = Some(e(foil.with_le_radius(self.fui.le[0], self.fui.le[1])));
                        }
                        if ui.button("Set TE gap").clicked() {
                            preview = Some(e(foil.with_te_gap(self.fui.te_gap[0], self.fui.te_gap[1])));
                        }
                    });
                });
                section(ui, "Paneling and normalisation", false, |ui| {
                    egui::Grid::new("pane").num_columns(2).show(ui, |ui| {
                        int(ui, "panel nodes", &mut self.fui.repanel.panels, 20..=350, "XFoil PANGEN node count (160 default)");
                        num(ui, "LE bunching", &mut self.fui.repanel.le_bunching, 0.05, 0.0..=3.0, "curvature-based bunching strength");
                        num(ui, "TE/LE density", &mut self.fui.repanel.te_bunching, 0.01, 0.01..=1.0, "trailing-edge panel density relative to the LE");
                    });
                    ui.horizontal(|ui| {
                        if ui.button("Repanel").clicked() {
                            preview = Some(e(foil.repaneled(&self.fui.repanel)));
                        }
                        if ui.button("Normalise").on_hover_text("de-rotate, unit chord, LE at origin").clicked() {
                            preview = Some(Ok(foil.normalized()));
                        }
                    });
                });
                section(ui, "Interpolate with another foil", false, |ui| {
                    let names: Vec<String> = self.project.foils.iter().map(|f| f.name.clone()).filter(|n| *n != foil.name).collect();
                    egui::ComboBox::from_id_salt("mixwith").selected_text(if self.fui.mix_with.is_empty() { "(choose)" } else { &self.fui.mix_with }).show_ui(ui, |ui| {
                        for n in names {
                            ui.selectable_value(&mut self.fui.mix_with, n.clone(), n);
                        }
                    });
                    ui.add(egui::Slider::new(&mut self.fui.mix_frac, 0.0..=1.0).text("fraction of the other foil"));
                    if ui.button("Preview mix").clicked() {
                        if let Some(o) = self.project.foil(&self.fui.mix_with) {
                            preview = Some(e(Foil::interpolate(&foil, o, self.fui.mix_frac, &foil.name)));
                        }
                    }
                });
                self.inverse_section(ui, &foil);
                let mut save_and_rerun: Option<(Candidate, OptimRunMeta)> = None;
                let mut save_new_cand: Option<(Candidate, OptimRunMeta)> = None;
                let force_open = self.fui.opt_force_open.take();
                let opt_header = egui::CollapsingHeader::new(RichText::new("Optimiser (MOPSO / genetic)").strong())
                    .default_open(false)
                    .open(force_open)
                    .show(ui, |ui| {
                        self.optimiser_ui(ui, &foil, &mut preview, &mut save_new_cand, &mut save_and_rerun);
                    });
                if self.fui.opt_scroll_to {
                    opt_header.header_response.scroll_to_me(Some(egui::Align::TOP));
                    self.fui.opt_scroll_to = false;
                }
                if let Some((cand, meta)) = save_new_cand {
                    let name = self.save_optim_candidate(&cand, &meta.base_foil);
                    self.sel_foil = Some(name.clone());
                    self.fui.preview = None;
                    self.notify(format!("saved optimised foil '{name}'"), false);
                }
                if let Some((cand, meta)) = save_and_rerun {
                    self.save_and_rerun_3d_study(&cand, &meta);
                }
                if let Some(r) = preview {
                    match r {
                        Ok(p) => {
                            self.fui.new_name = self.project.unique_foil_name(&format!("{} mod", foil.name));
                            self.fui.preview = Some(p);
                            self.fui.preview_for = Some((foil.name.clone(), node_hash(&foil.x, &foil.y)));
                        }
                        Err(err) => self.notify(err, true),
                    }
                }
                if let Some(pv) = self.fui.preview.clone() {
                    ui.separator();
                    ui.label(RichText::new(format!("Preview: {}", pv.note)).color(Color32::from_rgb(255, 160, 60)));
                    ui.horizontal(|ui| {
                        if ui.button("Replace foil").clicked() {
                            self.snapshot_foil_geometry();
                            let mut f = pv.clone();
                            f.name = foil.name.clone();
                            self.project.upsert_foil(f);
                            self.fui.preview = None;
                        }
                        ui.add(egui::TextEdit::singleline(&mut self.fui.new_name).desired_width(110.0));
                        if ui.button("Save as new").clicked() {
                            self.snapshot_foil_geometry();
                            let mut f = pv.clone();
                            f.name = self.project.unique_foil_name(&self.fui.new_name);
                            self.sel_foil = Some(f.name.clone());
                            self.project.foils.push(f);
                            self.fui.preview = None;
                        }
                        if ui.button("Discard").clicked() {
                            self.fui.preview = None;
                        }
                    });
                }
                ui.separator();
                ui.horizontal(|ui| {
                    if ui.button("Export .dat...").clicked() {
                        if let Some(p) = crate::file_dialog(ui.ctx()).and_then(|dialog| dialog.set_file_name(format!("{}.dat", foil.name)).save_file()) {
                            if let Err(e) = foil.save(&p) {
                                self.notify(e.to_string(), true);
                            }
                        }
                    }
                    let (field, renamed) = widgets::name_edit(ui, ("foil name", &foil.name), &foil.name, Some(120.0));
                    field.on_hover_text("rename (updates polars and wings using it)");
                    if let Some(name) = renamed {
                        if self.project.foil(&name).is_some() {
                            self.notify(format!("not renamed: there is already a foil named '{name}'"), true);
                        } else {
                            self.snapshot_foil_geometry();
                            self.rename_foil(&foil.name, &name);
                            self.sel_foil = Some(name);
                        }
                    }
                });
            });
        });
        egui::CentralPanel::default().show_inside(ui, |ui| {
            let foil = self.selected_foil();
            let pv = self.fui.preview.clone();
            let new_foil = self.fui.gen.shown().cloned();
            let live = self.live_optim();
            let sel_cand = live.as_ref().and_then(|(r, _)| selected_optim_candidate(r, self.fui.opt_sel_pareto)).cloned();
            let active_spar = live.as_ref().and_then(|(_, m)| m.spar).or(self.fui.opt.spar);
            let extra = self.fui.qdist.is_some() || live.is_some();
            let h = ui.available_height();
            let plot_h = if extra { (h * 0.50).max(140.0) } else { h };
            Plot::new("foilshape").data_aspect(1.0).height(plot_h).legend(Legend::default()).show(ui, |pu| {
                if let Some(cand) = &sel_cand {
                    pu.line(Line::new("optimiser candidate", PlotPoints::from(foil_lines(&cand.foil))).color(Color32::from_rgb(90, 220, 120)).width(1.8_f32));
                }
                if let Some(f) = &foil {
                    pu.line(Line::new(f.name.clone(), PlotPoints::from(foil_lines(f))).color(series_color(0)).width(2.0_f32));
                    let (xs, c, _) = f.camber_thickness(60);
                    pu.line(Line::new("camber line", PlotPoints::from(xs.iter().zip(&c).map(|(x, y)| [*x, *y]).collect::<Vec<_>>())).color(Color32::GRAY).style(egui_plot::LineStyle::dashed_dense()));
                    pu.points(Points::new("nodes", PlotPoints::from(foil_lines(f))).radius(1.5_f32).color(series_color(0)));
                    if let Some((x, yr)) = f.hinge {
                        let (u, l) = f.surface_y(x);
                        pu.points(Points::new("hinge", PlotPoints::from(vec![[x, l + yr * (u - l)]])).radius(5.0_f32).color(Color32::YELLOW));
                    }
                    if let Some(sp) = active_spar {
                        let ref_foil = sel_cand.as_ref().map(|c| &c.foil).unwrap_or(f);
                        let (u, l) = ref_foil.surface_y(sp.x);
                        let mid = 0.5 * (u + l);
                        let half = 0.5 * sp.min_thickness;
                        let spar_pts = vec![[sp.x, mid - half], [sp.x, mid + half]];
                        pu.line(Line::new(format!("spar min {:.1}%", sp.min_thickness * 100.0), PlotPoints::from(spar_pts.clone())).color(Color32::from_rgb(255, 210, 70)).width(3.0_f32));
                        pu.points(Points::new("spar limits", PlotPoints::from(spar_pts)).radius(3.5_f32).color(Color32::from_rgb(255, 210, 70)));
                    }
                }
                if let Some(p) = &pv {
                    pu.line(Line::new("preview", PlotPoints::from(foil_lines(p))).color(Color32::from_rgb(255, 160, 60)).width(2.0_f32));
                }
                if let Some(g) = &new_foil {
                    pu.line(Line::new(format!("new: {}", g.name), PlotPoints::from(foil_lines(g))).color(Color32::from_rgb(230, 110, 230)).width(1.5_f32).style(egui_plot::LineStyle::dashed_loose()));
                }
            });
            if extra {
                let w = ui.available_width();
                let hh = ui.available_height().max(130.0);
                ui.allocate_ui_with_layout(egui::vec2(w, hh), egui::Layout::left_to_right(egui::Align::TOP), |ui| {
                    if let Some(d) = &self.fui.qdist {
                        let qw = if live.is_some() { w * 0.40 } else { w };
                        ui.allocate_ui_with_layout(egui::vec2(qw, hh), egui::Layout::top_down(egui::Align::LEFT), |ui| {
                            ui.label(RichText::new(format!("Surface speed Q/Vinf at alpha {:.2} (CL {:.3})", d.alpha, d.cl)).strong());
                            Plot::new("qdist").height((hh - 24.0).max(80.0)).legend(Legend::default()).x_axis_label("x/c").show(ui, |pu| {
                                let side = |upper: bool, q: &[f64]| -> Vec<[f64; 2]> { (0..d.q.len()).filter(|&i| d.is_upper(i) == upper).map(|i| [d.x[i], q[i].abs()]).collect() };
                                pu.line(Line::new("upper", PlotPoints::from(side(true, &d.q))).color(series_color(0)));
                                pu.line(Line::new("lower", PlotPoints::from(side(false, &d.q))).color(series_color(1)));
                                if let Some((t, _)) = &self.fui.inv_target {
                                    if t.len() == d.q.len() {
                                        pu.line(Line::new("target", PlotPoints::from(side(self.fui.inv_upper, t))).color(Color32::from_rgb(255, 160, 60)).style(egui_plot::LineStyle::dashed_dense()));
                                    }
                                }
                            });
                        });
                    }
                    if let Some((r, meta)) = &live {
                        let avail_w = if self.fui.qdist.is_some() { (w * 0.58).max(200.0) } else { w };
                        self.optim_results_panel(ui, r, meta, avail_w, hh);
                    }
                });
            }
        });
    }
}
