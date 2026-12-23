//! 3D analysis module: polar definitions, runs, the analysis viewport and results.

use super::*;
use foiley_aero3d::foildb::{FamilyKey, FamilySelector, FoilDb};

/// Shown beside the results of a 3D polar whose plane has changed.
pub(crate) const EDITED_SINCE: &str = "The plane was edited since this polar ran: these are the results of the earlier geometry.";

/// Which 2D polars the viscous step uses, where the plane's foils have
/// polars at several Mach numbers, Ncrit values or trips.
fn family_editor(ui: &mut egui::Ui, family: &mut FamilySelector, plane: &Plane, db: &FoilDb) {
    let keys: Vec<FamilyKey> = plane.foil_names().iter().flat_map(|foil| db.families_of(foil)).map(|id| db.family(id).key).filter(|key| key.flap_deg == 0.0).collect();
    type Row<'a> = (&'a str, &'a mut Option<f64>, fn(&FamilyKey) -> f64);
    let rows: [Row; 5] = [
        ("2D polars: Mach", &mut family.mach, |k| k.mach),
        ("2D polars: Ncrit", &mut family.ncrit, |k| k.ncrit),
        ("2D polars: Ncrit bottom", &mut family.ncrit_bot, FamilyKey::ncrit_bottom),
        ("2D polars: trip top", &mut family.xtr_top, |k| k.xtr_top),
        ("2D polars: trip bottom", &mut family.xtr_bot, |k| k.xtr_bot),
    ];
    for (label, choice, value) in rows {
        let mut values: Vec<f64> = keys.iter().map(value).collect();
        values.sort_by(f64::total_cmp);
        values.dedup_by(|a, b| (*a - *b).abs() < 1e-6);
        if values.len() < 2 && choice.is_none() {
            continue;
        }
        ui.label(label).on_hover_text("the foils of this plane have 2D polars at several values; the analysis needs one");
        egui::ComboBox::from_id_salt(label).selected_text(choice.map_or_else(|| "choose".into(), |v| v.to_string())).show_ui(ui, |ui| {
            ui.selectable_value(&mut *choice, None, "any (only one may exist)");
            for v in values {
                ui.selectable_value(&mut *choice, Some(v), v.to_string());
            }
        });
        ui.end_row();
    }
}

impl App {
    pub(crate) fn selected_plane_polar_index(&self) -> Option<usize> {
        let (pl, name) = self.pui.sel_polar.as_ref()?;
        self.project.plane_polars.iter().position(|p| &p.plane == pl && &p.name == name)
    }

    pub fn plane_analysis(&mut self, ui: &mut egui::Ui) {
        if self.project.planes.is_empty() {
            ui.label("No plane in the project.");
            return;
        }
        self.sel_plane = self.sel_plane.min(self.project.planes.len() - 1);
        let plane = self.project.planes[self.sel_plane].clone();
        self.refresh_outdated();
        let editor_max = ((ui.available_width() - 390.0) * 0.65).max(120.0);
        egui::SidePanel::left("an3d_left").resizable(true).default_width(340.0).max_width(editor_max).show_inside(ui, |ui| {
            egui::ScrollArea::both().auto_shrink([false, true]).show(ui, |ui| {
                heading(ui, &format!("Analysis of '{}'", plane.name));
                self.polar_def_editor(ui, &plane);
            });
        });
        let polar_list_max = (ui.available_width() - 390.0).max(110.0);
        egui::SidePanel::right("an3d_right").resizable(true).default_width(240.0).max_width(polar_list_max).show_inside(ui, |ui| {
            heading(ui, "3D polars");
            egui::ScrollArea::both().auto_shrink([false, true]).show(ui, |ui| {
                let mut export = None;
                let mut del = None;
                let mut vis_idx = 0;
                for (i, p) in self.project.plane_polars.iter().enumerate() {
                    let key = (p.plane.clone(), p.name.clone());
                    let swatch = if self.pui.visible.contains(&key) {
                        vis_idx += 1;
                        Some(series_color(vis_idx - 1))
                    } else {
                        None
                    };
                    ui.horizontal(|ui| {
                        let (r, painter) = ui.allocate_painter(egui::vec2(10.0, 10.0), egui::Sense::hover());
                        if let Some(c) = swatch {
                            painter.rect_filled(r.rect, 2.0, c);
                        }
                        let mut on = self.pui.visible.contains(&key);
                        if ui.checkbox(&mut on, "").changed() {
                            if on {
                                self.pui.visible.insert(key.clone());
                            } else {
                                self.pui.visible.remove(&key);
                            }
                        }
                        let sel = self.pui.sel_polar.as_ref() == Some(&key);
                        if ui.selectable_label(sel, RichText::new(format!("{}\n{}", p.plane, p.name)).small()).on_hover_text(format!("{} points, {} failed, {} unknowns", p.points.len(), p.failed.len(), p.unknowns)).clicked() {
                            self.pui.sel_polar = Some(key.clone());
                            self.pui.sel_point = 0;
                            self.pui.visible.insert(key.clone());
                            if let Some(d) = &p.def {
                                self.pui.def = d.clone();
                            }
                        }
                        if self.pui.is_outdated(&p.plane, &p.name) {
                            ui.label(RichText::new("old").small().color(Color32::from_rgb(230, 160, 60))).on_hover_text(EDITED_SINCE);
                        }
                        ui.menu_button("...", |ui| {
                            if ui.button("Export CSV").clicked() {
                                if let Some(path) = crate::file_dialog(ui.ctx()).and_then(|dialog| dialog.set_file_name(format!("{}.csv", p.export_stem())).save_file()) {
                                    export = Some((path, p.to_csv()));
                                }
                                ui.close();
                            }
                            if ui.button("Export JSON (all results)").clicked() {
                                if let Some(path) = crate::file_dialog(ui.ctx()).and_then(|dialog| dialog.set_file_name(format!("{}.json", p.export_stem())).save_file()) {
                                    export = Some((path, serde_json::to_string_pretty(p).unwrap_or_default()));
                                }
                                ui.close();
                            }
                            if ui.button("Delete").clicked() {
                                del = Some(i);
                                ui.close();
                            }
                        });
                    });
                }
                if let Some((path, text)) = export {
                    self.export(&path, text);
                }
                if let Some(i) = del {
                    self.snapshot();
                    self.project.plane_polars.remove(i);
                }
            });
        });
        egui::CentralPanel::default().show_inside(ui, |ui| self.results_3d(ui, &plane));
    }

    pub(crate) fn polar_def_editor(&mut self, ui: &mut egui::Ui, plane: &Plane) {
        let db = self.foil_db();
        let d = &mut self.pui.def;
        let mut k = PolarKind::ALL.iter().position(|x| *x == d.kind).unwrap_or(0);
        let kl: Vec<&str> = PolarKind::ALL.iter().map(|k| k.label()).collect();
        let k_on: Vec<bool> = PolarKind::ALL.iter().map(|k| d.method.supports(*k, Setting::PolarType)).collect();
        ui.label("Polar type");
        if widgets::pick_enabled(ui, "kind3", &mut k, &kl, &k_on) {
            d.kind = PolarKind::ALL[k];
            d.clear_unsupported();
            d.range = match d.kind {
                PolarKind::FixedAlpha => Range { from: 8.0, to: 30.0, step: 2.0 },
                PolarKind::Sideslip => Range { from: -10.0, to: 10.0, step: 2.0 },
                PolarKind::Control | PolarKind::Stability => Range { from: 0.0, to: 1.0, step: 0.25 },
                PolarKind::TrimmedGlide => Range::TRIMMED_GLIDE_DEFAULT,
                _ => Range { from: -4.0, to: 10.0, step: 1.0 },
            };
        }
        let mut m = Method::ALL.iter().position(|x| *x == d.method).unwrap_or(2);
        let ml: Vec<&str> = Method::ALL.iter().map(|m| m.label()).collect();
        let m_on: Vec<bool> = Method::ALL.iter().map(|m| m.supports(d.kind, Setting::PolarType)).collect();
        ui.label("Method");
        if widgets::pick_enabled(ui, "meth3", &mut m, &ml, &m_on) {
            d.method = Method::ALL[m];
            d.clear_unsupported();
        }
        let on = |s: Setting| d.method.supports(d.kind, s);
        let (on_beta, on_ground, on_fdrag, on_deriv, on_fwake, on_flaps) = (on(Setting::Sideslip), on(Setting::GroundEffect), on(Setting::FuseDrag), on(Setting::Derivatives), on(Setting::FreeWake), on(Setting::Flaps));
        hint(
            ui,
            match d.method {
                Method::Vlm1 | Method::Vlm2 => "Thin-surface vortex lattice: whole plane, optional slender-body fuselage. Good default for performance and stability.",
                Method::PanelP1 => "Thick-surface Galerkin linear-doublet panels on triangles with a linear trailing-edge wake; includes fuselages (and STL/STEP).",
            },
        );
        egui::Grid::new("def3").num_columns(2).show(ui, |ui| {
            match d.kind {
                PolarKind::FixedSpeed | PolarKind::Sideslip | PolarKind::List | PolarKind::Control => {
                    num_u(ui, "speed", &mut d.velocity, 0.1, 0.1..=400.0, " m/s", "freestream speed");
                }
                _ => {}
            }
            if matches!(d.kind, PolarKind::FixedAlpha | PolarKind::Sideslip | PolarKind::Control) {
                num_u(ui, "alpha", &mut d.alpha, 0.1, -30.0..=30.0, " deg", "angle of attack");
            }
            if matches!(d.kind, PolarKind::FixedSpeed | PolarKind::FixedLift | PolarKind::Glide | PolarKind::FixedAlpha | PolarKind::Stability) {
                widgets::num_u_on(ui, on_beta, "sideslip", &mut d.beta, 0.1, -30.0..=30.0, " deg", "sideslip angle (+ = wind from the right)");
            }
            if d.kind != PolarKind::List {
                ui.label(RichText::new(format!("sweep: {}", d.kind.swept())).strong());
                ui.end_row();
                let sp = if matches!(d.kind, PolarKind::FixedAlpha | PolarKind::TrimmedGlide) { 0.5 } else { 0.1 };
                num(ui, "  from", &mut d.range.from, sp, -1e4..=1e4, "first value of the swept variable");
                num(ui, "  to", &mut d.range.to, sp, -1e4..=1e4, "last value");
                num(ui, "  step", &mut d.range.step, sp * 0.1, 1e-4..=1e4, "increment");
            }
        });
        if d.kind == PolarKind::List {
            ui.label("points (alpha, beta, V):");
            let mut del = None;
            for (i, pt) in d.list.iter_mut().enumerate() {
                ui.horizontal(|ui| {
                    ui.add(egui::DragValue::new(&mut pt.0).speed(0.1).prefix("a "));
                    ui.add(egui::DragValue::new(&mut pt.1).speed(0.1).prefix("b "));
                    ui.add(egui::DragValue::new(&mut pt.2).speed(0.1).prefix("V "));
                    if ui.small_button("x").clicked() {
                        del = Some(i);
                    }
                });
            }
            if let Some(i) = del {
                d.list.remove(i);
            }
            if ui.button("+ point").clicked() {
                d.list.push((2.0, 0.0, d.velocity));
            }
        }
        if d.kind == PolarKind::Control {
            section(ui, "Control ranges (value = min + t (max - min))", true, |ui| {
                ranges_editor(ui, &mut d.ranges, plane);
            });
        }
        if d.kind == PolarKind::Stability {
            section(ui, "Control gains (deflection per unit of control parameter)", true, |ui| {
                hint(ui, "Each point is trimmed (Cm = 0, lift = weight); flaps deflect by gain x control.");
                gains_editor(ui, &mut d.gains, plane);
            });
        }
        if d.kind == PolarKind::TrimmedGlide {
            section(ui, "Elevator trim", true, |ui| {
                let elevators: Vec<_> = plane.wings.iter().enumerate().filter(|(_, w)| w.kind == WingKind::Elevator && w.two_sided && w.symmetric).collect();
                if let Some(&(wing, _)) = elevators.first() {
                    let trim = d.elevator_trim.get_or_insert(ElevatorTrim { wing, min_deg: -10.0, max_deg: 10.0 });
                    if !elevators.iter().any(|(i, _)| *i == trim.wing) {
                        trim.wing = wing;
                    }
                    egui::Grid::new("trim_elevator").num_columns(2).show(ui, |ui| {
                        ui.label("Elevator wing");
                        egui::ComboBox::from_id_salt("trim_elevator_wing").selected_text(&plane.wings[trim.wing].name).show_ui(ui, |ui| {
                            for &(i, wing) in &elevators {
                                ui.selectable_value(&mut trim.wing, i, &wing.name);
                            }
                        });
                        ui.end_row();
                        num_u(ui, "Minimum deflection", &mut trim.min_deg, 0.1, -89.0..=89.0, " deg", "positive deflects the trailing edge down");
                        num_u(ui, "Maximum deflection", &mut trim.max_deg, 0.1, -89.0..=89.0, " deg", "all hinged sections of the elevator move together");
                    });
                } else {
                    d.elevator_trim = None;
                    hint(ui, "Add a symmetric, two-sided elevator wing with hinged foil sections in Plane design.");
                }
            });
        }
        section(ui, "Aerodynamics", true, |ui| {
            if d.kind == PolarKind::TrimmedGlide && d.viscous {
                hint(ui, "Trimmed glide requires 2D polar coverage for every strip.");
            }
            egui::Grid::new("aero3").num_columns(2).show(ui, |ui| {
                check(ui, "viscous drag from 2D polars", &mut d.viscous, "adds profile drag interpolated from the foils' polars at each strip's Re and CL");
                if d.viscous {
                    int(ui, "auto polar mesh (Re count)", &mut self.pui.auto_polars, 0..=20, "missing 2D polars are computed automatically over the Re range of this analysis (0 = never)");
                    family_editor(ui, &mut d.family, plane, &db);
                    check(ui, "interpolate by CL (xflr5)", &mut d.viscous_from_cl, "unchecked: interpolate by the section's effective angle of attack");
                    if d.kind != PolarKind::TrimmedGlide {
                        check(ui, "strict 2D polar envelope", &mut d.strict_envelope, "fail a point when any strip's Re or CL falls outside its 2D polars (instead of clamping with a warning)");
                    }
                }
                widgets::check_on(ui, on_fdrag, "fuselage friction drag", &mut d.fuse_drag, "turbulent skin friction x form factor on the fuselage wetted area");
                if d.method.is_panel() {
                    check(ui, "include fuselage panels", &mut d.include_fuse, "model the fuselage surface in the panel method");
                    num(ui, "wake length (x MAC)", &mut d.wake_length, 1.0, 1.0..=200.0, "length of the flat wake behind the trailing edges");
                    int(ui, "wake panels", &mut d.wake_panels, 1..=50, "panels per wake column");
                }
                let mut ge = d.ground_height.is_some();
                if widgets::check_on(ui, on_ground, "ground effect", &mut ge, "mirror image below the plane") {
                    d.ground_height = if ge { Some(0.5) } else { None };
                }
                if let Some(h) = &mut d.ground_height {
                    num_u(ui, "  ground below origin", h, 0.01, 0.0..=100.0, " m", "height of the plane origin above the ground");
                }
                widgets::check_on(ui, on_deriv, "stability derivatives at every point", &mut d.derivatives, "computes derivatives and modes for each point (needs mass); always on for T7");
                check(ui, "keep panel Cp for 3D colour maps", &mut d.keep_cp, "uses memory for large meshes");
                if matches!(d.method, Method::Vlm1 | Method::Vlm2) && on_fwake {
                    int(ui, "free-wake iterations", &mut d.free_wake, 0..=usize::MAX,"0 = rigid wake along x (fast, linear). >0 relaxes the trailing vortices along the local flow at every point (slower; shown in the 3D view)");
                    if d.free_wake > 0 {
                        int(ui, "  wake segments", &mut d.wake_nseg, 2..=400, "segments per trailing line (geometric spacing, fine at the trailing edge)");
                        num_u(ui, "  wake relaxation", &mut d.wake_relax, 0.01, 0.05..=1.0, "", "under-relaxation of the node update: 1 moves the wake fully onto the new streamlines");
                    }
                }
            });
        });
        section(ui, "Fluid and reference", false, |ui| {
            egui::Grid::new("fluid3").num_columns(2).show(ui, |ui| {
                let mut ch = num_u(ui, "altitude (ISA)", &mut self.pui.altitude, 10.0, -500.0..=20000.0, " m", "sets density and viscosity from the standard atmosphere");
                ch |= check(ui, "water (hydrofoil)", &mut self.pui.water, "fresh water at 15 C");
                if ch {
                    d.fluid = if self.pui.water {
                        Fluid::water()
                    } else {
                        let a = isa(self.pui.altitude, 0.0);
                        Fluid { rho: a.rho, mu: a.mu, a: a.a }
                    };
                }
                num_u(ui, "density", &mut d.fluid.rho, 0.001, 0.01..=2000.0, " kg/m3", "");
                let mut nu = d.fluid.nu() * 1e5;
                if num_u(ui, "kinematic viscosity", &mut nu, 0.01, 0.01..=100.0, " e-5 m2/s", "") {
                    d.fluid.mu = nu * 1e-5 * d.fluid.rho;
                }
                let mut rk = match d.reference {
                    RefDims::Projected => 0,
                    RefDims::Planform => 1,
                    RefDims::Custom { .. } => 2,
                };
                ui.label("reference");
                if widgets::pick(ui, "ref3", &mut rk, &["main wing, projected", "main wing, planform", "custom"]) {
                    let (s, b, c) = plane.reference(true);
                    d.reference = match rk {
                        0 => RefDims::Projected,
                        1 => RefDims::Planform,
                        _ => RefDims::Custom { area: s, span: b, chord: c },
                    };
                }
                ui.end_row();
                if let RefDims::Custom { area, span, chord } = &mut d.reference {
                    num_u(ui, "  area", area, 0.001, 1e-6..=1e4, " m2", "");
                    num_u(ui, "  span", span, 0.01, 1e-6..=1e4, " m", "");
                    num_u(ui, "  chord", chord, 0.001, 1e-6..=1e4, " m", "");
                }
            });
        });
        section(ui, "Mass override", false, |ui| {
            let mut ov = d.inertia.is_some();
            if ui.checkbox(&mut ov, "override the plane's mass properties").changed() {
                d.inertia = if ov { Some(plane.inertia(&self.project.foil_db())) } else { None };
            }
            if let Some(i) = &mut d.inertia {
                egui::Grid::new("inert").num_columns(2).show(ui, |ui| {
                    num_u(ui, "mass", &mut i.mass, 0.01, 0.0..=1e6, " kg", "");
                    num_u(ui, "CoG x", &mut i.cog.x, 0.001, -1e3..=1e3, " m", "");
                    num_u(ui, "CoG z", &mut i.cog.z, 0.001, -1e3..=1e3, " m", "");
                    num_u(ui, "Ixx", &mut i.ixx, 0.001, 0.0..=1e6, " kg m2", "");
                    num_u(ui, "Iyy", &mut i.iyy, 0.001, 0.0..=1e6, " kg m2", "");
                    num_u(ui, "Izz", &mut i.izz, 0.001, 0.0..=1e6, " kg m2", "");
                    num_u(ui, "Ixz", &mut i.ixz, 0.001, -1e6..=1e6, " kg m2", "");
                });
            }
        });
        section(ui, "Flap presets and extra drag", false, |ui| {
            if !on_flaps {
                hint(ui, "This method ignores flap deflections.");
            }
            hint(ui, "Preset deflections (all polar types). Flaps exist where both section foils are marked as control surfaces (Foil design > Mark as control surface).");
            let flaps = flap_targets(plane);
            let mut del = None;
            for (i, ((w, f), deg)) in d.flaps.iter_mut().enumerate() {
                ui.horizontal(|ui| {
                    ui.label(format!("{} flap {}", plane.wings.get(*w).map(|w| w.name.as_str()).unwrap_or("?"), *f + 1));
                    ui.add(egui::DragValue::new(deg).speed(0.2).suffix(" deg"));
                    if ui.small_button("x").clicked() {
                        del = Some(i);
                    }
                });
            }
            if let Some(i) = del {
                d.flaps.remove(i);
            }
            ui.add_enabled_ui(on_flaps, |ui| ui.menu_button("+ flap preset", |ui| {
                for (w, f, name) in &flaps {
                    if ui.button(name).clicked() {
                        d.flaps.push(((*w, *f), 5.0));
                        ui.close();
                    }
                }
                if flaps.is_empty() {
                    ui.label("no control surfaces on this plane");
                }
            }));
            ui.separator();
            let mut del = None;
            for (i, e) in d.extra_drag.iter_mut().enumerate() {
                ui.horizontal(|ui| {
                    ui.add(egui::TextEdit::singleline(&mut e.name).desired_width(80.0));
                    ui.add(egui::DragValue::new(&mut e.area).speed(0.001).prefix("A ").suffix(" m2"));
                    ui.add(egui::DragValue::new(&mut e.cd).speed(0.001).prefix("CD "));
                    if ui.small_button("x").clicked() {
                        del = Some(i);
                    }
                });
            }
            if let Some(i) = del {
                d.extra_drag.remove(i);
            }
            if ui.button("+ extra drag").on_hover_text("e.g. landing gear: frontal area and drag coefficient").clicked() {
                d.extra_drag.push(ExtraDrag { name: "gear".into(), area: 0.001, cd: 1.0 });
            }
        });
        ui.separator();
        ui.horizontal(|ui| {
            ui.label("name");
            let mut auto_name = d.name.is_empty();
            let hint_name = d.auto_name();
            ui.add(egui::TextEdit::singleline(&mut d.name).hint_text(hint_name).desired_width(150.0));
            if ui.checkbox(&mut auto_name, "auto").changed() && auto_name {
                d.name.clear();
            }
        });
        if ui.add(egui::Button::new(RichText::new("Run analysis").strong()).min_size(egui::vec2(160.0, 30.0))).clicked() {
            self.run_3d(plane);
        }
    }

    pub fn run_3d_public(&mut self, plane: &Plane) {
        self.run_3d(plane)
    }

    /// Run a 3D analysis with an explicit definition, auto-polar count and
    /// per-foil default 2D polar settings (without overwriting `self.pui.def`
    /// or `self.pui.auto_polars`).
    pub(crate) fn run_3d_with_def(
        &mut self,
        plane: &Plane,
        mut def: PlanePolarDef,
        auto_polars: usize,
        foil_defaults: &HashMap<String, foiley_foil2d::AnalysisSettings>,
    ) {
        if def.name.is_empty() {
            def.name = def.auto_name();
        }
        if let Err(e) = def.validate() {
            self.notify(e, true);
            return;
        }
        let db = self.foil_db();
        let missing: Vec<String> = plane.foil_names().into_iter().filter(|n| !db.has_foil(n)).collect();
        if !missing.is_empty() {
            self.notify(format!("load these foils first: {}", missing.join(", ")), true);
            return;
        }
        let title = format!("{} - {}", plane.name, def.name);
        if def.kind == PolarKind::TrimmedGlide && self.pui.plots == DEFAULT_3D_PLOTS {
            self.pui.plots = TRIMMED_GLIDE_PLOTS;
        }
        if def.viscous && auto_polars > 0 {
            // Always run auto-polar planning on a worker thread so the UI never
            // freezes during VLM2 meshing/LU factorization for T1..T9.
            let target = PolarTarget::with_inputs(plane, db.clone());
            let job = JobKind::PrepareAutoPolars { plane: plane.clone(), foils: self.project.foils.clone(), db, def: def.clone(), count: auto_polars, defaults: foil_defaults.clone() };
            self.submit(format!("2D polars for {}", plane.name), job, Pending::AutoPolarsThen(Box::new((plane.clone(), def, target))));
            return;
        }
        self.submit(title, JobKind::PlanePolar { plane: plane.clone(), db: (*db).clone(), def }, Pending::PlanePolar(PolarTarget::new(plane)));
    }

    pub(crate) fn run_3d(&mut self, plane: &Plane) {
        let def = self.pui.def.clone();
        let auto_polars = self.pui.auto_polars;
        self.run_3d_with_def(plane, def, auto_polars, &HashMap::new());
    }

    pub(crate) fn analysis_preview(&mut self, selected: Option<usize>) -> AnalysisPreview {
        let plane = &self.project.planes[self.sel_plane];
        let polar = selected.map(|i| &self.project.plane_polars[i]);
        let def = polar.and_then(|p| p.def.as_ref()).unwrap_or(&self.pui.def);
        let method = def.method;
        let polar = polar.filter(|p| p.plane == plane.name);
        let point = polar.and_then(|p| p.points.get(self.pui.sel_point));
        let foils = polar.map(|p| p.renamed.foils.clone()).unwrap_or_default();
        let base_options = foiley_aero3d::analysis::mesh_options(def, &HashMap::new(), &HashMap::new());
        let (options, baseline) = if let Some(point) = point {
            let (mut options, deflected) = point_mesh_options(def, point.ctrl);
            options.elevator = def.elevator_trim.zip(point.elevator_deg).filter(|(_, deg)| *deg != 0.0).map(|(trim, deg)| (trim.wing, deg));
            let baseline = (deflected || options.elevator.is_some()).then_some(base_options);
            (options, baseline)
        } else {
            (base_options, None)
        };
        let mesh_key = self.ensure_mesh(options);
        let base_mesh_hash = baseline.map(|options| self.ensure_base_mesh_hash(options, &foils));
        AnalysisPreview { mesh_key, method, base_mesh_hash }
    }

    pub(crate) fn analysis_viewport(&mut self, ui: &mut egui::Ui, plane: &Plane, selected: Option<usize>, preview: &AnalysisPreview) {
        let mesh = self.pui.mesh.as_ref().filter(|m| m.0 == preview.mesh_key).map(|m| &m.1);
        let point_idx = self.pui.sel_point;
        let selected = selected.and_then(|polar_idx| {
            let polar = &self.project.plane_polars[polar_idx];
            polar.points.get(point_idx).map(|point| (polar_idx, polar, point))
        });
        let cached = if let (Some((polar_idx, polar, point)), Some(mesh), Some(hash)) = (selected, mesh, self.pui.mesh_hash) {
            let key = AnalysisOverlayKey {
                plane_idx: self.sel_plane,
                point: FieldRevision {
                    project: self.version.project,
                    revision: self.version.revision,
                    polar: polar_idx,
                    point: point_idx,
                },
                mesh_key: preview.mesh_key,
                base_mesh_hash: preview.base_mesh_hash,
            };
            let cache = &mut self.pui.analysis_overlay_cache;
            if cache.as_ref().is_none_or(|cached| cached.key != key) {
                let verified = verify_analysis_mesh_match(plane, polar, point, mesh, hash, preview.base_mesh_hash);
                let (cp_range, overlay) = if verified.is_ok() {
                    (
                        cp_display_range(&point.cp),
                        result_overlay(plane, mesh, point, preview.method),
                    )
                } else {
                    (None, Overlay::default())
                };
                *cache = Some(CachedAnalysisOverlay { key, verified, cp_range, overlay });
            }
            cache.as_ref()
        } else {
            self.pui.analysis_overlay_cache = None;
            None
        };
        let empty_overlay = Overlay::default();
        let point = selected.map(|(_, _, point)| point);
        let verified_point = point.filter(|_| cached.is_some_and(|cache| cache.verified.is_ok()));
        let field = if self.pui.color_cp {
            cached.and_then(|cache| {
                let point = verified_point?;
                let (min, max) = cache.cp_range?;
                Some(ColorField {
                    values: &point.cp,
                    min,
                    max,
                    label: if preview.method.is_panel() { "Cp".into() } else { "dCp (loading)".into() },
                    revision: cache.key.point,
                })
            })
        } else {
            None
        };
        let hover_fmt = |idx| mesh.map(|m| format_panel_hover(plane, m, idx, verified_point.map(|p| (p, preview.method)))).unwrap_or_default();
        let input = ViewportInput {
            plane_id: self.sel_plane,
            mesh: mesh.map(|m| (preview.mesh_key, m)),
            field: field.as_ref(),
            overlay: cached.map_or(&empty_overlay, |cache| &cache.overlay),
            show_edges: self.pui.edges,
            highlight: SelectionHighlight::None,
            hover_label: Some(&hover_fmt),
            notice: cached.and_then(|cache| cache.verified.err()),
        };
        view3d::show(ui, "plane_analysis", &mut self.pui.cam, &mut self.view3d_prefs, &mut self.pui.view_cache, &self.view3d_gl, &input);
    }

    pub(crate) fn results_3d(&mut self, ui: &mut egui::Ui, plane: &Plane) {
        let selected = self.selected_plane_polar_index();
        if selected.map(|i| &self.project.plane_polars[i]).is_some_and(|p| self.pui.is_outdated(&p.plane, &p.name)) {
            ui.label(RichText::new(EDITED_SINCE).color(Color32::from_rgb(230, 160, 60)));
        }
        let sel = selected.map(|i| &self.project.plane_polars[i]);
        if self.pui.plots == DEFAULT_3D_PLOTS && sel.and_then(|p| p.def.as_ref()).is_some_and(|d| d.kind == PolarKind::TrimmedGlide) {
            self.pui.plots = TRIMMED_GLIDE_PLOTS;
        }
        let w = ui.available_width();
        ui.horizontal_wrapped(|ui| {
            ui.checkbox(&mut self.pui.show_3d, "3D view");
            if let Some(p) = sel {
                if !p.points.is_empty() {
                    let n = p.points.len();
                    self.pui.sel_point = self.pui.sel_point.min(n - 1);
                    ui.label("point:");
                    ui.add(egui::Slider::new(&mut self.pui.sel_point, 0..=n - 1).show_value(false));
                    let o = &p.points[self.pui.sel_point];
                    ui.label(RichText::new(format!("alpha {:.2}  V {:.2}  CL {:.4}  CD {:.5}  Cm {:.4}  L/D {:.1}", o.alpha, o.velocity, o.cl, o.cd, o.cm, o.ld())).strong());
                    if let Some(deg) = o.elevator_deg {
                        ui.label(format!("Elevator {deg:+.2}°"));
                    }
                    for wn in o.warnings.iter().take(2) {
                        ui.label(RichText::new("!").color(Color32::from_rgb(230, 160, 60))).on_hover_text(wn);
                    }
                    if let Some(e) = &o.stability_error {
                        ui.label(RichText::new("no stability").color(Color32::from_rgb(230, 160, 60))).on_hover_text(e);
                    }
                }
            }
        });
        let mut series = Vec::new();
        for p in self.project.plane_polars.iter().filter(|p| self.pui.visible.contains(&(p.plane.clone(), p.name.clone()))) {
            if p.def.as_ref().is_some_and(|d| d.kind == PolarKind::TrimmedGlide) {
                ui.horizontal_wrapped(|ui| {
                    ui.label(RichText::new(format!("{} {}", p.plane, p.name)).color(series_color(series.len())));
                    if let Some((sink, glide)) = p.trimmed_glide_extrema() {
                        ui.label(format!("Min sampled sink {:.3} m/s at {:.1} m/s · Best sampled L/D {:.1} at {:.1} m/s", sink.vz(), sink.velocity, glide.ld(), glide.velocity));
                    }
                    if !p.failed.is_empty() {
                        ui.label(format!("{} speeds unavailable", p.failed.len())).on_hover_text(p.failed.iter().take(12).cloned().collect::<Vec<_>>().join("\n"));
                    }
                });
            }
            series.push((format!("{} {}", p.plane, p.name), PolarPlotPoints::completed(p)));
        }
        for j in self.jobs.jobs() {
            if self.current_job(j.id) && j.kind == "3D polar" && !j.status().is_finished() {
                // Snapshot the selectable plot values, then release the job lock before sorting and drawing.
                let mut pts: Vec<_> = j.partial.lock().unwrap().plane_points
                    .iter()
                    .map(LivePlotPoint::new)
                    .collect();
                if !pts.is_empty() {
                    pts.sort_by(|a, b| a.order.total_cmp(&b.order));
                    series.push((format!("{} (running)", j.title), PolarPlotPoints::Running(pts)));
                }
            }
        }
        let h = ui.available_height();
        let top_h = if self.pui.show_3d { h * 0.5 } else { h * 0.62 };
        // The colour-keyed trim summaries already name these curves.
        let show_legend = series.len() <= 5 && !series.iter().all(|(_, points)| matches!(points, PolarPlotPoints::Completed(_, Some(_))));
        let mut clicked: Option<usize> = None;
        egui::Grid::new("plots3").num_columns(2).show(ui, |ui| {
            for k in 0..4 {
                ui.vertical(|ui| {
                    ui.set_width(w / 2.0 - 8.0);
                    ui.horizontal(|ui| {
                        let (mut x, mut y) = self.pui.plots[k];
                        widgets::pick(ui, &format!("p3y{k}"), &mut y, &VARS3);
                        ui.label("vs");
                        widgets::pick(ui, &format!("p3x{k}"), &mut x, &VARS3);
                        self.pui.plots[k] = (x, y);
                    });
                    let (xv, yv) = self.pui.plots[k];
                    let mut plot = Plot::new(format!("p3{k}")).height(top_h / 2.0 - 34.0);
                    if show_legend {
                        plot = plot.legend(Legend::default().position(egui_plot::Corner::RightBottom));
                    }
                    plot.x_axis_label(VARS3[xv]).y_axis_label(VARS3[yv]).show(ui, |pu| {
                        for (i, (name, pts)) in series.iter().enumerate() {
                            let xy = pts.coordinates(xv, yv);
                            let col = series_color(i);
                            for (segment, values) in pts.line_segments(xv, yv, &xy).into_iter().enumerate() {
                                let mut line = Line::new(name.clone(), PlotPoints::from(values)).id(egui::Id::new((name, segment))).color(col);
                                if matches!(pts, PolarPlotPoints::Running(_)) {
                                    line = line.style(egui_plot::LineStyle::dashed_dense());
                                }
                                pu.line(line);
                            }
                            pu.points(Points::new(name.clone(), PlotPoints::from(xy)).radius(2.5_f32).color(col));
                        }
                        if let Some(p) = sel {
                            if let Some(o) = p.points.get(self.pui.sel_point) {
                                pu.points(Points::new("selected", PlotPoints::from(vec![[var3(o, xv), var3(o, yv)]])).radius(6.0_f32).shape(MarkerShape::Circle).filled(false).color(Color32::YELLOW));
                            }
                            if pu.response().clicked() {
                                if let Some(c) = pu.pointer_coordinate() {
                                    let b = pu.plot_bounds();
                                    let best = p.points.iter().enumerate().map(|(i, o)| (i, ((var3(o, xv) - c.x) / b.width()).powi(2) + ((var3(o, yv) - c.y) / b.height()).powi(2))).filter(|d| d.1.is_finite()).min_by(|a, b| a.1.total_cmp(&b.1));
                                    if let Some((i, d)) = best {
                                        if d < 0.003 {
                                            clicked = Some(i);
                                        }
                                    }
                                }
                            }
                        }
                    });
                });
                if k % 2 == 1 {
                    ui.end_row();
                }
            }
        });
        if let Some(i) = clicked {
            self.pui.sel_point = i;
        }
        let preview = self.pui.show_3d.then(|| self.analysis_preview(selected));
        ui.separator();
        let rest = ui.available_height();
        let left_w = if self.pui.show_3d { (w * 0.45).max(200.0) } else { w };
        let mut open_optim: Option<((String, String), usize, f64)> = None;
        ui.horizontal(|ui| {
            ui.allocate_ui_with_layout(egui::vec2(left_w, rest), egui::Layout::top_down(egui::Align::LEFT), |ui| {
                ui.set_max_width(left_w);
                ui.horizontal(|ui| {
                    ui.label("span distribution:");
                    widgets::pick(ui, "spanvar", &mut self.pui.span_var, &SPANVARS);
                });
                // Wing station picker & "Optimise this wing section" shortcut
                let mut active_station_y: Option<f64> = None;
                if let Some(p) = selected.map(|i| &self.project.plane_polars[i]) {
                    let wings = p.strip_wings();
                    if !wings.is_empty() {
                        if !wings.contains(&self.pui.sel_station_wing) {
                            self.pui.sel_station_wing = wings[0];
                            self.pui.sel_station_y = None;
                        }
                        let st_wing = self.pui.sel_station_wing;
                        let polar_plane = self.project.planes.iter().find(|pl| pl.name == p.plane);
                        let stations = p.wing_stations(polar_plane, st_wing);
                        if !stations.is_empty() {
                            // Default to a starboard mid-span station (~45% semi-span)
                            let sel_idx = match self.pui.sel_station_y {
                                Some(y) => stations.iter().enumerate().min_by(|a, b| (a.1.span_pos - y).abs().total_cmp(&(b.1.span_pos - y).abs())).map(|(i, _)| i).unwrap_or(0),
                                None => {
                                    let idx = stations
                                        .iter()
                                        .enumerate()
                                        .filter(|(_, s)| s.span_pos >= 0.0)
                                        .min_by(|a, b| (a.1.span_frac - 0.45).abs().total_cmp(&(b.1.span_frac - 0.45).abs()))
                                        .map(|(i, _)| i)
                                        .unwrap_or(stations.len() / 2);
                                    self.pui.sel_station_y = Some(stations[idx].span_pos);
                                    idx
                                }
                            };
                            let st = &stations[sel_idx];
                            active_station_y = Some(st.span_pos);
                            ui.horizontal_wrapped(|ui| {
                                if wings.len() > 1 {
                                    egui::ComboBox::from_id_salt("stwing").width(86.0).selected_text(&st.wing_name).show_ui(ui, |ui| {
                                        for &wi in &wings {
                                            let wname = p.wing_name_for_strip(polar_plane, wi);
                                            if ui.selectable_value(&mut self.pui.sel_station_wing, wi, wname).changed() {
                                                self.pui.sel_station_y = None;
                                            }
                                        }
                                    });
                                }
                                let st_label = format!("y {:.3} m ({:.0}%)", st.span_pos, st.span_frac * 100.0);
                                egui::ComboBox::from_id_salt("stpos").width(120.0).selected_text(st_label).show_ui(ui, |ui| {
                                    for s in &stations {
                                        let txt = format!("y {:+.3} m ({:.0}%, c {:.3} m)", s.span_pos, s.span_frac * 100.0, s.chord);
                                        if ui.selectable_label((s.span_pos - st.span_pos).abs() < 1e-6, txt).clicked() {
                                            self.pui.sel_station_y = Some(s.span_pos);
                                        }
                                    }
                                });
                                if let Some(sr) = p.strip_at(self.pui.sel_point, st_wing, st.span_pos) {
                                    let foil_txt = st.foil.as_deref().unwrap_or("");
                                    ui.label(RichText::new(format!("Cl {:.3}  Re {:.0}k  {foil_txt}", sr.cl, sr.re / 1e3)).small());
                                }
                                if ui
                                    .button(RichText::new("Optimise this wing section").strong())
                                    .on_hover_text("Load slow flight, cruise and fast glide from this wing station into the 2D airfoil optimiser (or click the span plot to pick a station)")
                                    .clicked()
                                {
                                    open_optim = Some(((p.plane.clone(), p.name.clone()), st_wing, st.span_pos));
                                }
                            });
                        }
                    }
                }
                let mut clicked_span_y: Option<f64> = None;
                let plot_h = ui.available_height().max(80.0);
                Plot::new("span").height(plot_h).legend(Legend::default()).x_axis_label("span position (m)").show(ui, |pu| {
                    if let Some(p) = selected.map(|i| &self.project.plane_polars[i]) {
                        if let Some(o) = p.points.get(self.pui.sel_point) {
                            let mac = p.ref_dims.2.max(1e-9);
                            let nw = o.strips.iter().map(|s| s.wing).max().map(|m| m + 1).unwrap_or(0);
                            for wi in 0..nw {
                                let pts: Vec<[f64; 2]> = o
                                    .strips
                                    .iter()
                                    .filter(|s| s.wing == wi)
                                    .map(|s| {
                                        let v = match self.pui.span_var {
                                            0 => s.cl,
                                            1 => s.cl * s.chord / mac,
                                            2 => s.cdi,
                                            3 => s.cdv,
                                            4 => s.ai,
                                            5 => s.re,
                                            6 => s.xtr_top,
                                            7 => s.xtr_bot,
                                            8 => s.lift_per_span,
                                            9 => s.bending,
                                            _ => s.alpha_eff,
                                        };
                                        [s.span_pos, v]
                                    })
                                    .collect();
                                if pts.is_empty() {
                                    continue;
                                }
                                let name = p.wing_name_for_strip(Some(plane), wi);
                                pu.line(Line::new(name.clone(), PlotPoints::from(pts.clone())).color(series_color(wi)));
                                pu.points(Points::new(name, PlotPoints::from(pts)).radius(1.5_f32).color(series_color(wi)));
                            }
                            if let Some(sy) = active_station_y {
                                pu.vline(egui_plot::VLine::new("selected station", sy).color(Color32::from_rgb(255, 200, 60)).style(egui_plot::LineStyle::dashed_dense()));
                            }
                            if pu.response().clicked() {
                                if let Some(c) = pu.pointer_coordinate() {
                                    clicked_span_y = Some(c.x);
                                }
                            }
                        }
                    }
                });
                if let (Some(cx), Some(p)) = (clicked_span_y, selected.map(|i| &self.project.plane_polars[i])) {
                    if let Some(sr) = p.strip_at(self.pui.sel_point, self.pui.sel_station_wing, cx) {
                        self.pui.sel_station_y = Some(sr.span_pos);
                    }
                }
            });
            if let Some(preview) = preview.as_ref() {
                ui.vertical(|ui| {
                    ui.horizontal(|ui| {
                        ui.checkbox(&mut self.pui.color_cp, "colour by Cp");
                        ui.checkbox(&mut self.pui.edges, "edges");
                    });
                    self.analysis_viewport(ui, plane, selected, preview);
                });
            }
        });
        if let Some((polar_key, wing, span_pos)) = open_optim {
            self.open_section_optimiser(polar_key, wing, span_pos);
        }
    }
}

pub(crate) fn ranges_editor(ui: &mut egui::Ui, ranges: &mut Vec<ControlRange>, plane: &Plane) {
    let mut del = None;
    for (i, r) in ranges.iter_mut().enumerate() {
        ui.horizontal(|ui| {
            ui.label(r.target.label(plane));
            ui.add(egui::DragValue::new(&mut r.min).speed(0.1).prefix("min "));
            ui.add(egui::DragValue::new(&mut r.max).speed(0.1).prefix("max "));
            if ui.small_button("x").clicked() {
                del = Some(i);
            }
        });
    }
    if let Some(i) = del {
        ranges.remove(i);
    }
    ui.menu_button("+ range", |ui| {
        let mut opts = vec![(ControlTarget::Velocity, 10.0, 20.0), (ControlTarget::Alpha, 0.0, 6.0), (ControlTarget::Beta, -5.0, 5.0), (ControlTarget::CogX, 0.1, 0.2)];
        for (w, f, _) in flap_targets(plane) {
            opts.push((ControlTarget::Flap { wing: w, index: f }, -10.0, 10.0));
        }
        for (wi, _) in plane.wings.iter().enumerate() {
            opts.push((ControlTarget::Tilt { wing: wi }, -3.0, 3.0));
        }
        for (t, a, b) in opts {
            if ui.button(t.label(plane)).clicked() {
                ranges.push(ControlRange { target: t, min: a, max: b });
                ui.close();
            }
        }
    });
}
