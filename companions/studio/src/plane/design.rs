//! Plane design module: wings, bodies, masses and the geometry summary.

use super::*;

impl App {
    /// Import an STL / STEP file into body `body` of plane `plane` as a
    /// background job (F024); the result is applied when the job finishes.
    pub fn import_cad_body(&mut self, plane: usize, body: usize, path: &std::path::Path, unit: Option<f64>) {
        let Some(format) = CadFormat::from_path(path) else {
            self.notify(format!("{}: CAD files must be .stl, .step or .stp", path.display()), true);
            return;
        };
        let bytes = match std::fs::read(path) {
            Ok(b) => b,
            Err(e) => {
                self.notify(format!("{}: {e}", path.display()), true);
                return;
            }
        };
        let Some(pl) = self.project.planes.get(plane) else { return };
        let plane_name = pl.name.clone();
        let name = path.file_stem().map(|s| s.to_string_lossy().to_string()).unwrap_or_else(|| "Fuselage".into());
        let file = path.file_name().map(|s| s.to_string_lossy().to_string()).unwrap_or_default();
        let req = CadImport { name, format, bytes, unit, target_triangles: 3000, body };
        self.submit(format!("import {file}"), JobKind::CadImport(req), Pending::CadImport { plane: plane_name });
    }

    /// Write an .avl file and the foil files it names beside it.  A foil file
    /// that is already there with other coordinates is replaced only on request.
    fn export_avl(&mut self, path: &std::path::Path, geometry: &str, foils: &[(String, String)]) {
        let dir = path.parent().map(|d| d.to_path_buf()).unwrap_or_default();
        let changed: Vec<&str> = foils.iter().filter(|(name, text)| std::fs::read(dir.join(name)).is_ok_and(|old| old != text.as_bytes())).map(|(name, _)| name.as_str()).collect();
        if !changed.is_empty() {
            let replace = rfd::MessageDialog::new()
                .set_level(rfd::MessageLevel::Warning)
                .set_title("AVL export")
                .set_description(format!("{} in {} already exist with other coordinates. Replace them?", changed.join(", "), dir.display()))
                .set_buttons(rfd::MessageButtons::YesNo)
                .show();
            if replace != rfd::MessageDialogResult::Yes {
                self.notify("AVL export cancelled: nothing was written", false);
                return;
            }
        }
        let files = std::iter::once((path.to_path_buf(), geometry)).chain(foils.iter().map(|(name, text)| (dir.join(name), text.as_str())));
        for (file, text) in files {
            if let Err(e) = std::fs::write(&file, text) {
                self.notify(format!("AVL export stopped at {}: {e}", file.display()), true);
                return;
            }
        }
        self.notify(format!("wrote {} and {} foil file(s)", path.display(), foils.len()), false);
    }

    pub fn plane_design(&mut self, ui: &mut egui::Ui) {
        if self.project.planes.is_empty() {
            ui.label("No plane in the project. Use '+ New plane' in the explorer or import an xflr5/flow5 .xml file.");
            return;
        }
        self.sel_plane = self.sel_plane.min(self.project.planes.len() - 1);
        let foil_names: Vec<String> = self.project.foils.iter().map(|f| f.name.clone()).collect();
        let mut edited = self.project.planes[self.sel_plane].clone();
        let db = self.foil_db();
        let mut cad_request = None;
        let editor_max = (ui.available_width() - 320.0).max(160.0);
        egui::SidePanel::left("plane_left").resizable(true).default_width(560.0).max_width(editor_max).show_inside(ui, |ui| {
            egui::ScrollArea::both().auto_shrink([false, true]).show(ui, |ui| {
                let p = &mut edited;
                ui.horizontal(|ui| {
                    let label = ui.label("Plane");
                    let (field, renamed) = widgets::name_edit(ui, ("plane name", self.sel_plane), &p.name, None);
                    field.labelled_by(label.id);
                    if let Some(name) = renamed {
                        p.name = name;
                    }
                });
                ui.horizontal(|ui| {
                    ui.selectable_value(&mut self.pui.design_tab, 0, "Wings");
                    ui.selectable_value(&mut self.pui.design_tab, 1, "Fuselage");
                    ui.selectable_value(&mut self.pui.design_tab, 2, "Masses");
                    ui.selectable_value(&mut self.pui.design_tab, 3, "Summary");
                });
                ui.separator();
                match self.pui.design_tab {
                    0 => wings_editor(ui, p, &mut self.pui.sel_wing, &foil_names),
                    1 => cad_request = fuse_editor(ui, p, &mut self.pui.sel_body),
                    2 => masses_editor(ui, p),
                    _ => summary(ui, p, &db),
                }
            });
        });
        if let Some((path, unit, body)) = cad_request {
            self.import_cad_body(self.sel_plane, body, &path, unit);
        }
        self.edit_active_plane(edited);
        egui::CentralPanel::default().show_inside(ui, |ui| {
            ui.horizontal(|ui| {
                ui.checkbox(&mut self.pui.view_thick, "thick surfaces (panel-method mesh)");
                ui.checkbox(&mut self.pui.edges, "panel edges");
                ui.menu_button("Export", |ui| {
                    let plane_now = self.project.planes[self.sel_plane].clone();
                    if ui.button("AVL geometry (.avl + foil files)").clicked() {
                        if let Some(path) = crate::file_dialog(ui.ctx()).and_then(|dialog| dialog.set_file_name(format!("{}.avl", plane_now.name)).save_file()) {
                            let geometry = foiley_aero3d::export::avl(&plane_now, &db, 0.0);
                            let foils = foiley_aero3d::export::avl_foil_files(&plane_now, &self.project.foils);
                            self.export_avl(&path, &geometry, &foils);
                            self.export_notes(&foiley_aero3d::export::avl_omissions(&plane_now));
                        }
                        ui.close();
                    }
                    if ui.button("AVL mass file (.mass)").clicked() {
                        if let Some(path) = crate::file_dialog(ui.ctx()).and_then(|dialog| dialog.set_file_name(format!("{}.mass", plane_now.name)).save_file()) {
                            self.export(&path, foiley_aero3d::export::avl_mass(&plane_now, &db));
                        }
                        ui.close();
                    }
                    if ui.button("Panel mesh (.stl)").clicked() {
                        if let Some(path) = crate::file_dialog(ui.ctx()).and_then(|dialog| dialog.set_file_name(format!("{}.stl", plane_now.name)).save_file()) {
                            match foiley_aero3d::export::stl_mesh(&plane_now, &db, self.pui.view_thick) {
                                Ok(b) => self.export(&path, b),
                                Err(e) => self.notify(e.to_string(), true),
                            }
                        }
                        ui.close();
                    }
                    if ui.button("xflr5 plane XML").clicked() {
                        if let Some(path) = crate::file_dialog(ui.ctx()).and_then(|dialog| dialog.set_file_name(format!("{}.xml", plane_now.name)).save_file()) {
                            let (text, notes) = foiley_aero3d::xml::write_plane_notes(&plane_now);
                            self.export(&path, text);
                            self.export_notes(&notes);
                        }
                        ui.close();
                    }
                });
                hint(ui, "orange = control surfaces; the mesh is rebuilt in the background after each edit");
            });
            let opts = MeshOptions { thick: self.pui.view_thick, include_fuse: true, fuse_in_thin: true, ..Default::default() };
            let key = self.ensure_mesh(opts);
            let plane = &self.project.planes[self.sel_plane];
            let inertia = plane.inertia(&db);
            let mut ov = Overlay { lines: vec![], points: vec![] };
            if inertia.mass > 0.0 {
                ov.points.push((inertia.cog, Color32::YELLOW, format!("CoG {:.3} kg", inertia.mass)));
            }
            for pm in &plane.point_masses {
                ov.points.push((pm.position, Color32::from_rgb(255, 120, 200), pm.tag.clone()));
            }
            let highlight = match self.pui.design_tab {
                0 => SelectionHighlight::Wing(self.pui.sel_wing),
                1 => SelectionHighlight::Body(self.pui.sel_body),
                _ => SelectionHighlight::None,
            };
            let clicked = {
                let mesh = self.pui.mesh.as_ref().filter(|m| m.0 == key).map(|m| &m.1);
                let hover_fmt = |idx: usize| mesh.map(|m| format_panel_hover(plane, m, idx, None)).unwrap_or_default();
                let vp_in = ViewportInput {
                    plane_id: self.sel_plane,
                    mesh: mesh.map(|m| (key, m)),
                    field: None,
                    overlay: &ov,
                    show_edges: self.pui.edges,
                    highlight,
                    hover_label: Some(&hover_fmt),
                    notice: None,
                };
                let ev = view3d::show(ui, "plane_design", &mut self.pui.cam, &mut self.view3d_prefs, &mut self.pui.view_cache, &self.view3d_gl, &vp_in);
                ev.clicked_panel.and_then(|idx| mesh.and_then(|m| m.panels.get(idx)).map(|p| (p.body_id, p.wing)))
            };
            if let Some((body_id, wing)) = clicked {
                if let Some(b) = body_id {
                    if b < plane.fuses.len() {
                        self.pui.sel_body = b;
                        self.pui.design_tab = 1;
                    }
                } else if wing < plane.wings.len() {
                    self.pui.sel_wing = wing;
                    self.pui.design_tab = 0;
                }
            }
        });
    }
}

pub(crate) fn flap_targets(p: &Plane) -> Vec<(usize, usize, String)> {
    // flaps: surfaces whose both foils carry a hinge; numbered left tip -> right tip per wing
    let mut out = vec![];
    for (wi, w) in p.wings.iter().enumerate() {
        let n = w.sections.len().saturating_sub(1);
        let sides = if w.two_sided { 2 } else { 1 };
        for k in 0..n * sides {
            out.push((wi, k, format!("{} flap {}", w.name, k + 1)));
        }
    }
    out
}

pub(crate) fn spacing_pick(ui: &mut egui::Ui, id: String, s: &mut Spacing) {
    egui::ComboBox::from_id_salt(id).width(70.0).selected_text(format!("{s:?}")).show_ui(ui, |ui| {
        for v in Spacing::ALL {
            ui.selectable_value(s, v, v.label());
        }
    });
}

pub(crate) fn wings_editor(ui: &mut egui::Ui, p: &mut Plane, sel: &mut usize, foils: &[String]) {
    ui.horizontal_wrapped(|ui| {
        for (i, w) in p.wings.iter().enumerate() {
            ui.selectable_value(sel, i, &w.name).on_hover_text(w.kind.label());
        }
    });
    ui.horizontal(|ui| {
        let f0 = foils.first().cloned().unwrap_or_default();
        let f1 = foils.get(1).cloned().unwrap_or_else(|| f0.clone());
        ui.menu_button("+ wing", |ui| {
            if ui.button("main wing").clicked() {
                p.wings.push(Wing::default_main(&f0));
                ui.close();
            }
            if ui.button("elevator").clicked() {
                p.wings.push(Wing::default_elevator(&f1));
                ui.close();
            }
            if ui.button("fin").clicked() {
                p.wings.push(Wing::default_fin(&f1));
                ui.close();
            }
        });
        if !p.wings.is_empty() && ui.button("duplicate").clicked() {
            let mut w = p.wings[*sel].clone();
            w.name = format!("{} copy", w.name);
            p.wings.push(w);
        }
        if p.wings.len() > 1 && ui.button("delete").clicked() {
            p.wings.remove(*sel);
        }
    });
    *sel = (*sel).min(p.wings.len().saturating_sub(1));
    let Some(w) = p.wings.get_mut(*sel) else { return };
    egui::Grid::new("wingprops").num_columns(4).show(ui, |ui| {
        ui.label("name");
        ui.text_edit_singleline(&mut w.name);
        ui.label("type");
        egui::ComboBox::from_id_salt("wkind").selected_text(w.kind.label()).show_ui(ui, |ui| {
            for k in WingKind::ALL {
                ui.selectable_value(&mut w.kind, k, k.label());
            }
        });
        ui.end_row();
        ui.label("position x, y, z (m)").on_hover_text("root leading-edge reference point in plane axes (x aft, y right, z up)");
        widgets::vec3_drag(ui, &mut w.position, 0.005);
        ui.label("tilt (deg)").on_hover_text("incidence about y; + = nose up");
        ui.add(egui::DragValue::new(&mut w.ry).speed(0.1));
        ui.end_row();
        ui.label("rotation about x (deg)").on_hover_text("90 turns a one-sided wing into a vertical fin (-90 for a left half)");
        ui.horizontal(|ui| {
            ui.add(egui::DragValue::new(&mut w.rx).speed(1.0));
            ui.label("about z").on_hover_text("applied last; sets the toe angle of a fin");
            ui.add(egui::DragValue::new(&mut w.rz).speed(0.1));
        });
        ui.label("structural mass (kg)").on_hover_text("distributed over the wing volume for inertia");
        ui.add(egui::DragValue::new(&mut w.mass).speed(0.01).range(0.0..=1e6));
        ui.end_row();
        ui.horizontal(|ui| {
            ui.checkbox(&mut w.two_sided, "two-sided").on_hover_text("build both halves (unchecked: single surface, e.g. fin)");
            if !w.two_sided {
                ui.checkbox(&mut w.left_half, "left half").on_hover_text("build the half on the left (-y) from the left foils, as flow5 and xflr5 do for fins");
            }
        });
        ui.checkbox(&mut w.symmetric, "symmetric foils").on_hover_text("left foils follow the right foils");
        ui.checkbox(&mut w.close_inner, "close root").on_hover_text("close the root side (panel method)");
        ui.end_row();
    });
    ui.label(RichText::new(format!("span {:.3} m | area {:.4} m2 | MAC {:.4} m | AR {:.2} | taper {:.2} | sweep {:.1} deg", w.planform_span(), w.planform_area(), w.mac(), w.aspect_ratio(), w.taper(), w.sweep())).small());
    ui.separator();
    ui.label(RichText::new("Sections (root to tip)").strong());
    hint(ui, "dihedral, panel counts and distributions apply to the panel outboard of a section");
    let mut action: Option<(usize, u8)> = None;
    egui::ScrollArea::horizontal().show(ui, |ui| {
        egui::Grid::new("sections").striped(true).num_columns(12).show(ui, |ui| {
            for h in ["", "y (m)", "chord (m)", "offset (m)", "dihedral", "twist", "foil (right)", "foil (left)", "nx", "x-dist", "ny", "y-dist"] {
                ui.label(RichText::new(h).strong());
            }
            ui.end_row();
            let n = w.sections.len();
            let sym = w.symmetric;
            for (i, s) in w.sections.iter_mut().enumerate() {
                ui.menu_button(format!("{}", i + 1), |ui| {
                    if ui.button("insert after (split)").clicked() {
                        action = Some((i, 0));
                        ui.close();
                    }
                    if n > 2 && ui.button("delete").clicked() {
                        action = Some((i, 1));
                        ui.close();
                    }
                });
                ui.add(egui::DragValue::new(&mut s.y).speed(0.005).range(0.0..=1e4));
                ui.add(egui::DragValue::new(&mut s.chord).speed(0.002).range(0.001..=1e3));
                ui.add(egui::DragValue::new(&mut s.offset).speed(0.002));
                ui.add(egui::DragValue::new(&mut s.dihedral).speed(0.1).suffix("°"));
                ui.add(egui::DragValue::new(&mut s.twist).speed(0.1).suffix("°"));
                for (side, f) in [("r", &mut s.foil_right), ("l", &mut s.foil_left)] {
                    if side == "l" && sym {
                        ui.label("=");
                        continue;
                    }
                    egui::ComboBox::from_id_salt(format!("foil{side}{i}")).width(95.0).selected_text(f.clone()).show_ui(ui, |ui| {
                        for name in foils {
                            ui.selectable_value(f, name.clone(), name);
                        }
                    });
                }
                if sym {
                    s.foil_left = s.foil_right.clone();
                }
                ui.add(egui::DragValue::new(&mut s.nx).range(1..=100));
                spacing_pick(ui, format!("xd{i}"), &mut s.xdist);
                ui.add(egui::DragValue::new(&mut s.ny).range(1..=200));
                spacing_pick(ui, format!("yd{i}"), &mut s.ydist);
                ui.end_row();
            }
        });
    });
    match action {
        Some((i, 0)) => {
            if i + 1 < w.sections.len() {
                w.split_section(i);
            } else {
                let mut s = w.sections[i].clone();
                s.y += 0.2 * s.chord.max(0.05);
                w.sections.push(s);
            }
        }
        Some((i, 1)) => {
            w.sections.remove(i);
        }
        _ => {}
    }
    if ui.button("+ tip section").clicked() {
        let last = w.sections.last().cloned().unwrap_or_else(|| WingSection::new(0.0, 0.2, 0.0, ""));
        let mut s = last.clone();
        s.y += 0.25 * last.chord.max(0.1);
        s.chord *= 0.8;
        w.sections.push(s);
    }
}

/// Body list (every entry of `p.fuses`) and the editor of the selected body.
/// Returns a CAD import request (file, unit factor, body index) when the
/// user picked a file; the import itself runs as a job (F024).
pub(crate) fn fuse_editor(ui: &mut egui::Ui, p: &mut Plane, sel: &mut usize) -> Option<(std::path::PathBuf, Option<f64>, usize)> {
    let mut action = None;
    ui.horizontal_wrapped(|ui| {
        for i in 0..p.fuses.len() {
            if ui.selectable_label(*sel == i, body_list::label(p, i)).on_hover_text(p.fuses[i].kind_label()).clicked() {
                action = Some(BodyAction::Select(i));
            }
        }
    });
    ui.horizontal(|ui| {
        if ui.button("+ pod").on_hover_text("add a default pod beside the last body").clicked() {
            action = Some(BodyAction::AddPod);
        }
        if !p.fuses.is_empty() && ui.button("duplicate").clicked() {
            action = Some(BodyAction::Duplicate);
        }
        if !p.fuses.is_empty() && ui.button("remove").on_hover_text("remove the selected body").clicked() {
            action = Some(BodyAction::Remove);
        }
    });
    if let Some(a) = action {
        body_list::apply(p, sel, a);
    }
    let Some(ib) = body_list::selected(p, sel) else {
        hint(ui, "No fuselage. VLM ignores fuselages; the 3D panel method models every body (bodies must not overlap).");
        return None;
    };
    ui.separator();
    ui.label(RichText::new(format!("type: {}", p.fuses[ib].kind_label())).strong());
    let mut import = None;
    ui.horizontal(|ui| {
        static UNITS: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(0);
        let mut u = UNITS.load(std::sync::atomic::Ordering::Relaxed);
        if widgets::pick(ui, "fuseunits", &mut u, &["units: auto", "m", "mm", "cm", "inch", "foot"]) {
            UNITS.store(u, std::sync::atomic::Ordering::Relaxed);
        }
        if ui.button("Import STL / STEP...").on_hover_text("replace this body by a CAD surface; use the triangle panel method to analyse it").clicked() {
            if let Some(path) = crate::file_dialog(ui.ctx()).and_then(|dialog| dialog.add_filter("CAD surface", &["stl", "step", "stp"]).pick_file()) {
                import = Some((path, u));
            }
        }
        let f = &mut p.fuses[ib];
        if f.triangles.is_empty() && f.nurbs.is_none() && ui.button("Convert to NURBS").on_hover_text("edit control points like xflr5 / flow5").clicked() {
            f.nurbs = f.to_nurbs();
        }
        if f.nurbs.is_some() && ui.button("Back to elliptic frames").clicked() {
            f.nurbs = None;
        }
    });
    // the import runs as a job; its notes and errors go to the result panel
    let cad_request = import.map(|(path, u)| (path, [None, Some(1.0), Some(1e-3), Some(1e-2), Some(0.0254), Some(0.3048)][u.min(5)], ib));
    let Some(f) = body_list::selected_mut(p, sel) else { return cad_request };
    if !f.triangles.is_empty() {
        ui.label(format!("{} triangles, length {:.3} m, wetted area {:.4} m2", f.triangles.len(), f.length(), f.wetted_area()));
        egui::Grid::new("fusetri").num_columns(2).show(ui, |ui| {
            ui.label("name");
            ui.text_edit_singleline(&mut f.name);
            ui.end_row();
            ui.label("position x, y, z (m)");
            widgets::vec3_drag(ui, &mut f.position, 0.005);
            ui.end_row();
            num_u(ui, "structural mass", &mut f.mass, 0.01, 0.0..=1e6, " kg", "distributed over the skin");
        });
        return cad_request;
    }
    if let Some(n) = &mut f.nurbs {
        egui::Grid::new("nurbsdeg").num_columns(2).show(ui, |ui| {
            int(ui, "degree along x", &mut n.degree_u, 1..=5, "");
            int(ui, "degree around", &mut n.degree_v, 1..=5, "");
            int(ui, "panels along x", &mut f.nx, 2..=200, "");
            int(ui, "panels around (per side)", &mut f.nh, 2..=60, "");
            num_u(ui, "structural mass", &mut f.mass, 0.01, 0.0..=1e6, " kg", "distributed over the skin");
        });
        ui.label(RichText::new("NURBS frames (right half, points from top to bottom)").strong());
        let mut del = None;
        for (i, fr) in n.frames.iter_mut().enumerate() {
            egui::CollapsingHeader::new(format!("frame {} at x = {:.3}", i + 1, fr.x)).id_salt(format!("nf{i}")).show(ui, |ui| {
                ui.horizontal(|ui| {
                    ui.label("x");
                    if ui.add(egui::DragValue::new(&mut fr.x).speed(0.002)).changed() {
                        let x = fr.x;
                        fr.points.iter_mut().for_each(|pt| pt.x = x);
                    }
                    if ui.small_button("delete frame").clicked() {
                        del = Some(i);
                    }
                });
                for (k, pt) in fr.points.iter_mut().enumerate() {
                    ui.horizontal(|ui| {
                        ui.label(format!("{}", k + 1));
                        ui.add(egui::DragValue::new(&mut pt.y).speed(0.001).prefix("y "));
                        ui.add(egui::DragValue::new(&mut pt.z).speed(0.001).prefix("z "));
                    });
                }
            });
        }
        if let Some(i) = del {
            if n.frames.len() > 2 {
                n.frames.remove(i);
            }
        }
        if ui.button("+ frame").clicked() {
            if let Some(last) = n.frames.last().cloned() {
                let mut fr = last;
                fr.x += 0.1;
                let x = fr.x;
                fr.points.iter_mut().for_each(|pt| pt.x = x);
                n.frames.push(fr);
            }
        }
        return cad_request;
    }
    egui::Grid::new("fuse").num_columns(2).show(ui, |ui| {
        ui.label("name");
        ui.text_edit_singleline(&mut f.name);
        ui.end_row();
        ui.label("position x, y, z (m)");
        widgets::vec3_drag(ui, &mut f.position, 0.005);
        ui.end_row();
        num(ui, "section exponent", &mut f.exponent, 0.1, 1.0..=10.0, "2 = elliptic sections, larger = more rectangular");
        int(ui, "panels along x", &mut f.nx, 2..=200, "");
        int(ui, "panels around (per side)", &mut f.nh, 2..=60, "");
        num_u(ui, "structural mass", &mut f.mass, 0.01, 0.0..=1e6, " kg", "distributed over the skin");
    });
    ui.label(RichText::new("Frames").strong());
    let mut del = None;
    egui::Grid::new("frames").striped(true).num_columns(6).show(ui, |ui| {
        for h in ["", "x (m)", "z centre (m)", "half width (m)", "half height (m)", ""] {
            ui.label(RichText::new(h).strong());
        }
        ui.end_row();
        for (i, fr) in f.frames.iter_mut().enumerate() {
            ui.label(format!("{}", i + 1));
            ui.add(egui::DragValue::new(&mut fr.x).speed(0.002));
            ui.add(egui::DragValue::new(&mut fr.z).speed(0.001));
            ui.add(egui::DragValue::new(&mut fr.half_width).speed(0.001).range(0.0..=100.0));
            ui.add(egui::DragValue::new(&mut fr.half_height).speed(0.001).range(0.0..=100.0));
            if ui.small_button("x").clicked() {
                del = Some(i);
            }
            ui.end_row();
        }
    });
    if let Some(i) = del {
        if f.frames.len() > 2 {
            f.frames.remove(i);
        }
    }
    ui.horizontal(|ui| {
        if ui.button("+ frame").clicked() {
            let last = *f.frames.last().unwrap();
            f.frames.push(FuseFrame { x: last.x + 0.1, ..last });
        }
    });
    if f.validate().is_err() {
        ui.label(RichText::new("frame x positions must increase").color(Color32::from_rgb(230, 80, 70)));
    }
    cad_request
}

pub(crate) fn masses_editor(ui: &mut egui::Ui, p: &mut Plane) {
    hint(ui, "Structural masses are set on each wing / fuselage. Add batteries, servos, ballast... here (plane axes).");
    let mut del = None;
    egui::Grid::new("pm").striped(true).num_columns(6).show(ui, |ui| {
        for h in ["tag", "mass (kg)", "x (m)", "y (m)", "z (m)", ""] {
            ui.label(RichText::new(h).strong());
        }
        ui.end_row();
        for (i, m) in p.point_masses.iter_mut().enumerate() {
            ui.add(egui::TextEdit::singleline(&mut m.tag).desired_width(110.0));
            ui.add(egui::DragValue::new(&mut m.mass).speed(0.005).range(0.0..=1e6));
            ui.add(egui::DragValue::new(&mut m.position.x).speed(0.002));
            ui.add(egui::DragValue::new(&mut m.position.y).speed(0.002));
            ui.add(egui::DragValue::new(&mut m.position.z).speed(0.002));
            if ui.small_button("x").clicked() {
                del = Some(i);
            }
            ui.end_row();
        }
    });
    if let Some(i) = del {
        p.point_masses.remove(i);
    }
    if ui.button("+ point mass").clicked() {
        p.point_masses.push(PointMass { tag: "mass".into(), mass: 0.1, position: Vec3::ZERO });
    }
}

pub(crate) fn summary(ui: &mut egui::Ui, p: &Plane, db: &foiley_aero3d::FoilDb) {
    let i = p.inertia(db);
    egui::Grid::new("summ").striped(true).num_columns(2).show(ui, |ui| {
        let mut row = |a: &str, b: String| {
            ui.label(a);
            ui.label(b);
            ui.end_row();
        };
        if let Some(w) = p.main_wing() {
            row("reference wing", w.name.clone());
            row("span (planform / projected)", format!("{:.4} / {:.4} m", w.planform_span(), w.projected_span()));
            row("area (planform / projected)", format!("{:.5} / {:.5} m2", w.planform_area(), w.projected_area()));
            row("MAC", format!("{:.4} m", w.mac()));
            row("aspect ratio", format!("{:.3}", w.aspect_ratio()));
            let (wl, _) = (i.mass / w.planform_area().max(1e-9), 0);
            row("wing loading", format!("{:.2} kg/m2  ({:.1} g/dm2)", wl, wl * 10.0));
        }
        let (h, v) = p.tail_volumes();
        row("tail volume (horizontal / vertical)", format!("{h:.3} / {v:.4}"));
        row("total mass", format!("{:.4} kg", i.mass));
        row("CoG", format!("({:.4}, {:.4}, {:.4}) m", i.cog.x, i.cog.y, i.cog.z));
        row("Ixx / Iyy / Izz", format!("{:.5} / {:.5} / {:.5} kg m2", i.ixx, i.iyy, i.izz));
        row("Ixz", format!("{:.5} kg m2", i.ixz));
        row("foils used", p.foil_names().join(", "));
    });
}
