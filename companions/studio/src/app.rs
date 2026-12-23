//! The Studio window: the eframe frame loop, project files and the explorer.

use crate::*;

impl App {
    pub(crate) fn replace_project(&mut self, project: Project, path: Option<PathBuf>, dirty: bool) {
        self.invalidate_project_jobs();
        self.version.project += 1;
        self.version.revision = 0;
        self.project = project;
        self.foil_db = None;
        self.path = path;
        self.dirty = dirty;
        self.undo.clear();
        self.redo.clear();
        self.undo_gesture = None;
        self.opening = None;
        self.file_stamp = None;
        self.recovered_from = None;
        if let Some(slot) = &self.autosave {
            slot.clear();
        }
        self.sel_foil = self.project.foils.first().map(|f| f.name.clone());
        self.sel_plane = 0;
        self.fui = Default::default();
        for p in &self.project.foil_polars {
            self.fui.visible.insert(p.key());
        }
        self.pui = Default::default();
        for p in &self.project.plane_polars {
            let key = (p.plane.clone(), p.name.clone());
            self.pui.visible.insert(key.clone());
            self.pui.sel_polar = Some(key);
        }
    }

    pub(crate) fn open_dialog(&mut self) {
        if self.headless { return; }
        if let Some(p) = rfd::FileDialog::new().add_filter("Foiley project", &["foiley", "json"]).pick_file() {
            self.leave(Leave::Open(p));
        }
    }

    /// End the open project for `next`; ask first when it has unsaved changes.
    pub(crate) fn leave(&mut self, next: Leave) {
        if self.dirty {
            self.leaving = Some(next);
        } else {
            self.leave_now(next);
        }
    }

    fn leave_now(&mut self, next: Leave) {
        self.leaving = None;
        match next {
            Leave::New => self.replace_project(Project::starter(), None, false),
            Leave::Open(path) => self.load_async(path),
            Leave::Recover(recovery) => self.load_async(recovery.file),
            Leave::Close => self.closing = true,
        }
    }

    /// The "save the changes?" question.
    fn leave_dialog(&mut self, ctx: &egui::Context) {
        // "Save" ends here once the file is written, whoever asked for it
        if !self.dirty {
            if let Some(next) = self.leaving.take() {
                self.leave_now(next);
            }
        }
        let Some(next) = self.leaving.clone() else { return };
        let action = match &next {
            Leave::New => "starting a new project".to_owned(),
            Leave::Open(path) => format!("opening {}", path.file_name().unwrap_or_default().to_string_lossy()),
            Leave::Recover(recovery) => format!("recovering {}", recovery.label()),
            Leave::Close => "closing Foiley Studio".to_owned(),
        };
        let (mut save, mut discard, mut cancel) = (false, false, false);
        let modal = egui::Modal::new(egui::Id::new("unsaved changes")).show(ctx, |ui| {
            ui.set_width(380.0);
            ui.heading("Unsaved changes");
            ui.label(format!("Save the changes to '{}' before {action}?", self.project.name));
            ui.add_space(8.0);
            ui.horizontal(|ui| {
                ui.add_enabled_ui(!self.io_busy, |ui| save = ui.button(RichText::new("Save").strong()).clicked());
                discard = ui.button("Discard").clicked();
                cancel = ui.button("Cancel").clicked();
                if self.io_busy {
                    ui.spinner();
                }
            });
        });
        if save {
            self.save(false);
        } else if discard {
            // the project stays marked until the next one has really been read
            if next == Leave::Close {
                self.dirty = false;
            }
            self.leave_now(next);
        } else if cancel || modal.should_close() {
            self.leaving = None;
        }
    }

    pub(crate) fn load_async(&mut self, p: PathBuf) {
        self.opening = Some(self.version.revision);
        self.queued_io.push_back(IoTask::Load { owner: self.version.project, path: p });
        self.start_next_io();
    }

    pub(crate) fn save(&mut self, as_new: bool) {
        if self.headless { return; }
        let path = if as_new || self.path.is_none() {
            match rfd::FileDialog::new().add_filter("Foiley project", &["foiley"]).set_file_name(format!("{}.foiley", self.project.name)).save_file() {
                Some(p) => p,
                None => return,
            }
        } else {
            self.path.clone().unwrap()
        };
        if self.changed_on_disk(&path) {
            let overwrite = rfd::MessageDialog::new()
                .set_level(rfd::MessageLevel::Warning)
                .set_title("Foiley Studio")
                .set_description(format!("{} was changed by another program since it was opened here. Overwrite it?", path.display()))
                .set_buttons(rfd::MessageButtons::YesNo)
                .show();
            if overwrite != rfd::MessageDialogResult::Yes {
                return;
            }
        }
        self.save_to(path, false);
    }

    /// Whether the project file was written by someone else since Studio last
    /// read or wrote it.
    pub(crate) fn changed_on_disk(&self, path: &Path) -> bool {
        let Some((known, stamp)) = self.file_stamp.as_ref().filter(|(known, _)| known == path) else { return false };
        std::fs::metadata(known).and_then(|m| m.modified()).is_ok_and(|now| now != *stamp)
    }

    fn autosave_now(&mut self) {
        self.autosave_at = Instant::now();
        let Some(slot) = &self.autosave else { return };
        slot.note_origin(self.path.as_deref());
        let file = slot.file.clone();
        self.save_to(file, true);
    }

    pub(crate) fn save_to(&mut self, path: PathBuf, autosave: bool) {
        self.queued_io.push_back(IoTask::Save { version: self.version, project: self.project.clone(), path, autosave });
        self.start_next_io();
    }

    pub(crate) fn start_next_io(&mut self) {
        // Requests retain their captured project/revision while writes run
        // serially. Ctrl+S and Open remain effective during an autosave.
        if self.io_busy { return; }
        while let Some(task) = self.queued_io.pop_front() {
            if matches!(&task, IoTask::Load { owner, .. } if *owner != self.version.project) { continue; }
            self.io_busy = true;
            let tx = self.io_tx.clone();
            std::thread::spawn(move || {
                let message = match task {
                    IoTask::Load { owner, path } => {
                        let result = Project::load(&path).map(|project| (project, path));
                        IoMsg::Loaded { project: owner, result }
                    }
                    IoTask::Save { version, project, path, autosave } => {
                        let result = project.save(&path).map(|_| path);
                        IoMsg::Saved { version, autosave, result }
                    }
                };
                let _ = tx.send(message);
            });
            break;
        }
    }

    pub(crate) fn process_io(&mut self, message: IoMsg) {
        self.io_busy = false;
        match message {
            IoMsg::Loaded { project, result } if project == self.version.project => match result {
                Ok((_, path)) if self.dirty && self.opening.is_some_and(|revision| revision != self.version.revision) => {
                    self.notify(format!("{} not opened: the project was changed while it was read", path.display()), true);
                }
                Ok((project, path)) => match self.recoveries.iter().position(|r| r.file == path) {
                    // recovered work has never been saved: it goes back to the
                    // file it came from, or to a new one, not to the autosave
                    Some(i) => {
                        let recovery = self.recoveries.remove(i);
                        self.replace_project(project, recovery.origin.clone(), true);
                        self.recovered_from = Some(recovery.file);
                        let target = recovery.origin.map_or_else(|| "a file".into(), |p| p.display().to_string());
                        self.notify(format!("recovered the autosaved project; save it to {target} to keep it"), false);
                    }
                    None => {
                        self.replace_project(project, Some(path.clone()), false);
                        self.stamp_file(&path);
                        self.notify(format!("opened {}", path.display()), false);
                    }
                },
                Err(e) => self.notify(e, true),
            },
            IoMsg::Saved { version, autosave, result } => match result {
                Ok(path) if !autosave && version.project == self.version.project => {
                    self.path = Some(path.clone());
                    self.stamp_file(&path);
                    if version == self.version {
                        self.dirty = false;
                        // nothing is left that only an autosave holds
                        if let Some(slot) = &self.autosave {
                            slot.clear();
                        }
                    }
                    if let Some(recovered) = self.recovered_from.take() {
                        autosave::remove(&recovered);
                    }
                    self.notify(format!("saved {}", path.display()), false);
                }
                // also when another project has been opened since: that work is not on disk
                Err(e) => self.notify(format!("{} failed: {e}", if autosave { "autosave" } else { "save" }), true),
                _ => {}
            },
            _ => {}
        }
        self.start_next_io();
    }

    pub(crate) fn import_dialog(&mut self) {
        if self.headless { return; }
        if let Some(files) = rfd::FileDialog::new()
            .add_filter("All supported", &["dat", "txt", "xml", "pol", "foiley", "json", "xfl", "fl5", "plr", "avl"])
            .add_filter("xflr5 / flow5 projects and polars", &["xfl", "fl5", "plr"])
            .add_filter("AVL geometry", &["avl"])
            .add_filter("Airfoil coordinates", &["dat", "txt"])
            .add_filter("xflr5 / flow5 plane", &["xml"])
            .add_filter("XFoil polar", &["txt", "pol"])
            .pick_files()
        {
            self.snapshot_foil_geometry();
            for f in files {
                match import_file(&mut self.project, &f) {
                    Ok(m) => {
                        self.notify(format!("imported {m}"), false);
                        if f.extension().map(|e| e == "xml").unwrap_or(false) {
                            self.sel_plane = self.project.planes.len() - 1;
                            self.module = Module::PlaneDesign;
                        } else if let Some(last) = self.project.foils.last() {
                            self.sel_foil = Some(last.name.clone());
                        }
                    }
                    Err(e) => self.notify(format!("{}: {e}", f.display()), true),
                }
            }
        }
    }

    pub(crate) fn explorer(&mut self, ui: &mut egui::Ui) {
        ui.horizontal(|ui| {
            ui.heading("Project");
            if self.dirty {
                ui.label(RichText::new("modified").small().italics());
            }
        });
        let mut name = self.project.name.clone();
        if ui.add(egui::TextEdit::singleline(&mut name).hint_text("project name")).changed() {
            // A rename is not worth an undo snapshot per keystroke.
            self.version.revision += 1;
            self.dirty = true;
            self.project.name = name;
        }
        ui.separator();
        egui::ScrollArea::vertical().id_salt("explorer").show(ui, |ui| {
            egui::CollapsingHeader::new(RichText::new(format!("Foils ({})", self.project.foils.len())).strong()).default_open(true).show(ui, |ui| {
                let names: Vec<String> = self.project.foils.iter().map(|f| f.name.clone()).collect();
                for n in names {
                    let np = self.project.foil_polars.iter().filter(|p| p.foil == n).count();
                    let sel = self.sel_foil.as_deref() == Some(n.as_str());
                    let label = if np > 0 { format!("{n}  [{np}]") } else { n.clone() };
                    let r = ui.selectable_label(sel, label).on_hover_text(format!("{np} polar(s)"));
                    if r.clicked() {
                        self.sel_foil = Some(n.clone());
                        if !matches!(self.module, Module::FoilDesign | Module::FoilAnalysis) {
                            self.module = Module::FoilDesign;
                        }
                    }
                    r.context_menu(|ui| {
                        if ui.button("Duplicate").clicked() {
                            if let Some(f) = self.project.foil(&n).cloned() {
                                self.snapshot_foil_geometry();
                                let mut g = f;
                                g.name = self.project.unique_foil_name(&g.name);
                                self.sel_foil = Some(g.name.clone());
                                self.project.foils.push(g);
                            }
                            ui.close();
                        }
                        if ui.button("Delete (with its polars)").clicked() {
                            self.snapshot_foil_geometry();
                            self.project.remove_foil(&n);
                            ui.close();
                        }
                    });
                }
            });
            egui::CollapsingHeader::new(RichText::new(format!("Planes ({})", self.project.planes.len())).strong()).default_open(true).show(ui, |ui| {
                let mut del = None;
                for i in 0..self.project.planes.len() {
                    let name = self.project.planes[i].name.clone();
                    let np = self.project.plane_polars.iter().filter(|p| p.plane == name).count();
                    let r = ui.selectable_label(self.sel_plane == i && matches!(self.module, Module::PlaneDesign | Module::PlaneAnalysis | Module::Stability), if np > 0 { format!("{name}  [{np}]") } else { name.clone() });
                    if r.clicked() {
                        self.sel_plane = i;
                        if !matches!(self.module, Module::PlaneDesign | Module::PlaneAnalysis | Module::Stability) {
                            self.module = Module::PlaneDesign;
                        }
                    }
                    r.context_menu(|ui| {
                        if ui.button("Duplicate").clicked() {
                            let mut p = self.project.planes[i].clone();
                            p.name = self.project.unique_plane_name(&format!("{} copy", p.name));
                            self.snapshot();
                            self.project.planes.push(p);
                            ui.close();
                        }
                        if ui.button("Delete (with its polars)").clicked() {
                            del = Some(i);
                            ui.close();
                        }
                    });
                }
                if let Some(i) = del {
                    self.snapshot_plane_geometry();
                    let name = self.project.planes[i].name.clone();
                    self.project.planes.remove(i);
                    self.project.plane_polars.retain(|p| p.plane != name);
                    if i < self.sel_plane {
                        self.sel_plane -= 1;
                    }
                    self.pui.cam.fitted_plane = self.pui.cam.fitted_plane.and_then(|fitted| match fitted.cmp(&i) {
                        std::cmp::Ordering::Less => Some(fitted),
                        std::cmp::Ordering::Equal => None,
                        std::cmp::Ordering::Greater => Some(fitted - 1),
                    });
                    self.sel_plane = self.sel_plane.min(self.project.planes.len().saturating_sub(1));
                }
                if ui.button("+ New plane").on_hover_text("Default glider: wing, elevator, fin").clicked() {
                    self.snapshot();
                    let wf = self.project.foils.first().map(|f| f.name.clone()).unwrap_or_else(|| "NACA 2412".into());
                    let tf = self.project.foils.get(1).map(|f| f.name.clone()).unwrap_or_else(|| wf.clone());
                    let mut p = Plane::default_plane(&wf, &tf);
                    p.name = (self.project.planes.len() + 1..).map(|n| format!("Plane {n}")).find(|n| self.project.planes.iter().all(|q| &q.name != n)).unwrap();
                    self.project.planes.push(p);
                    self.sel_plane = self.project.planes.len() - 1;
                    self.module = Module::PlaneDesign;
                }
            });
            ui.separator();
            ui.label(RichText::new(format!("{} 2D polars, {} 3D polars", self.project.foil_polars.len(), self.project.plane_polars.len())).small());
        });
    }
}

impl eframe::App for App {
    fn update(&mut self, ctx: &egui::Context, _frame: &mut eframe::Frame) {
        // Background completions carry the exact project/revision captured
        // when the operation started.
        while let Ok(message) = self.io_rx.try_recv() {
            self.process_io(message);
        }
        self.process_jobs();
        // crash safety: autosave every 3 minutes when modified
        if !self.headless && self.dirty && self.autosave_at.elapsed() > Duration::from_secs(180) && !self.io_busy {
            self.autosave_now();
        }
        self.track_gesture(ctx);
        if ctx.input(|i| i.viewport().close_requested()) && !self.closing && self.dirty {
            ctx.send_viewport_cmd(egui::ViewportCommand::CancelClose);
            self.leave(Leave::Close);
        }
        // keyboard shortcuts
        let (s, o, z, y) = ctx.input(|i| (i.modifiers.command && i.key_pressed(egui::Key::S), i.modifiers.command && i.key_pressed(egui::Key::O), i.modifiers.command && i.key_pressed(egui::Key::Z), i.modifiers.command && i.key_pressed(egui::Key::Y)));
        if s {
            self.save(false);
        }
        if o {
            self.open_dialog();
        }
        if z && !ctx.wants_keyboard_input() {
            self.undo();
        }
        if y && !ctx.wants_keyboard_input() {
            self.redo();
        }
        if !self.headless {
            let title = format!("Foiley Studio - {}{}", self.path.as_ref().map(|p| p.file_name().unwrap_or_default().to_string_lossy().to_string()).unwrap_or_else(|| self.project.name.clone()), if self.dirty { " *" } else { "" });
            if title != self.last_title {
                self.last_title = title.clone();
                ctx.send_viewport_cmd(egui::ViewportCommand::Title(title));
            }
        }

        egui::TopBottomPanel::top("menu").show(ctx, |ui| {
            egui::MenuBar::new().ui(ui, |ui| {
                ui.menu_button("File", |ui| {
                    if ui.button("New project").clicked() {
                        self.leave(Leave::New);
                        ui.close();
                    }
                    if ui.button("Open...        Ctrl+O").clicked() {
                        ui.close();
                        self.open_dialog();
                    }
                    if ui.button("Save           Ctrl+S").clicked() {
                        ui.close();
                        self.save(false);
                    }
                    if ui.button("Save as...").clicked() {
                        ui.close();
                        self.save(true);
                    }
                    ui.separator();
                    if ui.button("Import foils / planes / polars...").on_hover_text(".dat foils (Selig or Lednicer), xflr5/flow5 plane .xml, XFoil polar .txt, other projects").clicked() {
                        ui.close();
                        self.import_dialog();
                    }
                    if !self.recoveries.is_empty() {
                        ui.menu_button("Recover autosave", |ui| {
                            for recovery in self.recoveries.clone() {
                                if ui.button(recovery.label()).clicked() {
                                    ui.close();
                                    self.leave(Leave::Recover(recovery));
                                }
                            }
                            ui.separator();
                            if ui.button("Delete these autosaves").clicked() {
                                ui.close();
                                for recovery in self.recoveries.drain(..) {
                                    autosave::remove(&recovery.file);
                                }
                            }
                        });
                    }
                });
                ui.menu_button("Edit", |ui| {
                    if ui.add_enabled(!self.undo.is_empty(), egui::Button::new("Undo   Ctrl+Z")).clicked() {
                        self.undo();
                        ui.close();
                    }
                    if ui.add_enabled(!self.redo.is_empty(), egui::Button::new("Redo   Ctrl+Y")).clicked() {
                        self.redo();
                        ui.close();
                    }
                });
                ui.menu_button("View", |ui| {
                    if ui.checkbox(&mut self.dark, "Dark theme").changed() {
                        ctx.set_visuals(if self.dark { egui::Visuals::dark() } else { egui::Visuals::light() });
                    }
                    ui.label("Zoom: Ctrl +/- ");
                });
                ui.menu_button("Help", |ui| {
                    ui.label("Foiley Studio");
                    widgets::hint(ui, "2D: XFoil 6.99 engine (Rust port).\n3D: VLM1, VLM2 and linear-doublet panels (PanelP1).\nAll analyses run in the background: watch the Jobs panel.\nHover any field for an explanation.");
                });
                ui.separator();
                for (m, name, help) in Module::ALL {
                    if ui.selectable_label(self.module == m, RichText::new(name).strong()).on_hover_text(help).clicked() {
                        self.module = m;
                    }
                }
            });
        });
        egui::TopBottomPanel::bottom("status").show(ctx, |ui| {
            ui.horizontal(|ui| {
                let r = self.jobs.running();
                if r > 0 {
                    ui.spinner();
                    ui.label(format!("{r} job(s) running"));
                } else {
                    ui.label("ready");
                }
                if self.io_busy {
                    ui.spinner();
                    ui.label("reading / writing file...");
                }
                if let Some((m, t, err)) = &self.toast {
                    if t.elapsed() < Duration::from_secs(8) {
                        ui.separator();
                        ui.label(RichText::new(m).color(if *err { Color32::from_rgb(230, 80, 70) } else { ui.visuals().text_color() }));
                    }
                }
            });
        });
        egui::TopBottomPanel::bottom("jobs").resizable(true).default_height(150.0).min_height(60.0).show(ctx, |ui| self.jobs_panel(ui));
        egui::SidePanel::left("explorer").resizable(true).default_width(200.0).show(ctx, |ui| self.explorer(ui));
        egui::CentralPanel::default().show(ctx, |ui| match self.module {
            Module::FoilDesign => self.foil_design(ui),
            Module::FoilAnalysis => self.foil_analysis(ui),
            Module::PlaneDesign => self.plane_design(ui),
            Module::PlaneAnalysis => self.plane_analysis(ui),
            Module::Stability => self.stability(ui),
        });
        self.leave_dialog(ctx);
        if self.closing {
            ctx.send_viewport_cmd(egui::ViewportCommand::Close);
        }
        if self.jobs.running() > 0 || self.io_busy {
            ctx.request_repaint_after(Duration::from_millis(100));
        }
    }

    fn save(&mut self, storage: &mut dyn eframe::Storage) {
        storage.set_string("dark", if self.dark { "1".into() } else { "0".into() });
        storage.set_string("view3d_nav_preset", self.view3d_prefs.nav_preset.as_str().into());
        storage.set_string("view3d_orbit_mode", self.view3d_prefs.orbit_mode.as_str().into());
        storage.set_string("view3d_perspective", if self.view3d_prefs.perspective { "1".into() } else { "0".into() });
        storage.set_string("view3d_show_grid", if self.view3d_prefs.show_grid { "1".into() } else { "0".into() });
    }

    fn on_exit(&mut self, gl: Option<&eframe::glow::Context>) {
        self.jobs.cancel_all();
        // Files being written, or waiting to be, are finished first.
        self.queued_io.retain(|task| matches!(task, IoTask::Save { .. }));
        if self.dirty && !self.headless {
            // closed without the question (a log-off, say): keep the work
            self.autosave_now();
        }
        while self.io_busy {
            let Ok(message) = self.io_rx.recv_timeout(Duration::from_secs(60)) else { break };
            if matches!(message, IoMsg::Loaded { .. }) {
                self.io_busy = false;
                self.start_next_io();
            } else {
                self.process_io(message);
            }
        }
        if let Some(slot) = self.autosave.take() {
            slot.close(self.dirty);
        }
        if let Some(gl) = gl {
            if let Ok(mut renderer) = self.view3d_gl.lock() {
                renderer.destroy(gl);
            }
        }
    }
}
