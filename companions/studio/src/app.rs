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
            self.load_async(p);
        }
    }

    pub(crate) fn load_async(&mut self, p: PathBuf) {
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
        self.save_to(path, false);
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
                Ok((project, path)) => {
                    self.replace_project(project, Some(path.clone()), false);
                    self.notify(format!("opened {}", path.display()), false);
                }
                Err(e) => self.notify(e, true),
            },
            IoMsg::Saved { version, autosave, result } if version.project == self.version.project => match result {
                Ok(path) if !autosave => {
                    self.path = Some(path.clone());
                    if version == self.version { self.dirty = false; }
                    self.notify(format!("saved {}", path.display()), false);
                }
                Err(e) => self.notify(format!("save failed: {e}"), true),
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
                            p.name = format!("{} copy", p.name);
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
                    p.name = format!("Plane {}", self.project.planes.len() + 1);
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
            self.autosave_at = Instant::now();
            self.save_to(std::env::temp_dir().join("foiley_autosave.foiley"), true);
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
                        self.replace_project(Project::starter(), None, false);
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
                    let recovery = std::env::temp_dir().join("foiley_autosave.foiley");
                    if !self.headless && recovery.exists() && ui.button("Recover autosave").clicked() {
                        ui.close();
                        self.load_async(recovery);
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
                    widgets::hint(ui, "2D: XFoil 6.97 engine (Rust port).\n3D: LLT, VLM1/VLM2, constant source/doublet panels.\nAll analyses run in the background: watch the Jobs panel.\nHover any field for an explanation.");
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
        if let Some(gl) = gl {
            if let Ok(mut renderer) = self.view3d_gl.lock() {
                renderer.destroy(gl);
            }
        }
    }
}
