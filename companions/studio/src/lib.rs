//! Foiley Studio - graphical interface, the `foiley-studio` binary (started by `foiley studio` or
//! by launching `foiley` from the desktop; see the CLI crate's `launch.rs`).
//!
//! The user interface thread never runs a solver: every analysis (and
//! meshing, saving, loading) is a background job.  The bottom panel shows
//! every job with a live progress bar, stage, point counts, elapsed time,
//! ETA and a Cancel button, so the window stays responsive at all times.

mod app;
mod autosave;
mod body_list;
mod foil;
mod jobs_ui;
mod plane;
#[cfg(feature = "snap")]
pub mod snap;
mod view3d;
mod widgets;

use eframe::egui::{self, Color32, RichText};
use foiley_app::{JobId, JobKind, JobManager, JobOutput, JobStatus, Project};
use foiley_core::progress::LogLevel;
use foiley_foil2d::analysis::PointDetail;
use foiley_foil2d::FoilPolar;
use foiley_aero3d::provenance::RenamedLabels;
use foiley_aero3d::{FoilDb, Plane, PlanePolar, PlanePolarDef};
use std::collections::{HashMap, VecDeque};
use std::path::{Path, PathBuf};
use std::sync::{mpsc, Arc, Mutex};
use std::time::{Duration, Instant};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Module {
    FoilDesign,
    FoilAnalysis,
    PlaneDesign,
    PlaneAnalysis,
    Stability,
}

impl Module {
    const ALL: [(Module, &'static str, &'static str); 5] = [
        (Module::FoilDesign, "Foil design", "Create and modify airfoils: NACA, flaps, thickness, camber, LE radius, TE gap, paneling, interpolation"),
        (Module::FoilAnalysis, "2D analysis", "XFoil viscous/inviscid analysis: polars (types 1-4, 6), single points with Cp and boundary layer, batch polar meshes"),
        (Module::PlaneDesign, "Plane design", "Wings, sections, fuselage, masses; geometry, reference dimensions and inertia"),
        (Module::PlaneAnalysis, "3D analysis", "VLM and 3D panel analyses (polar types 1-9), span distributions, Cp"),
        (Module::Stability, "Stability", "Trimmed stability: derivatives, modes, root locus, time responses"),
    ];
}

pub enum Pending {
    FoilPolar,
    FoilPoint,
    Batch,
    PlanePolar(PolarTarget),
    /// compute the missing 2D polars, then run this 3D analysis
    AutoPolarsThen(Box<(Plane, PlanePolarDef, PolarTarget)>),
    Mesh(u64),
    BaseMeshHash,
    /// an inverse-design job, with what it was computed from
    Inverse(crate::foil::InvKey),
    Optimise { id: JobId, meta: Box<crate::foil::OptimRunMeta> },
    /// apply an imported CAD body to the plane of this name
    CadImport { plane: String },
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
struct ProjectRevision {
    project: u64,
    revision: u64,
}

/// The plane a running 3D analysis belongs to.  Renames made while it runs
/// (of the plane, its wings, bodies or foils) are recorded here and given to
/// the polar when it arrives, so it lands on the renamed plane and its
/// results still match the geometry.
#[derive(Clone, Debug)]
pub struct PolarTarget {
    plane: String,
    renamed: RenamedLabels,
    /// the foils and 2D polars the run started from (names of that moment):
    /// a run that first computes 2D polars uses them for its 3D step too
    inputs: Option<Arc<FoilDb>>,
    /// cancelled once its 2D polars were done: the 3D step must not start
    cancelled: bool,
}

impl PolarTarget {
    pub fn new(plane: &Plane) -> Self {
        PolarTarget { plane: plane.name.clone(), renamed: RenamedLabels::default(), inputs: None, cancelled: false }
    }

    fn with_inputs(plane: &Plane, db: Arc<FoilDb>) -> Self {
        PolarTarget { inputs: Some(db), ..Self::new(plane) }
    }

    fn follow_plane_edit(&mut self, before: &Plane, after: &Plane) {
        self.plane.clone_from(&after.name);
        self.renamed.follow_plane_edit(before, after);
    }

    /// Put the finished polar `pol` (named after the plane it was submitted
    /// for) on its plane in `project`.
    fn apply(self, pol: &mut PlanePolar, project: &Project) {
        let exists = |name: &str| project.planes.iter().any(|p| p.name == name);
        // An undone rename leaves the plane under its submitted name.
        if exists(&self.plane) || !exists(&pol.plane) {
            pol.plane = self.plane;
        }
        if pol.manifest.is_some() {
            // Labels renamed back by an undo restore to what they already are.
            pol.renamed = self.renamed;
        }
    }
}

/// Finished or superseded background meshing is not interesting: the Jobs
/// list hides it, unless it failed.
fn shown_in_jobs_panel(job: &foiley_app::Job) -> bool {
    !(job.background && matches!(job.status(), JobStatus::Done | JobStatus::Cancelled))
}

/// The plane targets of running 3D analyses.
fn polar_targets(pending: &mut [PendingJob]) -> impl Iterator<Item = &mut PolarTarget> {
    pending.iter_mut().filter_map(|p| match &mut p.action {
        Pending::PlanePolar(target) => Some(target),
        Pending::AutoPolarsThen(chain) => Some(&mut chain.2),
        _ => None,
    })
}

pub struct PendingJob {
    id: JobId,
    generation: u64,
    action: Pending,
    /// foils renamed since the job started: name at the start -> name now
    foil_names: HashMap<String, String>,
}

/// Something the user asked for that ends the open project.  When it has
/// unsaved changes, Studio asks first.
#[derive(Clone, Debug, PartialEq)]
enum Leave {
    New,
    Open(PathBuf),
    Recover(autosave::Recovery),
    Close,
}

enum IoMsg {
    Loaded { project: u64, result: Result<(Project, PathBuf), String> },
    Saved { version: ProjectRevision, autosave: bool, result: Result<PathBuf, String> },
}

enum IoTask {
    Load { owner: u64, path: PathBuf },
    Save { version: ProjectRevision, project: Project, path: PathBuf, autosave: bool },
}

pub struct LogLine {
    pub level: LogLevel,
    pub text: String,
    pub job: String,
}

pub struct App {
    pub project: Project,
    foil_db: Option<Arc<FoilDb>>,
    pub path: Option<PathBuf>,
    pub dirty: bool,
    pub jobs: JobManager,
    pub pending: Vec<PendingJob>,
    pub module: Module,
    pub sel_foil: Option<String>,
    pub sel_plane: usize,
    pub log: Vec<LogLine>,
    pub log_min: LogLevel,
    undo: Vec<Project>,
    redo: Vec<Project>,
    pub toast: Option<(String, Instant, bool)>,
    pub fui: foil::FoilUi,
    pub pui: plane::PlaneUi,
    pub dark: bool,
    io_tx: mpsc::Sender<IoMsg>,
    io_rx: mpsc::Receiver<IoMsg>,
    io_busy: bool,
    version: ProjectRevision,
    job_generation: u64,
    queued_io: VecDeque<IoTask>,
    autosave_at: Instant,
    /// this session's autosave (none in headless runs and tests)
    autosave: Option<autosave::Slot>,
    /// autosaves of sessions that ended without saving
    recoveries: Vec<autosave::Recovery>,
    /// the autosave the open project was recovered from, until it is saved
    recovered_from: Option<PathBuf>,
    /// waits for the answer to "save the changes?"
    leaving: Option<Leave>,
    /// the user has agreed to close the window
    closing: bool,
    /// revision at which a project was asked to be opened
    opening: Option<u64>,
    /// the project file and its modification time when last read or written
    file_stamp: Option<(PathBuf, std::time::SystemTime)>,
    /// the drag or typing in progress, and the one the last undo step belongs to
    gesture: Option<u64>,
    undo_gesture: Option<u64>,
    gesture_count: u64,
    gesture_key: (bool, Option<egui::Id>),
    pub details: HashMap<(String, String), Vec<PointDetail>>,
    pub point_detail: Option<PointDetail>,
    bottom_tab: usize,
    headless: bool,
    /// Persisted 3D viewport preferences (preserved across project replacements).
    pub view3d_prefs: view3d::ViewPrefs,
    /// App-owned OpenGL 3D renderer (explicitly destroyed in `on_exit`).
    pub view3d_gl: Arc<Mutex<view3d::GlRenderer>>,
    /// Cached window title so `ViewportCommand::Title` is only sent on change.
    last_title: String,
}

impl App {
    fn new(cc: &eframe::CreationContext, launch: Launch) -> Self {
        let Launch { files, module, run: run_now, threads } = launch;
        let mut jobs = JobManager::new(threads);
        let ctx = cc.egui_ctx.clone();
        jobs.set_notify(move || ctx.request_repaint());
        let dark = cc.storage.and_then(|s| s.get_string("dark")).map(|v| v == "1").unwrap_or(true);
        cc.egui_ctx.set_visuals(if dark { egui::Visuals::dark() } else { egui::Visuals::light() });
        cc.egui_ctx.style_mut(|s| {
            s.spacing.item_spacing = egui::vec2(8.0, 5.0);
            s.spacing.interact_size.y = 22.0;
        });
        let project = Project::starter();
        let mut app = Self::from_project(project, jobs, dark);
        if let Some(s) = cc.storage {
            if let Some(v) = s.get_string("view3d_nav_preset") {
                app.view3d_prefs.nav_preset = view3d::NavPreset::from_str(&v);
            }
            if let Some(v) = s.get_string("view3d_orbit_mode") {
                app.view3d_prefs.orbit_mode = view3d::OrbitMode::from_str(&v);
            }
            if let Some(v) = s.get_string("view3d_perspective") {
                app.view3d_prefs.perspective = v == "1";
            }
            if let Some(v) = s.get_string("view3d_show_grid") {
                app.view3d_prefs.show_grid = v == "1";
            }
        }
        if let Some(gl) = cc.gl.as_ref() {
            app.view3d_gl.lock().unwrap().init(gl);
        }
        app.module = module.unwrap_or(Module::FoilDesign);
        let temp = std::env::temp_dir();
        app.recoveries = autosave::leftovers(&temp);
        app.autosave = autosave::Slot::claim(&temp);
        if let Some(newest) = app.recoveries.first() {
            let text = format!("an earlier session ended without saving {}: File > Recover autosave opens it", newest.label());
            app.notify(text, false);
        }
        for f in files {
            let ext = f.extension().map(|e| e.to_string_lossy().to_lowercase()).unwrap_or_default();
            if ext == "foiley" || ext == "json" {
                // load synchronously at start-up so the requested module shows the data
                match Project::load(&f) {
                    Ok(p) => {
                        app.project = p;
                        app.path = Some(f.clone());
                        app.stamp_file(&f);
                        app.sel_foil = app.project.foils.first().map(|f| f.name.clone());
                        for q in &app.project.foil_polars {
                            app.fui.visible.insert(q.key());
                        }
                        for q in &app.project.plane_polars {
                            app.pui.visible.insert((q.plane.clone(), q.name.clone()));
                            app.pui.sel_polar = Some((q.plane.clone(), q.name.clone()));
                        }
                    }
                    Err(e) => app.notify(e, true),
                }
            } else {
                match import_file(&mut app.project, &f) {
                    Ok(m) => {
                        app.dirty = true;
                        app.notify(format!("imported {m}"), false);
                    }
                    Err(e) => app.notify(e, true),
                }
            }
        }
        if run_now && !app.project.planes.is_empty() {
            let plane = app.project.planes[0].clone();
            app.pui.def.method = foiley_aero3d::analysis::Method::PanelP1;
            app.pui.def.viscous = false;
            app.module = Module::PlaneAnalysis;
            app.run_3d_public(&plane);
        }
        app
    }

    fn from_project(project: Project, jobs: JobManager, dark: bool) -> Self {
        let (io_tx, io_rx) = mpsc::channel();
        let sel_foil = project.foils.first().map(|f| f.name.clone());
        App {
            project,
            foil_db: None,
            path: None,
            dirty: false,
            jobs,
            pending: vec![],
            module: Module::FoilDesign,
            sel_foil,
            sel_plane: 0,
            log: vec![],
            log_min: LogLevel::Info,
            undo: vec![],
            redo: vec![],
            toast: None,
            fui: Default::default(),
            pui: Default::default(),
            dark,
            io_tx,
            io_rx,
            io_busy: false,
            version: ProjectRevision::default(),
            job_generation: 0,
            queued_io: VecDeque::new(),
            autosave_at: Instant::now(),
            autosave: None,
            recoveries: vec![],
            recovered_from: None,
            leaving: None,
            closing: false,
            opening: None,
            file_stamp: None,
            gesture: None,
            undo_gesture: None,
            gesture_count: 0,
            gesture_key: (false, None),
            details: HashMap::new(),
            point_detail: None,
            bottom_tab: 0,
            headless: false,
            view3d_prefs: view3d::ViewPrefs::default(),
            view3d_gl: Arc::new(Mutex::new(view3d::GlRenderer::default())),
            last_title: String::new(),
        }
    }

    /// Record the project state before a modification (undo).
    /// Use the input-specific helpers for edits affecting the preview caches.
    pub fn snapshot(&mut self) {
        self.undo.push(self.project.clone());
        if self.undo.len() > 40 {
            self.undo.remove(0);
        }
        self.redo.clear();
        self.version.revision += 1;
        self.dirty = true;
        self.undo_gesture = None;
    }

    /// `snapshot` for a value changed by a drag or by typing: one undo step
    /// covers the whole gesture, not each frame of it.
    fn snapshot_gesture(&mut self) {
        if self.gesture.is_some() && self.undo_gesture == self.gesture {
            self.redo.clear();
            self.version.revision += 1;
            self.dirty = true;
        } else {
            self.snapshot();
            self.undo_gesture = self.gesture;
        }
    }

    /// Number the current drag (button held) or edit (field with the focus).
    fn track_gesture(&mut self, ctx: &egui::Context) {
        // the frame of the release still belongs to the drag
        let held = ctx.input(|i| i.pointer.any_down() || i.pointer.any_released());
        let key = (held, if held { None } else { ctx.memory(|m| m.focused()) });
        if key != self.gesture_key || ctx.input(|i| i.pointer.any_pressed()) {
            self.gesture_count += 1;
            self.gesture_key = key;
        }
        self.gesture = (key != (false, None)).then_some(self.gesture_count);
    }

    /// Remember the state of the project file on disk.
    fn stamp_file(&mut self, path: &Path) {
        self.file_stamp = std::fs::metadata(path).and_then(|m| m.modified()).ok().map(|t| (path.to_path_buf(), t));
    }

    fn foil_db(&mut self) -> Arc<FoilDb> {
        Arc::clone(self.foil_db.get_or_insert_with(|| Arc::new(self.project.foil_db())))
    }

    fn snapshot_foil_polars(&mut self) {
        self.snapshot();
        self.foil_db = None;
    }

    fn snapshot_foil_geometry(&mut self) {
        self.snapshot();
        self.invalidate_preview_inputs();
    }

    fn snapshot_plane_geometry(&mut self) {
        self.snapshot();
        self.pui.invalidate_mesh_key(&self.jobs);
    }

    /// Rename foil `old` to `new` everywhere, including in running 3D analyses
    /// and optimiser origins/results.
    fn rename_foil(&mut self, old: &str, new: &str) {
        self.project.rename_foil(old, new);
        let renames = HashMap::from([(old.to_owned(), new.to_owned())]);
        for target in polar_targets(&mut self.pending) {
            target.renamed.follow_foil_renames(&renames);
        }
        for pending in &mut self.pending {
            if let Pending::Optimise { meta, .. } = &mut pending.action {
                meta.follow_foil_rename(old, new);
            }
            match pending.foil_names.values_mut().find(|name| *name == old) {
                Some(name) => new.clone_into(name),
                None => {
                    pending.foil_names.insert(old.to_owned(), new.to_owned());
                }
            }
        }
        self.fui.follow_foil_rename(old, new);
    }

    fn invalidate_preview_inputs(&mut self) {
        self.foil_db = None;
        self.pui.invalidate_mesh_key(&self.jobs);
    }

    fn undo(&mut self) {
        if let Some(p) = self.undo.pop() {
            let before = std::mem::replace(&mut self.project, p);
            self.follow_plane_selection(&before);
            self.redo.push(before);
            self.invalidate_preview_inputs();
            self.version.revision += 1;
            self.dirty = true;
            self.undo_gesture = None;
            self.notify("undone", false);
        }
    }
    fn redo(&mut self) {
        if let Some(p) = self.redo.pop() {
            let before = std::mem::replace(&mut self.project, p);
            self.follow_plane_selection(&before);
            self.undo.push(before);
            self.invalidate_preview_inputs();
            self.version.revision += 1;
            self.dirty = true;
            self.undo_gesture = None;
        }
    }

    /// After undo or redo replaced `before` with `self.project`: keep the
    /// selected plane selected (an undone deletion moves it) and refit the
    /// 3D view unless it still shows the plane it was fitted to.
    fn follow_plane_selection(&mut self, before: &Project) {
        let planes = &self.project.planes;
        // Where plane `i` of `before` is now.  A step that keeps the number
        // of planes (an edit or a rename) moves none; one that adds or
        // deletes a plane is followed by name.
        let find = |i: usize| {
            let name = &before.planes.get(i)?.name;
            if planes.len() == before.planes.len() || planes.get(i).is_some_and(|p| &p.name == name) {
                planes.get(i).map(|_| i)
            } else {
                planes.iter().position(|p| &p.name == name)
            }
        };
        if let Some(i) = find(self.sel_plane) {
            self.sel_plane = i;
        }
        self.sel_plane = self.sel_plane.min(planes.len().saturating_sub(1));
        self.pui.cam.fitted_plane = self.pui.cam.fitted_plane.and_then(find);
    }

    pub fn notify(&mut self, msg: impl Into<String>, error: bool) {
        let m: String = msg.into();
        self.log.push(LogLine { level: if error { LogLevel::Error } else { LogLevel::Info }, text: m.clone(), job: String::new() });
        self.toast = Some((m, Instant::now(), error));
    }

    /// What a file just written does not hold of the plane.
    fn export_notes(&mut self, notes: &[String]) {
        for n in notes {
            self.notify(format!("export: {n}"), false);
        }
    }

    /// Write an exported file and report the outcome.
    fn export(&mut self, path: &Path, bytes: impl AsRef<[u8]>) {
        match std::fs::write(path, bytes) {
            Ok(()) => self.notify(format!("wrote {}", path.display()), false),
            Err(e) => self.notify(format!("{}: {e}", path.display()), true),
        }
    }
}

/// What Foiley Studio opens at start-up (`foiley studio --help`).
#[derive(Default)]
pub struct Launch {
    /// projects (.foiley), xflr5 / flow5 projects, .plr polars, plane XML,
    /// AVL geometry or foil .dat files, opened in this order
    pub files: Vec<PathBuf>,
    /// module shown first (default: foil design)
    pub module: Option<Module>,
    /// start a 3D panel analysis of the first plane right away
    pub run: bool,
    /// compute threads (0 = all cores but one)
    pub threads: usize,
}

/// Open the Foiley Studio window and block until it is closed.
pub fn run(launch: Launch) -> Result<(), String> {
    let opts = eframe::NativeOptions {
        viewport: egui::ViewportBuilder::default().with_inner_size([1400.0, 900.0]).with_min_inner_size([900.0, 600.0]).with_title("Foiley Studio"),
        ..Default::default()
    };
    // the app id stays "Foiley Studio" so saved window state and settings carry over
    eframe::run_native("Foiley Studio", opts, Box::new(|cc| Ok(Box::new(App::new(cc, launch))))).map_err(|e| format!("cannot open the Foiley Studio window: {e}"))
}

/// Show an error in a message box: for a start from the desktop, where
/// there is no terminal to print it on.
pub fn error_dialog(text: &str) {
    rfd::MessageDialog::new().set_level(rfd::MessageLevel::Error).set_title("Foiley").set_description(text).set_buttons(rfd::MessageButtons::Ok).show();
}

fn file_dialog(ctx: &egui::Context) -> Option<rfd::FileDialog> {
    let headless = ctx.data(|data| data.get_temp::<bool>(egui::Id::new("foiley_snap"))).unwrap_or_default();
    (!headless).then(rfd::FileDialog::new)
}

/// Import a file into the project.  xflr5 / flow5 projects, .plr polars and
/// AVL geometry return their full conversion report as the message.
fn import_file(p: &mut Project, f: &std::path::Path) -> Result<String, String> {
    if foiley_app::interchange::is_interchange(f) {
        foiley_app::interchange::import_into(p, f).map(|r| r.text().trim_end().to_string())
    } else {
        p.import(f)
    }
}

#[cfg(test)]
mod review_regressions {
    use super::*;
    use foiley_foil2d::{AnalysisSettings, FoilPoint, FoilPolar};

    fn app() -> App {
        App::from_project(Project::starter(), JobManager::new(1), true)
    }

    #[test]
    fn undo_and_redo_keep_the_selected_plane_and_its_camera_fit() {
        let mut app = app();
        let mut b = app.project.planes[0].clone();
        b.name = "B".into();
        b.wings[0].sections[1].y *= 2.0;
        app.project.planes.push(b);
        app.sel_plane = 1;
        app.pui.cam.fitted_plane = Some(1);
        // delete plane 0 the way the explorer does
        app.snapshot_plane_geometry();
        app.project.planes.remove(0);
        app.sel_plane = 0;
        app.pui.cam.fitted_plane = Some(0);

        app.undo();
        assert_eq!(app.project.planes.len(), 2);
        assert_eq!(app.project.planes[app.sel_plane].name, "B", "undo moved the view to another plane");
        assert_eq!(app.pui.cam.fitted_plane, Some(app.sel_plane), "the view lost (or kept a wrong) fit");
        app.redo();
        assert_eq!((app.sel_plane, app.pui.cam.fitted_plane), (0, Some(0)));
        assert_eq!(app.project.planes[0].name, "B");

        // undoing a rename keeps the framing
        app.snapshot();
        app.project.planes[0].name = "B renamed".into();
        app.undo();
        assert_eq!((app.sel_plane, app.pui.cam.fitted_plane), (0, Some(0)));

        // undoing the plane on screen: another plane is shown, and fitted again
        app.snapshot();
        let mut c = app.project.planes[0].clone();
        c.name = "C".into();
        app.project.planes.push(c);
        app.sel_plane = 1;
        app.pui.cam.fitted_plane = Some(1);
        app.undo();
        assert_eq!(app.sel_plane, 0);
        assert_eq!(app.pui.cam.fitted_plane, None);
    }

    #[test]
    fn superseded_background_jobs_are_hidden_and_not_logged() {
        let mut app = app();
        // the long polar holds the one compute thread, so both are cancelled before they finish
        let sweep = foiley_foil2d::Sweep::Alpha { from: -10.0, to: 15.0, step: 0.05 };
        let polar = app.jobs.submit("polar", JobKind::FoilPolar { foil: foiley_foil2d::Foil::naca("0012").unwrap(), settings: AnalysisSettings::default(), sweep });
        let plane = app.project.planes[0].clone();
        let db = (*app.foil_db()).clone();
        let options = foiley_aero3d::mesh::MeshOptions::default();
        let mesh = app.jobs.submit("verify mesh", JobKind::MeshHash { plane, db, options, foils: Default::default() });
        app.jobs.cancel_all();
        for job in [&polar, &mesh] {
            assert_eq!(app.jobs.wait(job.id, |_| {}), JobStatus::Cancelled);
        }
        app.process_jobs();
        assert!(shown_in_jobs_panel(&polar));
        assert!(!shown_in_jobs_panel(&mesh), "a superseded mesh check stays in the Jobs list");
        let cancelled: Vec<_> = app.log.iter().filter(|line| line.text == "cancelled").map(|line| line.job.as_str()).collect();
        assert_eq!(cancelled, ["polar"], "only the user's analysis is reported as cancelled");
    }

    #[test]
    fn save_completion_tracks_exact_project_revision_and_autosave_kind() {
        let mut app = app();
        app.snapshot();
        let saved = app.version;
        app.snapshot();
        app.project.name = "edit made during save".into();
        // A legitimate manual filename containing "autosave" still saves.
        let path = PathBuf::from("my_autosave_research.json");
        app.process_io(IoMsg::Saved { version: saved, autosave: false, result: Ok(path.clone()) });
        assert_eq!(app.path, Some(path.clone()));
        assert!(app.dirty, "the saved older revision must not clear new edits");
        app.process_io(IoMsg::Saved { version: app.version, autosave: true, result: Ok(PathBuf::from("recovery.foiley")) });
        assert!(app.dirty, "autosave is recovery, not a user save");
        assert_eq!(app.path, Some(path.clone()));
        app.process_io(IoMsg::Saved { version: app.version, autosave: false, result: Ok(path) });
        assert!(!app.dirty);
        app.snapshot();
        app.process_io(IoMsg::Saved { version: app.version, autosave: false, result: Err("disk full".into()) });
        assert!(app.dirty);
    }

    #[test]
    fn replacement_ignores_old_save_and_old_load_completion() {
        let mut app = app();
        app.snapshot();
        let old = app.version;
        let successor_path = PathBuf::from("successor.foiley");
        app.replace_project(Project::new("successor"), Some(successor_path.clone()), true);
        app.process_io(IoMsg::Saved { version: old, autosave: false, result: Ok(PathBuf::from("old.foiley")) });
        assert!(app.dirty);
        assert_eq!(app.path, Some(successor_path.clone()));
        app.process_io(IoMsg::Loaded { project: old.project, result: Ok((Project::new("old load"), PathBuf::from("old.foiley"))) });
        assert_eq!(app.project.name, "successor");
        assert_eq!(app.path, Some(successor_path));
    }

    #[test]
    fn overlapping_io_is_serialized_and_new_edits_stay_dirty_on_disk() {
        let mut app = app();
        let path = std::env::temp_dir().join(format!("foiley_save_revision_{}.foiley", std::process::id()));
        let second_path = path.with_extension("queued.foiley");
        app.snapshot();
        app.project.name = "written revision".into();
        app.save_to(path.clone(), false);
        app.snapshot();
        app.project.name = "newer revision".into();
        app.save_to(second_path.clone(), false);
        assert!(app.io_busy);
        assert_eq!(app.queued_io.len(), 1);
        let completion = app.io_rx.recv_timeout(Duration::from_secs(10)).unwrap();
        app.process_io(completion);
        assert!(app.dirty);
        assert_eq!(Project::load(&path).unwrap().name, "written revision");
        assert!(app.io_busy, "the queued explicit save must start after the first completion");
        let completion = app.io_rx.recv_timeout(Duration::from_secs(10)).unwrap();
        app.process_io(completion);
        assert!(!app.dirty);
        assert_eq!(Project::load(&second_path).unwrap().name, "newer revision");
        std::fs::remove_file(path).unwrap();
        std::fs::remove_file(second_path).unwrap();
    }

    #[test]
    fn undo_during_save_as_preserves_document_identity_and_destination() {
        let mut app = app();
        app.snapshot();
        app.project.name = "written".into();
        let saved = app.version;
        app.undo();
        assert_eq!(saved.project, app.version.project);
        assert_ne!(saved.revision, app.version.revision);
        let path = PathBuf::from("save_as.foiley");
        app.process_io(IoMsg::Saved { version: saved, autosave: false, result: Ok(path.clone()) });
        assert_eq!(app.path, Some(path));
        assert!(app.dirty);
    }

    #[test]
    fn queued_manual_save_writes_its_snapshot_after_new_project() {
        let mut app = app();
        let dir = std::env::temp_dir().join(format!("foiley_queued_save_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let autosave = dir.join("recovery.foiley");
        let manual = dir.join("explicit.foiley");
        app.snapshot();
        app.project.name = "original snapshot".into();
        app.save_to(autosave.clone(), true);
        app.save_to(manual.clone(), false);
        app.replace_project(Project::new("new document"), None, true);
        for _ in 0..2 {
            let completion = app.io_rx.recv_timeout(Duration::from_secs(10)).unwrap();
            app.process_io(completion);
        }
        assert_eq!(Project::load(&manual).unwrap().name, "original snapshot");
        assert_eq!(app.project.name, "new document");
        assert!(app.path.is_none());
        assert!(app.dirty);
        assert!(!app.io_busy);
        std::fs::remove_dir_all(dir).unwrap();
    }

    #[test]
    fn open_requested_during_autosave_runs_after_the_write() {
        let mut app = app();
        let dir = std::env::temp_dir().join(format!("foiley_queued_open_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let incoming = dir.join("incoming.foiley");
        Project::new("opened after autosave").save(&incoming).unwrap();
        app.snapshot();
        app.save_to(dir.join("recovery.foiley"), true);
        app.load_async(incoming.clone());
        assert_eq!(app.queued_io.len(), 1);
        for _ in 0..2 {
            let completion = app.io_rx.recv_timeout(Duration::from_secs(10)).unwrap();
            app.process_io(completion);
        }
        assert_eq!(app.project.name, "opened after autosave");
        assert_eq!(app.path, Some(incoming));
        assert!(!app.dirty);
        assert!(!app.io_busy);
        std::fs::remove_dir_all(dir).unwrap();
    }

    #[test]
    fn replaced_project_rejects_old_results_and_chained_jobs() {
        let mut app = app();
        let old = app.job_generation;
        let plane = app.project.planes[0].clone();
        app.track_job(123, Pending::AutoPolarsThen(Box::new((plane.clone(), PlanePolarDef::default(), PolarTarget::new(&plane)))));
        assert_eq!(app.pending[0].generation, old);
        assert!(app.current_job(123));
        app.replace_project(Project::new("successor"), None, false);
        assert!(!app.current_job(123), "partial previews must belong to the current project too");
        let polar = FoilPolar { foil: "old foil".into(), ..Default::default() };
        app.apply_output(old, "old 2D", Pending::FoilPolar, JobOutput::FoilPolar { polar: polar.clone(), details: vec![PointDetail::default()] });
        app.apply_output(old, "old batch", Pending::Batch, JobOutput::Batch(vec![polar.clone()]));
        let target = PolarTarget::new(&plane);
        app.apply_output(old, "old chain", Pending::AutoPolarsThen(Box::new((plane, PlanePolarDef::default(), target))), JobOutput::Batch(vec![polar]));
        app.apply_output(old, "old point", Pending::FoilPoint, JobOutput::FoilPoint(Some(PointDetail::default())));
        app.apply_output(old, "old CAD", Pending::CadImport { plane: "successor".into() }, JobOutput::CadImport(foiley_app::CadImportResult { body: 0, name: "stale".into(), triangles: vec![], notes: vec![], warnings: vec![] }));
        assert!(app.project.foil_polars.is_empty());
        assert!(app.jobs.jobs().is_empty(), "an old automatic batch must not launch a 3D successor job");
        assert!(app.details.is_empty());
        assert!(app.point_detail.is_none());
        assert!(!app.dirty);
    }

    #[test]
    fn completed_pending_job_is_collected_without_applying_to_loaded_project() {
        let mut app = app();
        let plane = app.project.planes[0].clone();
        let target = PolarTarget::new(&plane);
        app.submit("automatic batch".into(), JobKind::Batch { foils: vec![], cases: vec![], settings: AnalysisSettings::default(), sweep: foiley_foil2d::Sweep::AlphaList(vec![]) }, Pending::AutoPolarsThen(Box::new((plane, PlanePolarDef::default(), target))));
        let id = app.pending[0].id;
        app.jobs.wait(id, |_| {});
        assert!(app.jobs.get(id).unwrap().has_output());
        app.process_io(IoMsg::Loaded { project: app.version.project, result: Ok((Project::new("loaded"), PathBuf::from("loaded.foiley"))) });
        app.process_jobs();
        assert!(app.pending.is_empty());
        assert!(!app.jobs.get(id).unwrap().has_output());
        assert_eq!(app.jobs.jobs().len(), 1, "no chained 3D job may be created");
        assert_eq!(app.project.name, "loaded");
        assert!(app.project.foil_polars.is_empty());
        assert!(!app.dirty);
    }

    #[test]
    fn near_re_details_and_visibility_are_independent() {
        let mut app = app();
        let foil = app.project.foils[0].clone();
        for re in [300_000.0, 300_100.0] {
            let settings = AnalysisSettings { re, ..Default::default() };
            let point = FoilPoint { alpha: 2.0, re, cl: re / 1e6, ..Default::default() };
            let polar = FoilPolar { name: settings.polar_name(), foil: foil.name.clone(), foil_hash: Some(foil.geom_hash()), re,
                settings: Some(settings), points: vec![point], ..Default::default() };
            app.apply_output(app.job_generation, "polar", Pending::FoilPolar, JobOutput::FoilPolar { polar, details: vec![PointDetail { point, ..Default::default() }] });
        }
        assert_eq!(app.project.foil_polars.len(), 2);
        assert_eq!(app.fui.visible.len(), 2);
        assert_eq!(app.details.len(), 2);
        let a = app.project.foil_polars[0].clone();
        let b = app.project.foil_polars[1].clone();
        app.show_point(&foil.name, &a.identity().hex(), a.points[0]);
        assert_eq!(app.point_detail.as_ref().unwrap().point.re, 300_000.0);
        app.show_point(&foil.name, &b.identity().hex(), b.points[0]);
        assert_eq!(app.point_detail.as_ref().unwrap().point.re, 300_100.0);
        app.fui.visible.remove(&a.key());
        assert!(app.fui.visible.contains(&b.key()));
    }

    #[test]
    fn a_plane_rename_cannot_take_another_planes_polars() {
        let mut app = app();
        let mut second = app.project.planes[0].clone();
        let first = second.name.clone();
        second.name = format!("{first} 2");
        app.project.planes.push(second.clone());
        app.project.plane_polars.push(PlanePolar { plane: first.clone(), name: "T1".into(), ..Default::default() });
        app.sel_plane = 1;
        // the name of the first plane is refused, a new one is taken
        app.edit_active_plane(Plane { name: first.clone(), ..second.clone() });
        assert_eq!(app.project.planes[1].name, second.name);
        app.edit_active_plane(Plane { name: "X".into(), ..second });
        assert_eq!(app.project.planes[1].name, "X");
        assert_eq!(app.project.plane_polars[0].plane, first, "the rename moved another plane's polar");
    }

    #[test]
    fn one_drag_is_one_undo_step() {
        let mut app = app();
        let chord = app.project.planes[0].wings[0].sections[0].chord;
        let set = |app: &mut App, c: f64| {
            let mut plane = app.project.planes[0].clone();
            plane.wings[0].sections[0].chord = c;
            app.edit_active_plane(plane);
        };
        app.gesture = Some(1);
        for k in 1..=60 {
            set(&mut app, chord + 0.001 * k as f64);
        }
        app.gesture = Some(2);
        set(&mut app, 2.0 * chord);
        assert_eq!(app.undo.len(), 2);
        app.undo();
        app.undo();
        assert_eq!(app.project.planes[0].wings[0].sections[0].chord, chord);
        // an added section inside one gesture is a step of its own
        app.gesture = Some(3);
        set(&mut app, 1.5 * chord);
        let mut plane = app.project.planes[0].clone();
        let copy = plane.wings[0].sections.last().unwrap().clone();
        plane.wings[0].sections.push(copy);
        app.edit_active_plane(plane);
        assert_eq!(app.undo.len(), 2);
    }

    #[test]
    fn unsaved_work_is_asked_about_before_it_goes() {
        let mut app = app();
        app.leave(Leave::New);
        assert!(app.leaving.is_none(), "nothing to save, nothing to ask");
        app.snapshot();
        app.project.name = "work".into();
        app.leave(Leave::New);
        assert_eq!(app.leaving, Some(Leave::New));
        assert_eq!(app.project.name, "work");
        app.leave(Leave::Close);
        assert!(!app.closing);
    }

    #[test]
    fn recovered_work_is_unsaved_and_goes_back_to_its_own_file() {
        let mut app = app();
        let file = PathBuf::from("foiley_autosave_1.foiley");
        let origin = PathBuf::from("mine.foiley");
        app.recoveries = vec![autosave::Recovery { file: file.clone(), origin: Some(origin.clone()), written: std::time::SystemTime::now() }];
        app.process_io(IoMsg::Loaded { project: app.version.project, result: Ok((Project::new("recovered"), file.clone())) });
        assert_eq!((app.project.name.as_str(), &app.path, app.dirty), ("recovered", &Some(origin), true));
        assert_eq!(app.recovered_from, Some(file));
        assert!(app.recoveries.is_empty());
    }

    #[test]
    fn a_failed_save_is_reported_after_the_project_was_replaced() {
        let mut app = app();
        let old = app.version;
        app.replace_project(Project::new("next"), None, false);
        app.process_io(IoMsg::Saved { version: old, autosave: false, result: Err("disk full".into()) });
        assert!(app.log.iter().any(|line| line.text.contains("disk full")));
    }

    #[test]
    fn polars_follow_a_foil_rename_and_an_edited_foil_drops_them() {
        let polar = |foil: &foiley_foil2d::Foil| FoilPolar { name: "T1".into(), foil: foil.name.clone(), foil_hash: Some(foil.geom_hash()), viscous: true, points: vec![FoilPoint::default(), FoilPoint { alpha: 2.0, cl: 0.2, ..Default::default() }], ..Default::default() };
        let mut app = app();
        let foil = app.project.foils[0].clone();
        app.track_job(1, Pending::Batch);
        app.rename_foil(&foil.name, "Root");
        app.rename_foil("Root", "Root 2");
        let names = app.pending.remove(0).foil_names;
        let mut renamed = polar(&foil);
        app.follow_foil_names(&mut renamed, &names);
        assert_eq!(renamed.foil, "Root 2");
        app.apply_output(app.job_generation, "batch", Pending::Batch, JobOutput::Batch(vec![renamed]));
        assert_eq!(app.project.foil_polars.len(), 1);

        // the other foil is edited while its polar and a chained 3D run are computed
        let tail = app.project.foils[1].clone();
        let plane = app.project.planes[0].clone();
        let start = app.foil_db();
        app.project.foils[1] = foiley_foil2d::Foil { name: tail.name.clone(), ..foiley_foil2d::Foil::naca("4415").unwrap() };
        app.apply_output(app.job_generation, "batch", Pending::Batch, JobOutput::Batch(vec![polar(&tail)]));
        let target = PolarTarget::with_inputs(&plane, start);
        let inviscid = PlanePolarDef { viscous: false, ..Default::default() };
        let jobs = app.pending.len();
        let stopped = PolarTarget { cancelled: true, ..target.clone() };
        app.apply_output(app.job_generation, "auto", Pending::AutoPolarsThen(Box::new((plane.clone(), inviscid.clone(), stopped))), JobOutput::Batch(vec![]));
        assert_eq!(app.pending.len(), jobs, "the 3D step started after \"Cancel all\"");
        app.apply_output(app.job_generation, "auto", Pending::AutoPolarsThen(Box::new((plane, inviscid, target))), JobOutput::Batch(vec![polar(&tail)]));
        assert_eq!(app.project.foil_polars.len(), 1, "a polar of the earlier shape was stored");
        assert!(app.log.iter().any(|line| line.text.contains("not stored")));
        assert!(matches!(app.pending.last().unwrap().action, Pending::PlanePolar(_)), "the 3D step still runs, on the foils it began with");
        app.jobs.cancel_all();
    }
}
