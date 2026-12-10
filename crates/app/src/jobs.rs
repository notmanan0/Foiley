//! Background job manager.
//!
//! Design rules (each one addresses a failure seen in xflr5/flow5):
//! * jobs own immutable copies of their inputs, so editing or deleting a
//!   foil/plane while it is being analysed is always safe;
//! * every job ends in exactly one terminal state (Done, Failed, Cancelled),
//!   even if the solver panics, so no dialog or caller can wait forever;
//! * cancellation is per job (no global flags);
//! * compute runs on a dedicated pool with one core left for the UI, and
//!   nothing here ever blocks the caller: the UI polls `jobs()` each frame;
//! * partial results (finished points / polars) are published as they come.

use foiley_core::{hash::Hash32, Progress};
use foiley_foil::analysis::{analyze_point, PointDetail};
use foiley_foil::batch::{run_batch, BatchCase};
use foiley_foil::{analyze, AnalysisSettings, Foil, FoilPolar, Sweep};
use foiley_plane::mesh::{build, Mesh, MeshOptions};
use foiley_plane::cad::Tri;
use foiley_plane::{run_polar, FoilDb, Fuse, Plane, PlaneOpp, PlanePolar, PlanePolarDef};
use std::collections::{BTreeMap, HashMap};
use std::panic::{catch_unwind, AssertUnwindSafe};
use std::sync::{Arc, Condvar, Mutex, OnceLock};
use std::time::{Duration, Instant};

pub type JobId = u64;

/// A target speed distribution for an inverse job and the node range it
/// modifies (`None`: the whole surface), as `foiley_foil::inverse::modify` returns.
pub type InverseTarget = (Vec<f64>, Option<(usize, usize)>);

/// What to compute.  Inputs are owned copies.
// one value per submitted job, moved once into the worker: its size does not matter
#[allow(clippy::large_enum_variant)]
pub enum JobKind {
    FoilPolar { foil: Foil, settings: AnalysisSettings, sweep: Sweep },
    FoilPoint { foil: Foil, settings: AnalysisSettings, value: f64, is_alpha: bool },
    Batch { foils: Vec<Foil>, cases: Vec<BatchCase>, settings: AnalysisSettings, sweep: Sweep },
    /// the batches of an `auto::plan`, one after the other (output: `Batch`)
    AutoPolars { batches: Vec<crate::auto::AutoBatch> },
    /// Plan and generate the 2D polars on the worker (output: `Batch`).
    PrepareAutoPolars { plane: Plane, foils: Vec<Foil>, db: Arc<FoilDb>, def: PlanePolarDef, count: usize, defaults: HashMap<String, AnalysisSettings> },
    PlanePolar { plane: Plane, db: FoilDb, def: PlanePolarDef },
    Mesh { plane: Plane, db: FoilDb, options: MeshOptions },
    /// Hash a mesh for comparison with a 3D polar's manifest; `foils` maps
    /// renamed foils to the names the polar ran with.
    MeshHash { plane: Plane, db: FoilDb, options: MeshOptions, foils: BTreeMap<String, String> },
    Optimise { foil: Foil, settings: foiley_foil::optim::OptimSettings },
    Inverse { foil: Foil, alpha: f64, mode: foiley_foil::inverse::InverseMode, paneling: foiley_foil::foil::Paneling, target: Option<InverseTarget>, iterations: usize },
    /// Read and tessellate an STL / STEP body (F024).
    CadImport(CadImport),
}

/// CAD file formats a body can be imported from.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum CadFormat {
    Stl,
    Step,
}

impl CadFormat {
    /// From the file extension (`.stl`, `.step`, `.stp`, any case).
    pub fn from_path(path: &std::path::Path) -> Option<CadFormat> {
        match path.extension()?.to_string_lossy().to_lowercase().as_str() {
            "stl" => Some(CadFormat::Stl),
            "step" | "stp" => Some(CadFormat::Step),
            _ => None,
        }
    }
}

/// A CAD import request: the file's bytes (owned, read by the caller) and
/// where the result goes.  The job only produces triangles; the caller
/// applies them with [`CadImportResult::apply`] when the job is done.
#[derive(Clone, Debug)]
pub struct CadImport {
    /// body name (usually the file stem)
    pub name: String,
    pub format: CadFormat,
    pub bytes: Vec<u8>,
    /// extra factor to metres applied after reading (1 = automatic: STEP
    /// files carry their units, STL files are taken as metres)
    pub scale: f64,
    /// approximate triangle count for STEP tessellation
    pub target_triangles: usize,
    /// index of the plane body (`Plane::fuses`) to replace; the length of
    /// the list appends a new body
    pub body: usize,
}

/// Output of a [`JobKind::CadImport`] job.
#[derive(Clone, Debug)]
pub struct CadImportResult {
    pub body: usize,
    pub name: String,
    pub triangles: Vec<Tri>,
    /// reader notes (also logged on the job)
    pub notes: Vec<String>,
}

impl CadImportResult {
    /// Put the imported surface into body `self.body` of `plane`: replaces
    /// that body (keeping its structural mass) or appends one when
    /// `body == plane.fuses.len()`.  Returns a one-line summary.
    pub fn apply(self, plane: &mut Plane) -> Result<String, String> {
        let n = plane.fuses.len();
        if self.body > n {
            return Err(format!("body {} does not exist ({} bodies in '{}')", self.body + 1, n, plane.name));
        }
        let mass = plane.fuses.get(self.body).map(|f| f.mass).unwrap_or(0.0);
        let nt = self.triangles.len();
        let f = Fuse::from_triangles(&self.name, self.triangles, mass);
        let msg = format!("body {} '{}': {} triangles, length {:.3} m", self.body + 1, self.name, nt, f.length());
        if self.body == n {
            plane.fuses.push(f);
        } else {
            plane.fuses[self.body] = f;
        }
        Ok(msg)
    }
}

/// Read and tessellate a CAD body (the work of a [`JobKind::CadImport`] job).
pub fn read_cad(req: &CadImport, p: &Progress) -> Result<(Vec<Tri>, Vec<String>), String> {
    p.check().map_err(|e| e.to_string())?;
    let (mut tris, mut notes) = match req.format {
        CadFormat::Stl => (foiley_plane::cad::read_stl(&req.bytes)?, vec![]),
        CadFormat::Step => {
            let text = String::from_utf8_lossy(&req.bytes);
            foiley_plane::cad::read_step_target_with(&text, req.target_triangles.max(1), p).map_err(|e| if p.is_cancelled() { "cancelled by user".to_string() } else { e })?
        }
    };
    p.check().map_err(|e| e.to_string())?;
    if !(req.scale.is_finite() && req.scale > 0.0) {
        return Err(format!("bad unit scale {}", req.scale));
    }
    if req.scale != 1.0 {
        for t in &mut tris {
            for v in t.iter_mut() {
                *v = *v * req.scale;
            }
        }
        notes.push(format!("scaled by {}", req.scale));
    }
    notes.push(format!("{} triangles", tris.len()));
    Ok((tris, notes))
}

impl JobKind {
    pub fn kind_label(&self) -> &'static str {
        match self {
            JobKind::FoilPolar { .. } => "2D polar",
            JobKind::FoilPoint { .. } => "2D point",
            JobKind::Batch { .. } | JobKind::AutoPolars { .. } | JobKind::PrepareAutoPolars { .. } => "2D batch",
            JobKind::PlanePolar { .. } => "3D polar",
            JobKind::Mesh { .. } => "mesh",
            JobKind::MeshHash { .. } => "mesh verification",
            JobKind::Optimise { .. } => "optimiser",
            JobKind::Inverse { .. } => "inverse design",
            JobKind::CadImport(_) => "CAD import",
        }
    }

    /// Work the interface starts and supersedes on its own (meshes for the
    /// 3D view): a cancelled one is not reported.
    pub fn is_background(&self) -> bool {
        matches!(self, JobKind::Mesh { .. } | JobKind::MeshHash { .. })
    }
}

pub enum JobOutput {
    FoilPolar { polar: FoilPolar, details: Vec<PointDetail> },
    FoilPoint(Option<PointDetail>),
    Batch(Vec<FoilPolar>),
    PlanePolar(Box<PlanePolar>),
    Mesh { mesh: Mesh, hash: Hash32 },
    MeshHash(Hash32),
    Optimise(foiley_foil::optim::OptimResult),
    /// (new foil if a target was given, speed distribution)
    Inverse(Option<Foil>, foiley_foil::inverse::SpeedDist),
    CadImport(CadImportResult),
}

#[derive(Clone, Debug, PartialEq)]
pub enum JobStatus {
    Running,
    Done,
    Failed(String),
    Cancelled,
}

impl JobStatus {
    pub fn is_finished(&self) -> bool {
        !matches!(self, JobStatus::Running)
    }
}

/// Results published while a job runs.
#[derive(Default)]
pub struct Partial {
    pub plane_points: Vec<PlaneOpp>,
    pub foil_polars: Vec<FoilPolar>,
    /// optimiser state after each iteration
    pub optim: Option<foiley_foil::optim::OptimResult>,
}

pub struct Job {
    pub id: JobId,
    pub title: String,
    pub kind: &'static str,
    /// see [`JobKind::is_background`]
    pub background: bool,
    pub progress: Progress,
    status: Mutex<JobStatus>,
    status_cv: Condvar,
    output: Mutex<Option<JobOutput>>,
    pub partial: Mutex<Partial>,
    started: Instant,
    finished: Mutex<Option<Duration>>,
}

impl Job {
    pub fn status(&self) -> JobStatus {
        self.status.lock().unwrap().clone()
    }
    pub fn elapsed(&self) -> Duration {
        self.finished.lock().unwrap().unwrap_or_else(|| self.started.elapsed())
    }
    pub fn cancel(&self) {
        self.progress.cancel();
    }
    /// Take the final output (once).
    pub fn take_output(&self) -> Option<JobOutput> {
        self.output.lock().unwrap().take()
    }
    pub fn has_output(&self) -> bool {
        self.output.lock().unwrap().is_some()
    }
}

type Notify = Arc<dyn Fn() + Send + Sync>;

pub struct JobManager {
    pool: OnceLock<Arc<rayon::ThreadPool>>,
    jobs: Vec<Arc<Job>>,
    next: JobId,
    notify: Notify,
    pub threads: usize,
}

impl JobManager {
    /// `threads` = compute threads (0 = all cores but one).
    /// The underlying Rayon pool is constructed lazily on first `submit()`, so
    /// CLI invocations that never run a background job pay zero thread-spawn cost.
    pub fn new(threads: usize) -> Self {
        let cores = std::thread::available_parallelism().map(|n| n.get()).unwrap_or(4);
        let n = if threads == 0 { cores.saturating_sub(1).max(1) } else { threads };
        JobManager { pool: OnceLock::new(), jobs: Vec::new(), next: 1, notify: Arc::new(|| {}), threads: n }
    }

    fn pool(&self) -> Arc<rayon::ThreadPool> {
        let n = self.threads;
        self.pool
            .get_or_init(|| {
                Arc::new(
                    rayon::ThreadPoolBuilder::new()
                        .num_threads(n)
                        .thread_name(|i| format!("foiley-worker-{i}"))
                        .build()
                        .expect("thread pool"),
                )
            })
            .clone()
    }

    /// Called (from worker threads) whenever a job changes state or publishes
    /// partial results; the GUI uses it to request a repaint.
    pub fn set_notify(&mut self, f: impl Fn() + Send + Sync + 'static) {
        self.notify = Arc::new(f);
    }

    pub fn jobs(&self) -> &[Arc<Job>] {
        &self.jobs
    }
    pub fn get(&self, id: JobId) -> Option<Arc<Job>> {
        self.jobs.iter().find(|j| j.id == id).cloned()
    }
    pub fn running(&self) -> usize {
        self.jobs.iter().filter(|j| !j.status().is_finished()).count()
    }
    pub fn cancel_all(&self) {
        for j in &self.jobs {
            j.cancel();
        }
    }
    /// Remove finished jobs whose output was collected.
    pub fn clear_finished(&mut self) {
        self.jobs.retain(|j| !j.status().is_finished() || j.has_output());
    }

    /// Start a job; returns immediately.
    pub fn submit(&mut self, title: impl Into<String>, kind: JobKind) -> Arc<Job> {
        let progress = Progress::new();
        let job = Arc::new(Job {
            id: self.next,
            title: title.into(),
            kind: kind.kind_label(),
            background: kind.is_background(),
            progress,
            status: Mutex::new(JobStatus::Running),
            status_cv: Condvar::new(),
            output: Mutex::new(None),
            partial: Mutex::new(Partial::default()),
            started: Instant::now(),
            finished: Mutex::new(None),
        });
        self.next += 1;
        self.jobs.push(job.clone());
        let pool = self.pool();
        let notify = self.notify.clone();
        let j = job.clone();
        std::thread::Builder::new()
            .name(format!("foiley-job-{}", job.id))
            .spawn(move || {
                let res = catch_unwind(AssertUnwindSafe(|| pool.install(|| execute(&j, kind, &notify))));
                let status = match res {
                    Ok(Ok(out)) => {
                        *j.output.lock().unwrap() = Some(out);
                        if j.progress.is_cancelled() {
                            JobStatus::Cancelled
                        } else {
                            JobStatus::Done
                        }
                    }
                    Ok(Err(e)) if j.progress.is_cancelled() => {
                        let _ = e;
                        JobStatus::Cancelled
                    }
                    Ok(Err(e)) => JobStatus::Failed(e),
                    Err(p) => {
                        let msg = p.downcast_ref::<&str>().map(|s| s.to_string()).or_else(|| p.downcast_ref::<String>().cloned()).unwrap_or_else(|| "unknown".into());
                        JobStatus::Failed(format!("internal solver error ({msg}); the rest of the application is unaffected"))
                    }
                };
                match &status {
                    JobStatus::Failed(e) => j.progress.error(e.clone()),
                    JobStatus::Cancelled if !j.background => j.progress.warn("cancelled"),
                    _ => {}
                }
                *j.finished.lock().unwrap() = Some(j.started.elapsed());
                {
                    let mut st = j.status.lock().unwrap();
                    *st = status;
                    j.status_cv.notify_all();
                }
                notify();
            })
            .expect("spawn job thread");
        job
    }

    /// Block until a job finishes (CLI use only; never call from a UI thread).
    /// Wakes immediately via `Condvar` on completion, while ticking progress at
    /// ~20 Hz while running.
    pub fn wait(&self, id: JobId, mut tick: impl FnMut(&Job)) -> JobStatus {
        let Some(j) = self.get(id) else { return JobStatus::Failed("no such job".into()) };
        let mut st = j.status.lock().unwrap();
        loop {
            let s = st.clone();
            drop(st);
            tick(&j);
            if s.is_finished() {
                return s;
            }
            st = j.status.lock().unwrap();
            if st.is_finished() {
                let done = st.clone();
                drop(st);
                tick(&j);
                return done;
            }
            let (guard, _) = j.status_cv.wait_timeout(st, Duration::from_millis(50)).unwrap();
            st = guard;
        }
    }
}

fn execute(job: &Job, kind: JobKind, notify: &Notify) -> Result<JobOutput, String> {
    let p = &job.progress;
    match kind {
        JobKind::FoilPolar { foil, settings, sweep } => {
            let (polar, details) = analyze(&foil, &settings, &sweep, p).map_err(|e| e.to_string())?;
            p.info(format!("{}: {} points, {} not converged", polar.name, polar.points.len(), polar.failed.len()));
            Ok(JobOutput::FoilPolar { polar, details })
        }
        JobKind::FoilPoint { foil, settings, value, is_alpha } => {
            let d = analyze_point(&foil, &settings, value, is_alpha, p).map_err(|e| e.to_string())?;
            if d.is_none() {
                p.warn(format!("{}: point did not converge", foil.name));
            }
            Ok(JobOutput::FoilPoint(d))
        }
        JobKind::Batch { foils, cases, settings, sweep } => {
            let res = run_batch(&foils, &cases, &settings, &sweep, p, &|r| {
                if let Ok(pol) = &r.polar {
                    job.partial.lock().unwrap().foil_polars.push(pol.clone());
                    notify();
                }
            });
            p.check().map_err(|e| e.to_string())?;
            let mut out = Vec::new();
            let mut errs = 0;
            for r in res {
                match r.polar {
                    Ok(pol) => out.push(pol),
                    Err(_) => errs += 1,
                }
            }
            if errs > 0 {
                p.warn(format!("{errs} polar(s) failed"));
            }
            Ok(JobOutput::Batch(out))
        }
        JobKind::AutoPolars { batches } => execute_auto_batches(job, &batches, p, notify),
        JobKind::PrepareAutoPolars { plane, foils, db, def, count, defaults } => {
            p.stage("Planning 2D polar coverage");
            let plan = crate::auto::plan_with_progress(&plane, &foils, &db, &def, count, &defaults, &p.sub(0.0, 0.1))?;
            if !plan.is_empty() {
                p.info(format!("computing {}", plan.describe()));
            }
            execute_auto_batches(job, &plan.batches, &p.sub(0.1, 1.0), notify)
        }
        JobKind::PlanePolar { plane, db, def } => {
            let pol = run_polar(&plane, &db, &def, p, &|o| {
                job.partial.lock().unwrap().plane_points.push(o.clone());
                notify();
            })
            .map_err(|e| e.to_string())?;
            p.info(format!("{}: {} points ({} unknowns), {} failed", pol.name, pol.points.len(), pol.unknowns, pol.failed.len()));
            Ok(JobOutput::PlanePolar(Box::new(pol)))
        }
        JobKind::Optimise { foil, settings } => {
            let r = foiley_foil::optim::optimise(&foil, &settings, p, &|_, res| {
                job.partial.lock().unwrap().optim = Some(res.clone());
                notify();
            })
            .map_err(|e| e.to_string())?;
            p.info(format!("optimiser: {} evaluations, {} Pareto designs", r.evaluations, r.pareto.len()));
            Ok(JobOutput::Optimise(r))
        }
        JobKind::Inverse { foil, alpha, mode, paneling, target, iterations } => {
            p.stage("Inverse design");
            let out = match target {
                None => (None, foiley_foil::inverse::speed_distribution(&foil, alpha, mode, &paneling).map_err(|e| e.to_string())?),
                Some((t, seg)) => {
                    let (f, d) = foiley_foil::inverse::solve(&foil, alpha, mode, &paneling, &t, seg, iterations).map_err(|e| e.to_string())?;
                    (Some(f), d)
                }
            };
            p.set(1.0);
            Ok(JobOutput::Inverse(out.0, out.1))
        }
        JobKind::CadImport(req) => {
            p.stage(format!("Reading {}", req.name));
            let (triangles, notes) = read_cad(&req, p)?;
            for n in &notes {
                p.info(format!("{}: {n}", req.name));
            }
            p.set(1.0);
            Ok(JobOutput::CadImport(CadImportResult { body: req.body, name: req.name, triangles, notes }))
        }
        JobKind::Mesh { plane, db, options } => {
            p.stage("Meshing");
            let mesh = build(&plane, &db, &options).map_err(|e| e.to_string())?;
            let hash = foiley_plane::provenance::mesh_hash(&mesh);
            p.set(1.0);
            Ok(JobOutput::Mesh { mesh, hash })
        }
        JobKind::MeshHash { plane, db, options, foils } => {
            p.stage("Verifying base mesh");
            let mesh = build(&plane, &db, &options).map_err(|e| e.to_string())?;
            let hash = foiley_plane::provenance::mesh_hash_as(&mesh, &foils);
            p.set(1.0);
            Ok(JobOutput::MeshHash(hash))
        }
    }
}

fn execute_auto_batches(job: &Job, batches: &[crate::auto::AutoBatch], progress: &Progress, notify: &Notify) -> Result<JobOutput, String> {
    let mut out = Vec::new();
    let mut errors = 0;
    for (i, batch) in batches.iter().enumerate() {
        let results = run_batch(&batch.foils, &batch.cases, &batch.settings, &batch.sweep, &progress.part(i, batches.len()), &|r| {
            if let Ok(polar) = &r.polar {
                job.partial.lock().unwrap().foil_polars.push(polar.clone());
                notify();
            }
        });
        progress.check().map_err(|e| e.to_string())?;
        for result in results {
            match result.polar {
                Ok(polar) => out.push(polar),
                Err(_) => errors += 1,
            }
        }
    }
    if errors > 0 {
        progress.warn(format!("{errors} polar(s) failed"));
    }
    Ok(JobOutput::Batch(out))
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn only_foreground_jobs_report_cancellation() {
        let mut m = JobManager::new(1);
        let foil = Foil::naca("0012").unwrap();
        // the long polar holds the one compute thread, so both are cancelled before they finish
        let polar = m.submit("polar", JobKind::FoilPolar { foil, settings: AnalysisSettings::default(), sweep: Sweep::Alpha { from: -10.0, to: 15.0, step: 0.05 } });
        let p = crate::Project::starter();
        let mesh = m.submit("mesh", JobKind::MeshHash { plane: p.planes[0].clone(), db: p.foil_db(), options: MeshOptions::default(), foils: BTreeMap::new() });
        m.cancel_all();
        assert!(mesh.background && !polar.background);
        for job in [&polar, &mesh] {
            assert_eq!(m.wait(job.id, |_| {}), JobStatus::Cancelled);
        }
        let logged = |job: &Job| job.progress.drain_log().iter().any(|line| line.text == "cancelled");
        assert!(logged(&polar));
        assert!(!logged(&mesh), "a superseded background job was reported");
        assert!(mesh.has_output(), "the mesh hash is complete even though it was cancelled");
    }

    #[test]
    fn jobs_finish_cancel_and_survive_errors() {
        let mut m = JobManager::new(2);
        let f = Foil::naca("0012").unwrap();
        let a = m.submit("ok", JobKind::FoilPolar { foil: f.clone(), settings: AnalysisSettings::default(), sweep: Sweep::Alpha { from: 0.0, to: 4.0, step: 1.0 } });
        let b = m.submit("bad", JobKind::FoilPolar { foil: f.clone(), settings: AnalysisSettings { re: -1.0, ..Default::default() }, sweep: Sweep::Alpha { from: 0.0, to: 4.0, step: 1.0 } });
        let c = m.submit("cancel", JobKind::FoilPolar { foil: f, settings: AnalysisSettings::default(), sweep: Sweep::Alpha { from: -10.0, to: 15.0, step: 0.05 } });
        c.cancel();
        assert_eq!(m.wait(a.id, |_| {}), JobStatus::Done);
        assert!(matches!(m.wait(b.id, |_| {}), JobStatus::Failed(_)));
        assert_eq!(m.wait(c.id, |_| {}), JobStatus::Cancelled);
        assert!(matches!(a.take_output(), Some(JobOutput::FoilPolar { .. })));
    }

    #[test]
    fn running_batch_job_cancels_promptly() {
        let mut m = JobManager::new(0);
        let foils = vec![Foil::naca("4412").unwrap()];
        let cases = foiley_foil::batch::re_list_geometric(5e4, 1e6, 40).into_iter().flat_map(|re| [7.0, 8.0, 9.0].map(|ncrit| BatchCase { re, mach: 0.0, ncrit })).collect();
        let j = m.submit("batch", JobKind::Batch { foils, cases, settings: AnalysisSettings::default(), sweep: Sweep::Alpha { from: -10.0, to: 12.0, step: 0.5 } });
        std::thread::sleep(Duration::from_millis(1500));
        assert_eq!(j.status(), JobStatus::Running);
        let t = Instant::now();
        let before = j.progress.fraction();
        j.cancel();
        assert_eq!(m.wait(j.id, |_| {}), JobStatus::Cancelled);
        let after = j.progress.fraction();
        println!("batch job stopped {:.2} s after cancel, progress {:.0}% -> {:.0}%", t.elapsed().as_secs_f64(), before * 100.0, after * 100.0);
        // cancellation lands between points; unoptimised builds solve ~10x slower
        let limit = Duration::from_secs(if cfg!(debug_assertions) { 15 } else { 2 });
        assert!(t.elapsed() < limit, "took {:?}", t.elapsed());
        // polars skipped by the cancel must not count as done
        assert!(after < 0.9, "progress jumped to {after}");
    }
}
