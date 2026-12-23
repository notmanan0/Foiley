//! Background jobs: submission, results applied to the project, and the jobs panel.

use crate::*;

impl App {
    pub fn submit(&mut self, title: String, kind: JobKind, then: Pending) {
        let j = self.jobs.submit(title, kind);
        self.track_job(j.id, then);
        self.bottom_tab = 0;
    }

    pub(crate) fn track_job(&mut self, id: JobId, action: Pending) {
        self.pending.push(PendingJob { id, generation: self.job_generation, action, foil_names: HashMap::new() });
    }

    pub(crate) fn current_job(&self, id: JobId) -> bool {
        self.pending.iter().any(|p| p.id == id && p.generation == self.job_generation)
    }

    pub(crate) fn invalidate_project_jobs(&mut self) {
        self.job_generation += 1;
        for pending in &self.pending {
            if let Some(job) = self.jobs.get(pending.id) {
                job.cancel();
            }
        }
        // Keep their ownership records until completion so cancelled partial
        // results are collected and discarded, never applied to the successor.
        self.pui.mesh_job = None;
        self.fui.opt_job = None;
        self.details.clear();
        self.point_detail = None;
    }

    /// Collect finished jobs and log lines.
    pub(crate) fn process_jobs(&mut self) {
        for j in self.jobs.jobs() {
            for l in j.progress.drain_log() {
                self.log.push(LogLine { level: l.level, text: l.text, job: j.title.clone() });
            }
        }
        if self.log.len() > 5000 {
            self.log.drain(0..1000);
        }
        let mut done = Vec::new();
        for (i, pending) in self.pending.iter().enumerate() {
            // a job removed from the list ("Clear finished") counts as finished
            if self.jobs.get(pending.id).is_none_or(|j| j.status().is_finished()) {
                done.push(i);
            }
        }
        for i in done.into_iter().rev() {
            let PendingJob { id, generation, action: mut what, foil_names } = self.pending.remove(i);
            let job = self.jobs.get(id);
            let st = job.as_ref().map_or(JobStatus::Cancelled, |job| job.status());
            let mut out = job.as_ref().and_then(|job| job.take_output());
            if generation != self.job_generation { continue; }
            if let Pending::AutoPolarsThen(chain) = &mut what {
                // "Cancel all" may come after the last 2D polar
                chain.2.cancelled = job.as_ref().is_none_or(|job| job.progress.is_cancelled());
            }
            // 2D polars follow a rename of their foil; the polars of a chained
            // 3D run keep the names its plane was submitted with for now
            if !matches!(what, Pending::AutoPolarsThen(_)) {
                match &mut out {
                    Some(JobOutput::FoilPolar { polar, .. }) => self.follow_foil_names(polar, &foil_names),
                    Some(JobOutput::Batch(polars)) => polars.iter_mut().for_each(|polar| self.follow_foil_names(polar, &foil_names)),
                    _ => {}
                }
            }
            if matches!(what, Pending::BaseMeshHash) {
                // A finished hash is valid even if the job was cancelled at
                // the end; a cancelled job without one is asked for again.
                let outcome = match (out, st) {
                    (Some(JobOutput::MeshHash(hash)), _) => Some(Ok(hash)),
                    (_, JobStatus::Cancelled) => None,
                    _ => Some(Err("could not verify the base mesh")),
                };
                self.pui.finish_base_mesh_hash(id, outcome);
                continue;
            }
            let Some(job) = job else { continue };
            match (st, out) {
                (JobStatus::Done, Some(out)) | (JobStatus::Cancelled, Some(out)) => self.apply_output(generation, &job.title, what, out),
                (JobStatus::Failed(e), _) => {
                    if self.fui.opt_job.as_ref().is_some_and(|(jid, _)| *jid == id) {
                        self.fui.opt_job = None;
                    }
                    self.notify(format!("{} failed: {e}", job.title), true);
                }
                (JobStatus::Cancelled, None) => {
                    if self.fui.opt_job.as_ref().is_some_and(|(jid, _)| *jid == id) {
                        self.fui.opt_job = None;
                    }
                    self.notify(format!("{} cancelled", job.title), false);
                }
                _ => {}
            }
        }
    }

    /// Name the foil of a finished polar as it is called now.  An undone
    /// rename leaves the foil under its submitted name.
    pub(crate) fn follow_foil_names(&self, polar: &mut FoilPolar, names: &HashMap<String, String>) {
        let (base, flap) = match foiley_app::auto::parse_deflected(&polar.foil) {
            Some((base, deg)) => (base.to_owned(), Some(deg)),
            None => (polar.foil.clone(), None),
        };
        if let Some(name) = names.get(&base).filter(|name| self.project.foil(name).is_some()) {
            polar.foil = flap.map_or_else(|| name.clone(), |deg| foiley_app::auto::deflected_name(name, deg));
        }
    }

    /// Whether a finished 2D polar still describes its foil in the project.
    /// `start` has the foils as they were when a chained run began: a
    /// deflected copy has no hash of its base to compare.
    fn polar_is_current(&self, polar: &FoilPolar, start: Option<&(Arc<FoilDb>, String)>) -> bool {
        let base = foiley_app::auto::parse_deflected(&polar.foil).map_or(polar.foil.as_str(), |(base, _)| base);
        let Some(foil) = self.project.foil(base) else { return false };
        match start {
            Some((db, submitted)) => db.foil_hash(submitted).is_none_or(|h| h == foil.geom_hash()) && (base == polar.foil || db.shape(submitted).is_none_or(|s| s.hinge == foil.hinge)),
            None => polar.foil_hash.is_none_or(|h| h == foil.geom_hash()),
        }
    }

    fn report_dropped_polars(&mut self, foils: std::collections::BTreeSet<String>) {
        if !foils.is_empty() {
            let names = foils.into_iter().collect::<Vec<_>>().join(", ");
            self.notify(format!("2D polars of {names} not stored: the foil was edited or deleted while they were computed"), true);
        }
    }

    pub(crate) fn apply_output(&mut self, generation: u64, title: &str, what: Pending, out: JobOutput) {
        if generation != self.job_generation { return; }
        match (what, out) {
            (Pending::FoilPolar, JobOutput::FoilPolar { polar, .. }) if !self.polar_is_current(&polar, None) => {
                self.report_dropped_polars([polar.foil].into());
            }
            (Pending::FoilPolar, JobOutput::FoilPolar { polar, details }) => {
                let msg = format!("{}: {} points{}", polar.name, polar.points.len(), if polar.failed.is_empty() { String::new() } else { format!(", {} not converged", polar.failed.len()) });
                self.snapshot_foil_polars();
                let key = self.project.add_foil_polar(polar);
                if !details.is_empty() {
                    let stored = self.details.entry(key.clone()).or_default();
                    for detail in details {
                        stored.retain(|d| d.point != detail.point);
                        stored.push(detail);
                    }
                }
                self.fui.visible.insert(key);
                self.notify(msg, false);
            }
            (Pending::FoilPoint, JobOutput::FoilPoint(d)) => match d {
                Some(d) => {
                    self.point_detail = Some(d);
                    self.notify(format!("{title}: converged"), false);
                }
                None => self.notify(format!("{title}: did not converge - try a different alpha, Re, or Ncrit"), true),
            },
            (Pending::Batch, JobOutput::Batch(pols)) => {
                let all = pols.len();
                let (pols, dropped): (Vec<_>, Vec<_>) = pols.into_iter().partition(|p| self.polar_is_current(p, None));
                self.report_dropped_polars(dropped.into_iter().map(|p| p.foil).collect());
                if pols.is_empty() && all > 0 {
                    return;
                }
                self.snapshot_foil_polars();
                let n = pols.len();
                for p in pols {
                    let key = self.project.add_foil_polar(p);
                    self.fui.visible.insert(key);
                }
                self.notify(format!("{title}: {n} polars added"), false);
            }
            (Pending::AutoPolarsThen(b), JobOutput::Batch(pols)) => {
                let (plane, def, mut target) = *b;
                // The 3D step uses the foils the run began with, whatever
                // happened to the project's since.
                let start = target.inputs.take().unwrap_or_else(|| self.foil_db());
                let mut db = (*start).clone();
                for p in &pols {
                    db.add_polar(&foiley_app::auto::adopt(p.clone(), |base| start.foil_hash(base)));
                }
                // names as they are now, for the project
                let now: HashMap<String, String> = target.renamed.foils.iter().map(|(now, then)| (then.clone(), now.clone())).collect();
                let (mut keep, mut dropped) = (vec![], std::collections::BTreeSet::new());
                for mut p in pols {
                    let submitted = foiley_app::auto::parse_deflected(&p.foil).map_or(p.foil.clone(), |(base, _)| base.to_owned());
                    self.follow_foil_names(&mut p, &now);
                    if self.polar_is_current(&p, Some(&(Arc::clone(&start), submitted.clone()))) {
                        keep.push(p);
                    } else {
                        dropped.insert(submitted);
                    }
                }
                if !keep.is_empty() {
                    self.snapshot_foil_polars();
                    for p in keep {
                        self.project.add_foil_polar(p);
                    }
                }
                self.report_dropped_polars(dropped);
                let t = format!("{} - {}", target.plane, def.name);
                if target.cancelled {
                    self.notify(format!("{t} cancelled"), false);
                    return;
                }
                self.submit(t, JobKind::PlanePolar { plane, db, def }, Pending::PlanePolar(target));
            }
            (Pending::PlanePolar(target), JobOutput::PlanePolar(pol)) => {
                let mut pol = *pol;
                target.apply(&mut pol, &self.project);
                self.snapshot();
                let msg = format!("{}: {} points ({} unknowns){}", pol.name, pol.points.len(), pol.unknowns, if pol.failed.is_empty() { String::new() } else { format!(", {} failed", pol.failed.len()) });
                let key = (pol.plane.clone(), pol.name.clone());
                self.pui.visible.insert(key.clone());
                self.pui.sel_polar = Some(key);
                self.pui.sel_point = pol.points.len().saturating_sub(1).min(pol.points.len() / 2);
                self.project.add_plane_polar(pol);
                self.notify(msg, false);
            }
            (Pending::Inverse(key), JobOutput::Inverse(foil, d)) => {
                // accept only for the foil the job was computed for, still
                // selected and unchanged (and, for a speed distribution, with
                // the same solver settings)
                let same_foil = self.sel_foil.as_deref() == Some(key.foil.as_str()) && self.project.foil(&key.foil).is_some_and(|f| foiley_foil2d::foil::node_hash(&f.x, &f.y) == key.hash);
                let same_settings = self.fui.inv_mode == key.mode && self.fui.inv_alpha == key.alpha && self.fui.repanel == key.paneling;
                if !same_foil || (foil.is_none() && !same_settings) {
                    self.notify(format!("{title}: discarded, the foil or the inverse settings changed while it ran"), false);
                    return;
                }
                match foil {
                    Some(f) => {
                        self.fui.preview = Some(f);
                        self.fui.preview_for = Some((key.foil.clone(), key.hash));
                        self.notify(format!("{title}: new foil ready (orange preview) - CL {:.3}", d.cl), false);
                    }
                    None => {
                        self.fui.qdist = Some(d);
                        self.fui.inv_target = None;
                        self.fui.inv_src = Some(key);
                    }
                }
            }
            (Pending::Optimise { id: job_id, meta }, JobOutput::Optimise(r)) => {
                // Only accept the result if this job is still the active optimiser job
                // (applying new 3D points or starting another run supersedes it).
                if self.fui.opt_job.as_ref().map(|(jid, _)| *jid) != Some(job_id) {
                    return;
                }
                self.fui.opt_job = None;
                let (msg, is_err) = match &r.best {
                    Some(b) if !b.op_points.is_empty() => {
                        let summary: Vec<String> = b
                            .op_points
                            .iter()
                            .enumerate()
                            .map(|(i, ev)| {
                                let delta = r
                                    .baseline
                                    .as_ref()
                                    .and_then(|base| base.op_points.get(i))
                                    .filter(|o| o.converged && o.cd > 1e-9)
                                    .map(|o| format!(" ({:+.1}%)", (ev.cd - o.cd) / o.cd * 100.0))
                                    .unwrap_or_default();
                                format!("{} CD {:.5}{delta}", ev.label, ev.cd)
                            })
                            .collect();
                        (format!("{title}: {} ({} evals)", summary.join(", "), r.evaluations), false)
                    }
                    Some(b) => (format!("{title}: best CL {:.4} CD {:.5} after {} evaluations", b.cl, b.cd, r.evaluations), false),
                    None => (format!("{title}: no design satisfied all constraints"), true),
                };
                self.fui.opt_sel_pareto = None;
                self.fui.opt_result = Some((r, *meta));
                self.notify(msg, is_err);
            }
            (Pending::CadImport { plane }, JobOutput::CadImport(r)) => match self.project.planes.iter().position(|p| p.name == plane) {
                Some(i) => {
                    let mut edited = self.project.planes[i].clone();
                    match r.apply(&mut edited) {
                        Ok(msg) => {
                            self.snapshot_plane_geometry();
                            self.project.planes[i] = edited;
                            self.notify(format!("{title}: {msg}"), false);
                        }
                        Err(e) => self.notify(format!("{title}: {e}"), true),
                    }
                }
                None => self.notify(format!("{title}: plane '{plane}' no longer exists"), true),
            },
            (Pending::Mesh(key), JobOutput::Mesh { mesh, hash }) if self.pui.mesh_job.map(|(_, pending_key)| pending_key) == Some(key) => {
                self.pui.mesh = Some((key, mesh));
                self.pui.mesh_hash = Some(hash);
                self.pui.mesh_job = None;
            }
            _ => {}
        }
    }

    pub(crate) fn jobs_panel(&mut self, ui: &mut egui::Ui) {
        ui.horizontal(|ui| {
            ui.selectable_value(&mut self.bottom_tab, 0, format!("Jobs ({} running)", self.jobs.running()));
            ui.selectable_value(&mut self.bottom_tab, 1, format!("Log ({})", self.log.len()));
            ui.separator();
            if self.bottom_tab == 0 {
                if ui.button("Cancel all").clicked() {
                    self.jobs.cancel_all();
                }
                if ui.button("Clear finished").clicked() {
                    self.jobs.clear_finished();
                }
                ui.label(RichText::new(format!("{} compute threads (one core kept free for the interface)", self.jobs.threads)).small());
            } else {
                ui.label("show:");
                ui.selectable_value(&mut self.log_min, LogLevel::Debug, "all");
                ui.selectable_value(&mut self.log_min, LogLevel::Info, "info");
                ui.selectable_value(&mut self.log_min, LogLevel::Warn, "warnings");
                if ui.button("Clear").clicked() {
                    self.log.clear();
                }
            }
        });
        ui.separator();
        if self.bottom_tab == 0 {
            egui::ScrollArea::vertical().id_salt("jobs").auto_shrink([false, false]).show(ui, |ui| {
                let jobs: Vec<_> = self.jobs.jobs().iter().rev().filter(|j| shown_in_jobs_panel(j)).cloned().collect();
                if jobs.is_empty() {
                    widgets::hint(ui, "No jobs yet. Analyses run here in the background; the window stays responsive and every job can be cancelled.");
                }
                for j in jobs {
                    ui.horizontal(|ui| {
                        let st = j.status();
                        let (ok, bad) = j.progress.counts();
                        let (txt, col) = match &st {
                            JobStatus::Running => ("running", Color32::from_rgb(90, 160, 255)),
                            JobStatus::Done => ("done", Color32::from_rgb(80, 190, 90)),
                            JobStatus::Cancelled => ("cancelled", Color32::GRAY),
                            JobStatus::Failed(_) => ("failed", Color32::from_rgb(230, 80, 70)),
                        };
                        ui.label(RichText::new(txt).color(col).strong());
                        ui.label(RichText::new(&j.title).strong());
                        ui.label(RichText::new(j.kind).small());
                        let f = if st == JobStatus::Done { 1.0 } else { j.progress.fraction() as f32 };
                        let mut stage = j.progress.stage_text();
                        if let JobStatus::Failed(e) = &st {
                            stage = e.clone();
                        }
                        ui.add(egui::ProgressBar::new(f).desired_width(260.0).text(format!("{:.0}%", f * 100.0)));
                        ui.label(widgets::fmt_secs(j.elapsed()));
                        if st == JobStatus::Running {
                            if let Some(eta) = j.progress.eta() {
                                ui.label(format!("ETA {}", widgets::fmt_secs(eta)));
                            }
                            if ui.button("Cancel").clicked() {
                                j.cancel();
                            }
                        }
                        if ok + bad > 0 {
                            ui.label(format!("{ok} ok"));
                            if bad > 0 {
                                ui.label(RichText::new(format!("{bad} failed")).color(Color32::from_rgb(230, 150, 60))).on_hover_text("points that did not converge even after the automatic recovery steps (they are listed in the log and excluded from the results)");
                            }
                        }
                        ui.label(RichText::new(stage).small());
                    });
                }
            });
        } else {
            egui::ScrollArea::vertical().id_salt("log").stick_to_bottom(true).auto_shrink([false, false]).show(ui, |ui| {
                for l in self.log.iter().filter(|l| l.level >= self.log_min) {
                    let col = match l.level {
                        LogLevel::Error => Color32::from_rgb(230, 80, 70),
                        LogLevel::Warn => Color32::from_rgb(230, 160, 60),
                        LogLevel::Debug => ui.visuals().weak_text_color(),
                        LogLevel::Info => ui.visuals().text_color(),
                    };
                    let prefix = if l.job.is_empty() { String::new() } else { format!("[{}] ", l.job) };
                    ui.label(RichText::new(format!("{prefix}{}", l.text)).color(col).monospace());
                }
            });
        }
    }
}
