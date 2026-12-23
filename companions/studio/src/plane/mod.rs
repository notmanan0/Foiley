//! Plane design, 3D analysis and stability modules.

mod analysis;
mod design;
mod stability;

use design::flap_targets;
use stability::gains_editor;

use crate::body_list::{self, BodyAction};
use crate::view3d::{self, Camera, ColorField, FieldRevision, MeshCache, Overlay, SelectionHighlight, ViewportInput};
use crate::widgets::{self, check, heading, hint, int, num, num_u, section, series_color};
use crate::{App, Pending, PolarTarget};
use eframe::egui::{self, Color32, RichText};
use egui_plot::{Legend, Line, MarkerShape, Plot, PlotPoint, PlotPoints, Points};
use foiley_app::{CadFormat, CadImport, JobId, JobKind, JobManager};
use foiley_core::atmosphere::{isa, Fluid};
use foiley_core::hash::Hash32;
use foiley_core::{Spacing, Vec3};
use foiley_aero3d::analysis::{ControlRange, ControlTarget, ElevatorTrim, ExtraDrag, Method, PlaneOpp, PolarKind, Range, RefDims, Setting};
use foiley_aero3d::geom::{FuseFrame, PointMass, Wing, WingKind, WingSection};
use foiley_aero3d::mesh::{Mesh, MeshOptions};
use foiley_aero3d::stability::{modal_initial_state, time_response};
use foiley_aero3d::{Plane, PlanePolar, PlanePolarDef};
use std::collections::{BTreeMap, HashMap, HashSet};
use std::hash::{Hash, Hasher};

pub struct PlaneUi {
    pub sel_wing: usize,
    /// selected body (index into `Plane::fuses`) in the fuselage tab
    pub sel_body: usize,
    pub design_tab: usize,
    pub def: PlanePolarDef,
    pub altitude: f64,
    pub water: bool,
    pub auto_polars: usize,
    pub visible: HashSet<(String, String)>,
    pub sel_polar: Option<(String, String)>,
    pub sel_point: usize,
    pub plots: [(usize, usize); 4],
    pub span_var: usize,
    /// Selected wing index (strip wing index) in the span station inspector.
    pub sel_station_wing: usize,
    /// Selected span position (m) for "Optimise this wing section".
    pub sel_station_y: Option<f64>,
    pub cam: Camera,
    view_cache: Option<MeshCache>,
    mesh_key: Option<CachedMeshKey>,
    pub mesh: Option<(u64, Mesh)>,
    pub mesh_hash: Option<Hash32>,
    pub mesh_job: Option<(JobId, u64)>,
    base_mesh_hash: Option<BaseMeshHash>,
    analysis_overlay_cache: Option<CachedAnalysisOverlay>,
    pub view_thick: bool,
    pub color_cp: bool,
    pub edges: bool,
    pub show_3d: bool,
    pub stab_long: bool,
    pub stab_mode: usize,
    pub resp_time: f64,
    pub resp_var: usize,
    /// 0 = free modal response, 1 step, 2 pulse, 3 doublet, 4 sine
    pub resp_kind: usize,
    pub resp_amp: f64,
    pub resp_arg: f64,
    /// Cached RK4 stability time-response series so the UI thread does not
    /// re-integrate 2,000 ODE steps on every mouse hover / scroll frame.
    resp_cache: Option<CachedResponse>,
    /// 3D polars (plane, name) whose plane was edited since they ran, at the
    /// project revision they were compared at
    outdated: Option<(crate::ProjectRevision, HashSet<(String, String)>)>,
}

#[derive(Clone, PartialEq, Eq)]
struct RespCacheKey {
    polar_key: Option<(String, String)>,
    point: usize,
    stab_long: bool,
    stab_mode: usize,
    resp_kind: usize,
    resp_time_bits: u64,
    resp_amp_bits: u64,
    resp_arg_bits: u64,
    forced: bool,
    a_bits: [[u64; 4]; 4],
    b_bits: [u64; 4],
}

struct CachedResponse {
    key: RespCacheKey,
    series: [Vec<PlotPoint>; 4],
    input: Option<Vec<PlotPoint>>,
}

impl Default for PlaneUi {
    fn default() -> Self {
        PlaneUi {
            sel_wing: 0,
            sel_body: 0,
            design_tab: 0,
            def: PlanePolarDef::default(),
            altitude: 0.0,
            water: false,
            auto_polars: 6,
            visible: HashSet::new(),
            sel_polar: None,
            sel_point: 0,
            plots: DEFAULT_3D_PLOTS,
            span_var: 0,
            sel_station_wing: 0,
            sel_station_y: None,
            cam: Camera::default(),
            view_cache: None,
            mesh_key: None,
            mesh: None,
            mesh_hash: None,
            mesh_job: None,
            base_mesh_hash: None,
            analysis_overlay_cache: None,
            view_thick: false,
            color_cp: true,
            edges: true,
            show_3d: true,
            stab_long: true,
            stab_mode: 0,
            resp_time: 10.0,
            resp_var: 0,
            resp_kind: 0,
            resp_amp: 0.2,
            resp_arg: 0.5,
            resp_cache: None,
            outdated: None,
        }
    }
}

impl PlaneUi {
    /// Whether the plane of a 3D polar was edited since the polar ran.
    fn is_outdated(&self, plane: &str, polar: &str) -> bool {
        self.outdated.as_ref().is_some_and(|(_, edited)| edited.iter().any(|(p, n)| p == plane && n == polar))
    }
}

struct CachedMeshKey {
    plane: usize,
    options: MeshOptions,
    key: u64,
}

#[derive(Clone, Debug, PartialEq, Eq)]
struct AnalysisOverlayKey {
    plane_idx: usize,
    point: FieldRevision,
    mesh_key: u64,
    base_mesh_hash: Option<Result<Hash32, &'static str>>,
}

struct BaseMeshHash {
    plane: usize,
    options: MeshOptions,
    /// renamed foils hashed under their run-time names (`RenamedLabels::foils`)
    foils: BTreeMap<String, String>,
    job: Option<JobId>,
    result: Result<Hash32, &'static str>,
}

struct CachedAnalysisOverlay {
    key: AnalysisOverlayKey,
    verified: Result<(), &'static str>,
    cp_range: Option<(f32, f32)>,
    overlay: Overlay,
}

pub(crate) struct AnalysisPreview {
    mesh_key: u64,
    method: Method,
    base_mesh_hash: Option<Result<Hash32, &'static str>>,
}

impl PlaneUi {
    pub(super) fn invalidate_mesh_key(&mut self, jobs: &JobManager) {
        self.mesh_key = None;
        self.cancel_base_mesh_hash(jobs);
        self.analysis_overlay_cache = None;
    }

    fn cancel_base_mesh_hash(&mut self, jobs: &JobManager) {
        if let Some(job) = self.base_mesh_hash.take().and_then(|base| base.job).and_then(|id| jobs.get(id)) {
            job.cancel();
        }
    }

    /// Store the outcome of verification job `job`; `None` (cancelled before
    /// it finished) forgets it, so that the next frame asks again.
    pub(super) fn finish_base_mesh_hash(&mut self, job: JobId, outcome: Option<Result<Hash32, &'static str>>) {
        if self.base_mesh_hash.as_ref().is_some_and(|base| base.job == Some(job)) {
            match outcome {
                Some(result) => {
                    let base = self.base_mesh_hash.as_mut().unwrap();
                    base.job = None;
                    base.result = result;
                }
                None => self.base_mesh_hash = None,
            }
        }
    }
}

pub const VARS3: [&str; 21] = ["alpha (deg)", "beta (deg)", "V (m/s)", "control", "CL", "CD", "CDi", "CDv", "CY", "Cm", "Cl (roll)", "Cn (yaw)", "CL/CD", "CL^1.5/CD", "Vz sink (m/s)", "efficiency e", "lift (N)", "drag (N)", "root bending (N.m)", "Xcp (m)", "Elevator (deg)"];
const DEFAULT_3D_PLOTS: [(usize, usize); 4] = [(0, 4), (5, 4), (0, 9), (0, 13)];
const TRIMMED_GLIDE_PLOTS: [(usize, usize); 4] = [(2, 14), (2, 12), (2, 20), (2, 0)];

/// Value of plot variable `i`; NaN when the point does not have it
/// (a lateral coefficient, the elevator deflection), and such points are left out of the plots.
fn var3(o: &PlaneOpp, i: usize) -> f64 {
    match i {
        0 => o.alpha,
        1 => o.beta,
        2 => o.velocity,
        3 => o.ctrl,
        4 => o.cl,
        5 => o.cd,
        6 => o.cdi,
        7 => o.cdv,
        8 => o.cy.unwrap_or(f64::NAN),
        9 => o.cm,
        10 => o.cr.unwrap_or(f64::NAN),
        11 => o.cn.unwrap_or(f64::NAN),
        12 => o.ld(),
        13 => {
            if o.cd > 0.0 {
                o.cl.max(0.0).powf(1.5) / o.cd
            } else {
                0.0
            }
        }
        14 => o.vz(),
        15 => o.efficiency,
        16 => o.lift,
        17 => o.drag,
        18 => o.root_bending,
        19 => o.x_cp,
        _ => o.elevator_deg.unwrap_or(f64::NAN),
    }
}

struct LivePlotPoint {
    order: f64,
    trimmed: bool,
    values: [f64; VARS3.len()],
}

impl LivePlotPoint {
    fn new(point: &PlaneOpp) -> Self {
        Self {
            order: if point.elevator_deg.is_some() { point.velocity } else { point.alpha + point.velocity + point.ctrl + point.beta },
            trimmed: point.elevator_deg.is_some(),
            values: std::array::from_fn(|i| var3(point, i)),
        }
    }
}

enum PolarPlotPoints<'a> {
    /// The optional increment identifies adjacent points in a T9 sweep.
    Completed(&'a [PlaneOpp], Option<f64>),
    Running(Vec<LivePlotPoint>),
}

impl<'a> PolarPlotPoints<'a> {
    fn completed(polar: &'a PlanePolar) -> Self {
        let step = polar.def.as_ref().filter(|d| d.kind == PolarKind::TrimmedGlide).map(|d| if d.range.step == 0.0 { 1.0 } else { d.range.step.abs() });
        Self::Completed(&polar.points, step)
    }

    fn coordinates(&self, x: usize, y: usize) -> Vec<[f64; 2]> {
        let finite = |xy: &[f64; 2]| xy[0].is_finite() && xy[1].is_finite();
        match self {
            Self::Completed(pts, _) => pts.iter().map(|o| [var3(o, x), var3(o, y)]).filter(finite).collect(),
            Self::Running(pts) => pts.iter().map(|p| [p.values[x], p.values[y]]).filter(finite).collect(),
        }
    }

    fn line_segments(&self, x: usize, y: usize, coordinates: &[[f64; 2]]) -> Vec<Vec<[f64; 2]>> {
        match self {
            Self::Completed(pts, Some(step)) => pts.chunk_by(|a, b| (b.velocity - a.velocity).abs() < 1.5 * step)
                .map(|segment| Self::Completed(segment, None).coordinates(x, y))
                .filter(|segment| segment.len() > 1)
                .collect(),
            // Show solved samples while the sweep runs without joining
            // them across speeds whose status is not yet known.
            Self::Running(pts) if pts.first().is_some_and(|p| p.trimmed) => Vec::new(),
            _ => vec![coordinates.to_vec()],
        }
    }
}

const SPANVARS: [&str; 11] = ["local Cl", "Cl c / MAC", "induced Cd", "viscous Cd", "induced angle (deg)", "Reynolds", "transition top x/c", "transition bottom x/c", "lift per span (N/m)", "bending moment (N.m)", "effective alpha (deg)"];

fn plane_key(p: &Plane, o: &MeshOptions, project: &foiley_app::Project) -> u64 {
    let mut h = std::collections::hash_map::DefaultHasher::new();
    serde_json::to_string(p).unwrap_or_default().hash(&mut h);
    o.thick.hash(&mut h);
    o.include_fuse.hash(&mut h);
    o.allow_missing_foils.hash(&mut h);
    o.triangulate.hash(&mut h);
    o.fuse_in_thin.hash(&mut h);
    o.flap_normals.hash(&mut h);
    o.elevator.map(|(wing, deg)| (wing, deg.to_bits())).hash(&mut h);
    let mut f: Vec<_> = o.flaps.iter().map(|(k, v)| (*k, v.to_bits())).collect();
    f.sort();
    f.hash(&mut h);
    let mut tilts: Vec<_> = o.tilts.iter().map(|(k, v)| (*k, v.to_bits())).collect();
    tilts.sort();
    tilts.hash(&mut h);
    let mut names = p.foil_names();
    names.sort();
    for name in names {
        name.hash(&mut h);
        // The database uses the last foil with this name. Use the exact
        // nodes here because the polar geometry hash quantizes coordinates.
        project.foils.iter().rfind(|foil| foil.name == name).map(|foil| {
            (foiley_foil2d::foil::node_hash(&foil.x, &foil.y), foil.hinge.map(|(x, y)| (x.to_bits(), y.to_bits())))
        }).hash(&mut h);
    }
    h.finish()
}

/// Mesh options for a specific operating point, applying T6 control ranges or
/// T7 stability gains at `ctrl`. Returns `(options, has_point_deflection)`.
fn point_mesh_options(def: &PlanePolarDef, ctrl: f64) -> (MeshOptions, bool) {
    let mut extra_flaps: HashMap<(usize, usize), f64> = HashMap::new();
    let mut tilts: HashMap<usize, f64> = HashMap::new();
    match def.kind {
        PolarKind::Control => {
            for r in &def.ranges {
                let val = r.min + ctrl * (r.max - r.min);
                match r.target {
                    ControlTarget::Flap { wing, index } => {
                        extra_flaps.insert((wing, index), val);
                    }
                    ControlTarget::Tilt { wing } => {
                        tilts.insert(wing, val);
                    }
                    _ => {}
                }
            }
        }
        PolarKind::Stability => {
            for &(target, gain) in &def.gains {
                match target {
                    ControlTarget::Flap { wing, index } => {
                        extra_flaps.insert((wing, index), gain * ctrl);
                    }
                    ControlTarget::Tilt { wing } => {
                        tilts.insert(wing, gain * ctrl);
                    }
                    _ => {}
                }
            }
        }
        _ => {}
    }
    let has_deflection = extra_flaps.values().any(|v| v.abs() > 1e-12) || tilts.values().any(|v| v.abs() > 1e-12);
    (foiley_aero3d::analysis::mesh_options(def, &extra_flaps, &tilts), has_deflection)
}

/// Robust 2nd/98th percentile range over finite `Cp` values. Returns `None` if
/// every value is non-finite or the slice is empty.
fn cp_display_range(cp: &[f32]) -> Option<(f32, f32)> {
    let mut v: Vec<f32> = cp.iter().copied().filter(|x| x.is_finite()).collect();
    if v.is_empty() {
        return None;
    }
    v.sort_by(|a, b| a.total_cmp(b));
    let pad = v.len() / 50;
    let lo = v[pad];
    let hi = v[v.len() - 1 - pad];
    Some((lo, hi))
}

/// Verify that `polar` / `opp` belong to `plane` and match the exact ordered
/// `mesh` before painting Cp, local Cl, wake, lift vectors, or NP overlays.
fn verify_analysis_mesh_match(
    plane: &Plane,
    polar: &PlanePolar,
    opp: &PlaneOpp,
    mesh: &Mesh,
    mesh_hash: Hash32,
    base_mesh_hash: Option<Result<Hash32, &'static str>>,
) -> Result<(), &'static str> {
    if polar.plane != plane.name {
        return Err("selected polar belongs to another plane — geometry-only view");
    }
    let Some(manifest) = polar.manifest.as_ref() else {
        return Err("polar has no provenance manifest — geometry-only view");
    };
    if !polar.matches_plane_geometry(plane) {
        return Err("plane edited since this polar ran — geometry-only view");
    }
    let Some(expected_hash) = manifest.mesh_hash else {
        return Err("polar has no mesh hash — geometry-only view");
    };
    let actual = match base_mesh_hash {
        Some(base) => base?,
        // renamed foils are hashed under the names the polar ran with
        None if !polar.renamed.foils.is_empty() => polar.mesh_hash(mesh),
        None => mesh_hash,
    };
    if actual != expected_hash {
        return Err("mesh or foils changed since this polar ran — geometry-only view");
    }
    if !opp.cp.is_empty() && opp.cp.len() != mesh.panels.len() {
        return Err("panel count mismatch with polar results — geometry-only view");
    }
    if !opp.strips.is_empty() {
        if opp.strips.len() != mesh.strips.len() {
            return Err("strip layout mismatch with polar results — geometry-only view");
        }
        for (s, r) in mesh.strips.iter().zip(&opp.strips) {
            if s.wing != r.wing
                || (s.span_pos - r.span_pos).abs() > 1e-3
                || (s.chord - r.chord).abs() > 1e-3
            {
                return Err("strip ordering mismatch with polar results — geometry-only view");
            }
        }
    }
    Ok(())
}

fn result_overlay(plane: &Plane, mesh: &Mesh, opp: &PlaneOpp, _method: Method) -> Overlay {
    let mut overlay = Overlay::default();
    overlay.points.push((opp.cog, Color32::YELLOW, "CoG".into()));
    if let Some(np) = opp.stability.as_ref().map(|s| s.x_np).filter(|x| x.is_finite()) {
        overlay.points.push((
            Vec3::new(np, 0.0, opp.cog.z),
            Color32::from_rgb(95, 225, 255),
            format!("NP x={np:.3} m"),
        ));
    }
    for line in &opp.wake {
        for segment in line.windows(2) {
            let world = |a: [f32; 3]| Vec3::new(a[0].into(), a[1].into(), a[2].into());
            overlay.lines.push((world(segment[0]), world(segment[1]), Color32::from_rgb(170, 200, 255)));
        }
    }
    if let Some(wing) = plane.main_wing() {
        let max_lift = opp.strips.iter().map(|s| s.lift_per_span.abs()).fold(0.0, f64::max).max(1e-9);
        let scale = 0.15 * wing.planform_span() / max_lift;
        let color = Color32::from_rgb(120, 230, 120);
        overlay.lines.extend(mesh.strips.iter().zip(&opp.strips).map(|(s, r)| {
            (s.c4, s.c4 + s.normal * (r.lift_per_span * scale), color)
        }));
    }
    overlay
}

/// Format a concise single-line hover readout for panel `panel_idx`.
fn format_panel_hover(plane: &Plane, mesh: &Mesh, panel_idx: usize, verified_opp: Option<(&PlaneOpp, Method)>) -> String {
    let Some(p) = mesh.panels.get(panel_idx) else {
        return String::new();
    };
    let owner = if let Some(b) = p.body_id {
        plane.fuses.get(b).map(|f| f.name.clone()).unwrap_or_else(|| format!("Body {}", b + 1))
    } else if let Some(w) = plane.wings.get(p.wing) {
        w.name.clone()
    } else {
        format!("Panel #{panel_idx}")
    };
    let flap_tag = if p.flap.is_some() { " (flap)" } else { "" };

    if let Some((opp, method)) = verified_opp {
        let mut parts = vec![format!("{owner}{flap_tag}")];
        if let Some(&cp) = opp.cp.get(panel_idx) {
            let label = if method.is_panel() { "Cp" } else { "dCp" };
            if cp.is_finite() {
                parts.push(format!("{label} {cp:+.4}"));
            } else {
                parts.push(format!("{label} n/a"));
            }
        }
        let strip = p.strip.and_then(|i| opp.strips.get(i));
        if let Some(sr) = strip {
            parts.push(format!("y={:.3} m", sr.span_pos));
            parts.push(format!("Cl {:.4}", sr.cl));
        }
        parts.push(format!("#{panel_idx}"));
        parts.join("  |  ")
    } else {
        format!(
            "{owner}{flap_tag}  |  #{panel_idx}  |  x={:.3} y={:.3} z={:.3} m",
            p.centre.x, p.centre.y, p.centre.z
        )
    }
}

impl App {
    /// Hash of the undeflected mesh of the active plane for a deflected T6/T7
    /// point, built in the background; `foils` are the polar's renamed foils.
    fn ensure_base_mesh_hash(&mut self, options: MeshOptions, foils: &BTreeMap<String, String>) -> Result<Hash32, &'static str> {
        let plane = self.sel_plane;
        let options = MeshOptions { allow_missing_foils: true, ..options };
        if let Some(base) = self.pui.base_mesh_hash.as_ref().filter(|base| base.plane == plane && base.options == options && base.foils == *foils) {
            // a job removed before its result was collected is asked for again
            if base.job.is_none_or(|id| self.jobs.get(id).is_some()) {
                return base.result;
            }
        }
        self.pui.cancel_base_mesh_hash(&self.jobs);
        let db = self.foil_db();
        let plane_data = &self.project.planes[plane];
        let job = self.jobs.submit(format!("verify mesh {}", plane_data.name), JobKind::MeshHash {
            plane: plane_data.clone(),
            db: (*db).clone(),
            options: options.clone(),
            foils: foils.clone(),
        });
        self.track_job(job.id, Pending::BaseMeshHash);
        let result = Err("verifying base mesh…");
        self.pui.base_mesh_hash = Some(BaseMeshHash { plane, options, foils: foils.clone(), job: Some(job.id), result });
        result
    }

    pub(crate) fn edit_active_plane(&mut self, mut edited: Plane) {
        let current = &self.project.planes[self.sel_plane];
        if edited == *current {
            return;
        }
        // Polars belong to a plane by its name, so no two planes may share one.
        if edited.name != current.name && self.project.planes.iter().enumerate().any(|(i, p)| i != self.sel_plane && p.name == edited.name) {
            let taken = std::mem::replace(&mut edited.name, current.name.clone());
            self.notify(format!("not renamed: there is already a plane named '{taken}'"), true);
            if edited == self.project.planes[self.sel_plane] {
                return;
            }
        }
        let current = &self.project.planes[self.sel_plane];
        // Adding or removing something is a step of its own; changed values
        // join the drag or the typing they are part of.
        let same_parts = edited.wings.len() == current.wings.len()
            && edited.fuses.len() == current.fuses.len()
            && edited.point_masses.len() == current.point_masses.len()
            && edited.wings.iter().zip(&current.wings).all(|(a, b)| a.sections.len() == b.sections.len());
        if let Err(error) = edited.validate() {
            self.toast = Some((error, std::time::Instant::now(), true));
        }
        if same_parts {
            self.snapshot_gesture();
        } else {
            self.snapshot();
        }
        self.pui.invalidate_mesh_key(&self.jobs);
        let before = &self.project.planes[self.sel_plane];
        let old_name = &before.name;
        // 3D polars of this plane, finished or running, follow a rename and
        // record renamed labels so that their results still show.
        for polar in self.project.plane_polars.iter_mut().filter(|polar| polar.plane == *old_name) {
            if edited.name != *old_name {
                let old_key = (old_name.clone(), polar.name.clone());
                let new_key = (edited.name.clone(), polar.name.clone());
                if self.pui.visible.remove(&old_key) {
                    self.pui.visible.insert(new_key.clone());
                }
                if self.pui.sel_polar.as_ref() == Some(&old_key) {
                    self.pui.sel_polar = Some(new_key);
                }
            }
            polar.follow_plane_edit(before, &edited);
        }
        for target in crate::polar_targets(&mut self.pending).filter(|target| target.plane == *old_name) {
            target.follow_plane_edit(before, &edited);
        }
        for pending in &mut self.pending {
            match &mut pending.action {
                Pending::CadImport { plane } if plane == old_name => plane.clone_from(&edited.name),
                Pending::Optimise { meta, .. } if edited.name != *old_name => meta.follow_plane_rename(old_name, &edited.name),
                _ => {}
            }
        }
        if edited.name != *old_name {
            self.fui.follow_plane_rename(old_name, &edited.name);
        }
        self.project.planes[self.sel_plane] = edited;
    }

    /// Find the 3D polars whose plane was edited since they ran (after a
    /// change of the project; see `PlaneUi::is_outdated`).
    fn refresh_outdated(&mut self) {
        if self.pui.outdated.as_ref().is_none_or(|(version, _)| *version != self.version) {
            let planes = &self.project.planes;
            let edited = self.project.plane_polars.iter().filter(|q| q.manifest.is_some() && planes.iter().any(|p| p.name == q.plane && !q.matches_plane_geometry(p)));
            self.pui.outdated = Some((self.version, edited.map(|q| (q.plane.clone(), q.name.clone())).collect()));
        }
    }

    fn preview_mesh_key(&mut self, options: &MeshOptions) -> u64 {
        let plane = self.sel_plane;
        if let Some(cached) = self.pui.mesh_key.as_ref().filter(|c| c.plane == plane && c.options == *options) {
            return cached.key;
        }
        let key = plane_key(&self.project.planes[plane], options, &self.project);
        self.pui.mesh_key = Some(CachedMeshKey { plane, options: options.clone(), key });
        key
    }

    /// Ask for a mesh of the active plane (built in the background).
    fn ensure_mesh(&mut self, opts: MeshOptions) -> u64 {
        let opts = MeshOptions { allow_missing_foils: true, ..opts };
        let key = self.preview_mesh_key(&opts);
        if self.pui.mesh.as_ref().map(|m| m.0) == Some(key) {
            if let Some((id, _)) = self.pui.mesh_job.take() {
                if let Some(job) = self.jobs.get(id) { job.cancel(); }
            }
            return key;
        }
        if let Some((id, pending_key)) = self.pui.mesh_job {
            if let Some(job) = self.jobs.get(id).filter(|j| !j.status().is_finished()) {
                if pending_key == key { return key; }
                job.cancel();
            }
            self.pui.mesh_job = None;
        }
        let db = self.foil_db();
        let plane = &self.project.planes[self.sel_plane];
        let missing: Vec<String> = plane.foil_names().into_iter().filter(|n| !db.has_foil(n)).collect();
        if !missing.is_empty() {
            self.toast = Some((format!("foils not loaded: {} (drawn as flat plates)", missing.join(", ")), std::time::Instant::now(), true));
        }
        let j = self.jobs.submit(format!("mesh {}", plane.name), JobKind::Mesh { plane: plane.clone(), db: (*db).clone(), options: opts });
        self.pui.mesh_job = Some((j.id, key));
        self.track_job(j.id, Pending::Mesh(key));
        key
    }
}

#[cfg(test)]
mod plot_regressions {
    use super::*;

    #[test]
    fn running_points_keep_order_and_plot_the_same_values_as_completed_points() {
        let completed = [
            PlaneOpp { alpha: -2.0, velocity: 11.0, cl: 0.15, cd: 0.02, ..Default::default() },
            PlaneOpp { alpha: 3.0, velocity: 11.0, beta: 2.0, ctrl: 0.5, cl: 0.7, cd: 0.04, cy: Some(0.1), ..Default::default() },
        ];
        let mut points: Vec<_> = completed.iter().rev().map(LivePlotPoint::new).collect();
        points.sort_by(|a, b| a.order.total_cmp(&b.order));
        let running = PolarPlotPoints::Running(points);
        let completed = PolarPlotPoints::Completed(&completed, None);

        for (y, label) in VARS3.iter().enumerate() {
            assert_eq!(running.coordinates(0, y), completed.coordinates(0, y), "{label}");
        }
        assert_eq!(running.coordinates(0, 8), [[3.0, 0.1]]);
    }

    #[test]
    fn trimmed_glide_plots_break_at_a_missing_speed() {
        let def = PlanePolarDef { kind: PolarKind::TrimmedGlide, range: Range { from: 8.0, to: 12.0, step: 1.0 }, ..Default::default() };
        let points = [8.0, 9.0, 11.0, 12.0].into_iter().map(|velocity| PlaneOpp { velocity, elevator_deg: Some(2.0), ..Default::default() }).collect();
        let polar = PlanePolar { def: Some(def), points, ..Default::default() };
        let series = PolarPlotPoints::completed(&polar);
        let (x, y) = TRIMMED_GLIDE_PLOTS[2];
        let xy = series.coordinates(x, y);
        assert_eq!(series.line_segments(x, y, &xy), [vec![[8.0, 2.0], [9.0, 2.0]], vec![[11.0, 2.0], [12.0, 2.0]]]);
    }
}

#[cfg(test)]
mod mesh_cache_regressions {
    use super::*;
    use foiley_app::{JobManager, JobOutput, Project};
    use foiley_foil2d::{Foil, FoilPoint, FoilPolar};
    use std::sync::Arc;

    #[test]
    fn mesh_key_tracks_referenced_geometry_hinge_missing_foil_and_options() {
        let mut project = Project::new("mesh inputs");
        let foil = Foil::naca("0012").unwrap();
        let plane = Plane::default_plane(&foil.name, &foil.name);
        let opts = MeshOptions::default();
        let missing = plane_key(&plane, &opts, &project);
        project.upsert_foil(foil.clone());
        let loaded = plane_key(&plane, &opts, &project);
        assert_ne!(missing, loaded);
        let mut same_name = Foil::naca("2412").unwrap();
        same_name.name = foil.name.clone();
        project.upsert_foil(same_name.clone());
        let replaced = plane_key(&plane, &opts, &project);
        assert_ne!(loaded, replaced);
        same_name.hinge = Some((0.7, 0.5));
        project.upsert_foil(same_name.clone());
        let hinged = plane_key(&plane, &opts, &project);
        assert_ne!(replaced, hinged);
        same_name.hinge = Some((0.8, 0.5));
        project.upsert_foil(same_name.clone());
        assert_ne!(hinged, plane_key(&plane, &opts, &project));
        let before_small_edit = plane_key(&plane, &opts, &project);
        let polar_hash = same_name.geom_hash();
        same_name.y[20] += 1e-12;
        assert_eq!(same_name.geom_hash(), polar_hash);
        project.upsert_foil(same_name);
        let unchanged = plane_key(&plane, &opts, &project);
        assert_ne!(unchanged, before_small_edit);
        project.foils[0].note = "documentation only".into();
        project.upsert_foil(Foil::naca("4412").unwrap());
        assert_eq!(unchanged, plane_key(&plane, &opts, &project), "unreferenced foils and notes do not affect a mesh");
        for altered in [
            MeshOptions { triangulate: true, ..Default::default() },
            MeshOptions { fuse_in_thin: true, ..Default::default() },
            MeshOptions { flap_normals: true, ..Default::default() },
            MeshOptions { tilts: [(0, 1.0)].into(), ..Default::default() },
        ] {
            assert_ne!(unchanged, plane_key(&plane, &altered, &project));
        }
    }

    #[test]
    fn preview_caches_follow_geometry_edits_and_completed_foil_polars() {
        let mut app = App::from_project(Project::starter(), JobManager::new(1), true);
        let opts = MeshOptions::default();
        let db = app.foil_db();
        let key = app.preview_mesh_key(&opts);
        assert!(Arc::ptr_eq(&db, &app.foil_db()));
        assert_eq!(key, app.preview_mesh_key(&opts));

        app.snapshot_plane_geometry();
        app.project.planes[0].wings[0].sections[0].chord *= 1.2;
        let edited = app.preview_mesh_key(&opts);
        assert_ne!(key, edited);
        assert!(Arc::ptr_eq(&db, &app.foil_db()));

        let polar = FoilPolar {
            foil: app.project.foils[0].name.clone(),
            re: 300_000.0,
            viscous: true,
            points: vec![FoilPoint::default(), FoilPoint { alpha: 2.0, cl: 0.2, ..Default::default() }],
            ..Default::default()
        };
        app.apply_output(app.job_generation, "batch", Pending::Batch, JobOutput::Batch(vec![polar]));
        let new_db = app.foil_db();
        assert!(!Arc::ptr_eq(&db, &new_db));
        assert_eq!(new_db.families().len(), 1);
        assert_eq!(app.pui.mesh_key.as_ref().unwrap().key, edited);
        app.undo();
        assert!(app.foil_db().families().is_empty());
        assert_eq!(app.preview_mesh_key(&opts), edited);
        app.undo();
        assert_eq!(app.preview_mesh_key(&opts), key);
        app.redo();
        assert_eq!(app.preview_mesh_key(&opts), edited);

        let thick = MeshOptions { thick: true, ..Default::default() };
        assert_ne!(app.preview_mesh_key(&thick), edited);
        app.project.planes.push(Plane::default_plane("NACA 0009", "NACA 2412"));
        app.sel_plane = 1;
        assert_ne!(app.preview_mesh_key(&opts), edited);
    }

    #[test]
    fn same_name_replacement_rebuilds_mesh_and_rejects_obsolete_completion() {
        let mut project = Project::new("mesh");
        let foil = Foil::naca("0012").unwrap();
        let mut plane = Plane::default_plane(&foil.name, &foil.name);
        for wing in &mut plane.wings {
            for section in &mut wing.sections { section.nx = 3; section.ny = 3; }
        }
        project.foils.push(foil.clone());
        project.planes.push(plane);
        let mut app = App::from_project(project, JobManager::new(1), true);
        app.ensure_mesh(MeshOptions::default());
        let old = app.pui.mesh_job.unwrap();
        app.jobs.wait(old.0, |_| {});
        app.process_jobs();
        let old_centres: Vec<_> = app.pui.mesh.as_ref().unwrap().1.panels.iter().map(|p| p.centre).collect();
        let mut cambered = Foil::naca("2412").unwrap();
        cambered.name = foil.name;
        app.snapshot_foil_geometry();
        app.project.upsert_foil(cambered.clone());
        app.ensure_mesh(MeshOptions::default());
        let obsolete = app.pui.mesh_job.unwrap();
        assert_ne!(old.1, obsolete.1);
        app.jobs.wait(obsolete.0, |_| {});
        // Change the hinge before collecting the old completion. Its result
        // must not overwrite the new request or clear its pending handle.
        cambered.hinge = Some((0.7, 0.5));
        app.snapshot_foil_geometry();
        app.project.upsert_foil(cambered);
        app.ensure_mesh(MeshOptions::default());
        let latest = app.pui.mesh_job.unwrap();
        assert_ne!(obsolete.1, latest.1);
        app.jobs.wait(latest.0, |_| {});
        app.process_jobs();
        let mesh = app.pui.mesh.as_ref().unwrap();
        assert_eq!(mesh.0, latest.1);
        assert_ne!(old_centres, mesh.1.panels.iter().map(|p| p.centre).collect::<Vec<_>>());
        assert!(app.pui.mesh_job.is_none());
    }
}

#[cfg(test)]
mod view3d_analysis_regressions {
    use super::*;
    use crate::view3d::{NavPreset, OrbitMode};
    use foiley_app::{JobManager, Project};
    use foiley_core::progress::Progress;
    use foiley_foil2d::Foil;
    use foiley_aero3d::analysis::{Range, run_polar};
    use foiley_aero3d::provenance::mesh_hash;

    fn coarse_plane_and_db() -> (Plane, foiley_aero3d::FoilDb, Foil) {
        let foil = Foil::naca("2412").unwrap();
        let mut plane = Plane::default_plane(&foil.name, &foil.name);
        for wing in &mut plane.wings {
            for sec in &mut wing.sections {
                sec.nx = 3;
                sec.ny = 3;
            }
        }
        let mut project = Project::new("test");
        project.foils.push(foil.clone());
        project.planes.push(plane.clone());
        let db = project.foil_db();
        (plane, db, foil)
    }

    #[test]
    fn verify_analysis_rejects_other_plane_same_count_edits_and_missing_manifest() {
        let (plane, db, _foil) = coarse_plane_and_db();
        let def = PlanePolarDef {
            method: Method::Vlm2,
            viscous: false,
            range: Range { from: 2.0, to: 2.0, step: 1.0 },
            ..Default::default()
        };

        let polar = run_polar(&plane, &db, &def, &Progress::none(), &|_| {}).unwrap();
        let opp = &polar.points[0];
        let opts = foiley_aero3d::analysis::mesh_options(&def, &HashMap::new(), &HashMap::new());
        let mesh = foiley_aero3d::mesh::build(&plane, &db, &opts).unwrap();

        // Exact plane + mesh verifies cleanly.
        let hash = mesh_hash(&mesh);
        assert!(verify_analysis_mesh_match(&plane, &polar, opp, &mesh, hash, None).is_ok());

        // Different plane with identical mesh count is rejected.
        let mut other_plane = plane.clone();
        other_plane.name = "Other Plane".into();
        assert!(verify_analysis_mesh_match(&other_plane, &polar, opp, &mesh, hash, None).is_err());

        // Same-count geometry edit (changing twist preserves exact panel & strip counts) is rejected.
        let mut edited = plane.clone();
        edited.wings[0].sections[0].twist += 3.0;
        let edited_mesh = foiley_aero3d::mesh::build(&edited, &db, &opts).unwrap();
        assert_eq!(edited_mesh.panels.len(), mesh.panels.len());
        assert_eq!(edited_mesh.strips.len(), mesh.strips.len());
        assert!(verify_analysis_mesh_match(&edited, &polar, opp, &edited_mesh, mesh_hash(&edited_mesh), None).is_err());

        // Same-count foil replacement (changing camber keeps identical plane struct & panel counts)
        // is still rejected via mesh_hash
        let mut sym = Foil::naca("0012").unwrap();
        sym.name = plane.wings[0].sections[0].foil_left.clone();
        let mut project2 = Project::new("foil_swap");
        project2.foils.push(sym);
        project2.planes.push(plane.clone());
        let db2 = project2.foil_db();
        let foil_swapped_mesh = foiley_aero3d::mesh::build(&plane, &db2, &opts).unwrap();
        assert_eq!(foil_swapped_mesh.panels.len(), mesh.panels.len());
        assert!(verify_analysis_mesh_match(&plane, &polar, opp, &foil_swapped_mesh, mesh_hash(&foil_swapped_mesh), None).is_err());

        // Polar without provenance manifest is rejected (geometry-only hover).
        let mut legacy = polar.clone();
        legacy.manifest = None;
        assert!(verify_analysis_mesh_match(&plane, &legacy, opp, &mesh, hash, None).is_err());

        let mut renamed = polar.clone();
        renamed.rename_plane(&other_plane.name);
        let renamed: PlanePolar = serde_json::from_str(&serde_json::to_string(&renamed).unwrap()).unwrap();
        assert!(verify_analysis_mesh_match(&other_plane, &renamed, opp, &mesh, hash, None).is_ok());
        other_plane.wings[0].sections[0].twist += 3.0;
        assert!(verify_analysis_mesh_match(&other_plane, &renamed, opp, &edited_mesh, mesh_hash(&edited_mesh), None).is_err());
    }

    #[test]
    fn cp_display_range_handles_empty_and_all_non_finite_safely() {
        assert_eq!(cp_display_range(&[]), None);
        assert_eq!(cp_display_range(&[f32::NAN, f32::INFINITY, f32::NEG_INFINITY]), None);
        let (lo, hi) = cp_display_range(&[f32::NAN, -1.2, 0.0, 0.8, f32::INFINITY]).unwrap();
        assert!((lo - (-1.2)).abs() < 1e-6);
        assert!((hi - 0.8).abs() < 1e-6);
    }

    #[test]
    fn point_mesh_options_applies_control_ranges_and_stability_gains() {
        let mut ctrl_def = PlanePolarDef { kind: PolarKind::Control, ..Default::default() };
        ctrl_def.ranges.push(ControlRange {
            target: ControlTarget::Tilt { wing: 1 },
            min: -4.0,
            max: 6.0,
        });
        let (opts, deflected) = point_mesh_options(&ctrl_def, 0.5);
        assert!(deflected);
        assert!((*opts.tilts.get(&1).unwrap() - 1.0).abs() < 1e-9);

        let mut stab_def = PlanePolarDef { kind: PolarKind::Stability, ..Default::default() };
        stab_def.gains.push((ControlTarget::Flap { wing: 0, index: 0 }, 10.0));
        let (opts_s, deflected_s) = point_mesh_options(&stab_def, 0.25);
        assert!(deflected_s);
        assert!((*opts_s.flaps.get(&(0, 0)).unwrap() - 2.5).abs() < 1e-9);

        let base_def = PlanePolarDef::default();
        let (_, deflected_b) = point_mesh_options(&base_def, 1.0);
        assert!(!deflected_b);
    }

    #[test]
    fn vlm_overlay_draws_loads_at_the_mesh_strips() {
        let (plane, db, _) = coarse_plane_and_db();
        let mesh = foiley_aero3d::mesh::build(&plane, &db, &MeshOptions::default()).unwrap();
        let def = PlanePolarDef { method: Method::Vlm2, ..Default::default() };
        let mut manifest = foiley_core::provenance::RunManifest::new(
            foiley_core::provenance::hash_json("foiley.def3d.v1", &def),
            foiley_aero3d::provenance::plane_hash(&plane),
        );
        manifest.mesh_hash = Some(mesh_hash(&mesh));
        let polar = PlanePolar { plane: plane.name.clone(), def: Some(def), manifest: Some(manifest), ..Default::default() };
        let point = PlaneOpp {
            strips: mesh
                .strips
                .iter()
                .map(|s| foiley_aero3d::analysis::StripResult { wing: s.wing, span_pos: s.span_pos, chord: s.chord, lift_per_span: 30.0, ..Default::default() })
                .collect(),
            ..Default::default()
        };
        assert!(verify_analysis_mesh_match(&plane, &polar, &point, &mesh, mesh_hash(&mesh), None).is_ok());
        let overlay = result_overlay(&plane, &mesh, &point, Method::Vlm2);
        assert_eq!(overlay.points[0].2, "CoG");
        assert_eq!(overlay.lines.len(), mesh.strips.len());
        for ((start, end, _), s) in overlay.lines.iter().zip(&mesh.strips) {
            assert!((start.y - s.c4.y).abs() < 1e-9);
            assert!((*end - *start).dot(s.normal) > 0.0);
        }
    }

    #[test]
    fn base_mesh_hash_reuses_completed_work_and_ignores_obsolete_jobs() {
        let (plane, _, foil) = coarse_plane_and_db();
        let mut project = Project::new("mesh");
        project.foils.push(foil);
        project.planes.push(plane);
        let mut app = App::from_project(project, JobManager::new(1), true);
        let options = MeshOptions::default();
        assert_eq!(app.ensure_base_mesh_hash(options.clone(), &BTreeMap::new()), Err("verifying base mesh…"));
        let old = app.pui.base_mesh_hash.as_ref().unwrap().job.unwrap();
        app.jobs.wait(old, |_| {});
        let mut plane = app.project.planes[0].clone();
        plane.wings[0].sections[0].twist = 3.0;
        app.edit_active_plane(plane);
        assert_eq!(app.ensure_base_mesh_hash(options.clone(), &BTreeMap::new()), Err("verifying base mesh…"));
        let new = app.pui.base_mesh_hash.as_ref().unwrap().job.unwrap();
        assert_ne!(old, new);
        app.jobs.wait(new, |_| {});
        app.process_jobs();
        let first = app.ensure_base_mesh_hash(options.clone(), &BTreeMap::new()).unwrap();
        let expected = foiley_aero3d::mesh::build(&app.project.planes[0], &app.project.foil_db(), &options).unwrap();
        assert_eq!(first, mesh_hash(&expected));
        assert_eq!(app.ensure_base_mesh_hash(options, &BTreeMap::new()), Ok(first));
        assert_eq!(app.jobs.jobs().len(), 2);
    }

    #[test]
    fn view3d_prefs_survive_project_replacement_while_camera_requests_refit() {
        let mut app = App::from_project(Project::starter(), JobManager::new(1), true);
        app.view3d_prefs.nav_preset = NavPreset::CadBlender;
        app.view3d_prefs.orbit_mode = OrbitMode::Trackball;
        app.view3d_prefs.perspective = false;
        app.view3d_prefs.show_grid = false;
        app.pui.cam.needs_fit = false;

        app.replace_project(Project::new("fresh"), None, false);
        assert_eq!(app.view3d_prefs.nav_preset, NavPreset::CadBlender);
        assert_eq!(app.view3d_prefs.orbit_mode, OrbitMode::Trackball);
        assert!(!app.view3d_prefs.perspective);
        assert!(!app.view3d_prefs.show_grid);
        assert!(app.pui.cam.needs_fit, "new project must auto-fit its aircraft");
    }

    fn inviscid_vlm() -> PlanePolarDef {
        PlanePolarDef { method: Method::Vlm2, viscous: false, range: Range { from: 2.0, to: 2.0, step: 1.0 }, ..Default::default() }
    }

    /// The coarse plane with one inviscid VLM polar, open in Studio.
    fn app_with_polar() -> App {
        let (plane, db, foil) = coarse_plane_and_db();
        let polar = run_polar(&plane, &db, &inviscid_vlm(), &Progress::none(), &|_| {}).unwrap();
        let mut project = Project::new("renames");
        project.foils.push(foil);
        project.planes.push(plane);
        project.add_plane_polar(polar);
        App::from_project(project, JobManager::new(1), true)
    }

    /// Verify the first polar's first point against a fresh mesh of its plane.
    fn overlay_check(app: &App) -> Result<(), &'static str> {
        let polar = &app.project.plane_polars[0];
        let plane = app.project.planes.iter().find(|p| p.name == polar.plane).ok_or("no such plane")?;
        let options = foiley_aero3d::analysis::mesh_options(polar.def.as_ref().unwrap(), &HashMap::new(), &HashMap::new());
        let mesh = foiley_aero3d::mesh::build(plane, &app.project.foil_db(), &options).unwrap();
        verify_analysis_mesh_match(plane, polar, &polar.points[0], &mesh, mesh_hash(&mesh), None)
    }

    #[test]
    fn cancelling_a_base_mesh_verification_does_not_hide_the_overlay() {
        let (plane, _, foil) = coarse_plane_and_db();
        let mut project = Project::new("mesh");
        project.foils.push(foil);
        project.planes.push(plane);
        let mut app = App::from_project(project, JobManager::new(1), true);
        let options = MeshOptions::default();
        let none = BTreeMap::new();
        let expected = mesh_hash(&foiley_aero3d::mesh::build(&app.project.planes[0], &app.project.foil_db(), &options).unwrap());

        // "Cancel all" to stop a long analysis while the verification waits
        // for the one compute thread: the mesh is still built, and its hash used
        let sweep = foiley_foil2d::Sweep::Alpha { from: -10.0, to: 15.0, step: 0.05 };
        let long = app.jobs.submit("long polar", JobKind::FoilPolar { foil: Foil::naca("0012").unwrap(), settings: Default::default(), sweep });
        assert_eq!(app.ensure_base_mesh_hash(options.clone(), &none), Err("verifying base mesh…"));
        let job = app.pui.base_mesh_hash.as_ref().unwrap().job.unwrap();
        app.jobs.cancel_all();
        assert_eq!(app.jobs.wait(long.id, |_| {}), foiley_app::JobStatus::Cancelled);
        assert_eq!(app.jobs.wait(job, |_| {}), foiley_app::JobStatus::Cancelled);
        app.process_jobs();
        assert_eq!(app.ensure_base_mesh_hash(options.clone(), &none), Ok(expected));

        // cancelled without a result: asked for again, not cached as a failure
        app.pui.invalidate_mesh_key(&app.jobs);
        assert!(app.ensure_base_mesh_hash(options.clone(), &none).is_err());
        let job = app.pui.base_mesh_hash.as_ref().unwrap().job.unwrap();
        app.pui.finish_base_mesh_hash(job, None);
        assert_eq!(app.ensure_base_mesh_hash(options.clone(), &none), Err("verifying base mesh…"));
        let again = app.pui.base_mesh_hash.as_ref().unwrap().job.unwrap();
        assert_ne!(job, again);

        // removed from the job list ("Clear finished") before it was collected
        app.jobs.wait(again, |_| {});
        app.jobs.get(again).unwrap().take_output();
        app.jobs.clear_finished();
        assert_eq!(app.ensure_base_mesh_hash(options.clone(), &none), Err("verifying base mesh…"));
        let last = app.pui.base_mesh_hash.as_ref().unwrap().job.unwrap();
        assert_ne!(last, again);
        app.jobs.wait(last, |_| {});
        // the forgotten job is still tracked until it ends, and may be scheduled last
        app.jobs.wait(job, |_| {});
        app.process_jobs();
        assert!(app.pending.is_empty(), "a vanished job left its pending entry behind");
        assert_eq!(app.ensure_base_mesh_hash(options, &none), Ok(expected));
    }

    #[test]
    fn renaming_a_foil_or_wing_keeps_the_analysis_overlay() {
        let mut app = app_with_polar();
        assert_eq!(overlay_check(&app), Ok(()));
        let foil = app.project.foils[0].name.clone();
        app.rename_foil(&foil, "Root");
        assert_eq!(overlay_check(&app), Ok(()), "a foil rename hid the overlay");

        // a deflected point verifies the undeflected mesh in the background
        let polar = &app.project.plane_polars[0];
        let expected = polar.manifest.as_ref().unwrap().mesh_hash;
        let options = foiley_aero3d::analysis::mesh_options(polar.def.as_ref().unwrap(), &HashMap::new(), &HashMap::new());
        let foils = polar.renamed.foils.clone();
        assert!(!foils.is_empty());
        assert!(app.ensure_base_mesh_hash(options.clone(), &foils).is_err());
        let job = app.pui.base_mesh_hash.as_ref().unwrap().job.unwrap();
        app.jobs.wait(job, |_| {});
        app.process_jobs();
        assert_eq!(app.ensure_base_mesh_hash(options, &foils).ok(), expected);

        let mut plane = app.project.planes[0].clone();
        plane.wings[0].name = "Main wing".into();
        app.edit_active_plane(plane);
        assert_eq!(overlay_check(&app), Ok(()), "a wing rename hid the overlay");
        let mut plane = app.project.planes[0].clone();
        plane.wings[0].sections[0].twist += 3.0;
        app.edit_active_plane(plane);
        assert!(overlay_check(&app).is_err(), "a geometry edit kept the overlay");
    }

    #[test]
    fn a_polar_that_finishes_after_a_rename_lands_on_the_renamed_plane() {
        let (plane, db, foil) = coarse_plane_and_db();
        let mut project = Project::new("running");
        project.foils.push(foil.clone());
        project.planes.push(plane.clone());
        let mut app = App::from_project(project.clone(), JobManager::new(1), true);
        let polar = run_polar(&plane, &db, &inviscid_vlm(), &Progress::none(), &|_| {}).unwrap();
        let finish = |app: &mut App| {
            let crate::PendingJob { generation, action, .. } = app.pending.remove(0);
            app.apply_output(generation, "3D polar", action, foiley_app::JobOutput::PlanePolar(Box::new(polar.clone())));
        };

        // the plane, a wing and a foil renamed while it ran
        app.track_job(1001, Pending::PlanePolar(PolarTarget::new(&plane)));
        let mut edited = plane.clone();
        edited.name = "Glider".into();
        edited.wings[0].name = "Main wing".into();
        app.edit_active_plane(edited);
        app.rename_foil(&foil.name, "Root");
        finish(&mut app);
        let arrived = &app.project.plane_polars[0];
        assert_eq!(arrived.plane, "Glider");
        assert_eq!(app.pui.sel_polar, Some(("Glider".to_string(), arrived.name.clone())));
        assert_eq!(overlay_check(&app), Ok(()));

        // a rename undone while it ran: the polar stays on the original name
        let mut app = App::from_project(project, JobManager::new(1), true);
        app.track_job(1002, Pending::PlanePolar(PolarTarget::new(&plane)));
        let mut edited = plane.clone();
        edited.name = "Renamed".into();
        app.edit_active_plane(edited);
        app.undo();
        finish(&mut app);
        assert_eq!(app.project.plane_polars[0].plane, plane.name);
        assert_eq!(overlay_check(&app), Ok(()));

        // the chained run after automatic 2D polars carries the rename along
        let mut app = App::from_project(Project::starter(), JobManager::new(1), true);
        let plane = app.project.planes[0].clone();
        app.track_job(1003, Pending::AutoPolarsThen(Box::new((plane.clone(), inviscid_vlm(), PolarTarget::new(&plane)))));
        let mut edited = plane.clone();
        edited.name = "Chained".into();
        app.edit_active_plane(edited);
        let crate::PendingJob { generation, action, .. } = app.pending.remove(0);
        app.apply_output(generation, "2D polars", action, foiley_app::JobOutput::Batch(vec![]));
        let chained = app.pending.last().unwrap();
        assert!(matches!(&chained.action, Pending::PlanePolar(target) if target.plane == "Chained"));
        app.jobs.cancel_all();
    }
}
