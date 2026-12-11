//! Foil design and 2D analysis modules.

mod analysis;
mod design;
mod inverse;
mod optim;

use optim::selected_optim_candidate;

use crate::widgets::{self, check, heading, hint, int, int_keep, num, num_keep, num_u, section, series_color};
use crate::{App, Pending};
use eframe::egui::{self, Color32, RichText};
use egui_plot::{Legend, Line, Plot, PlotPoints, Points};
use foiley_app::JobKind;
use foiley_foil2d::analysis::{PointDetail, PolarType};
use foiley_foil2d::batch::{re_list_geometric, BatchCase};
use foiley_foil2d::foil::{node_hash, NodeInput, Paneling};
use foiley_foil2d::{AnalysisSettings, Foil, FoilPoint, FoilPolar, Sweep};
use foiley_foil2d::inverse::{modify, InverseMode, ModKind, Modification, SpeedDist};
use foiley_foil2d::gen::cst::{Cst, CstFit};
use foiley_foil2d::gen::kt::KarmanTrefftz;
use foiley_foil2d::gen::parsec::Parsec;
use foiley_foil2d::gen::plate::{Plate, PlateCamber, PlateEdge};
use foiley_foil2d::optim::{Algorithm, Candidate, DragGoal, Goal, OperatingPoint, OptimResult, OptimSettings, Parameterization, SparConstraint};
use foiley_foil2d::Recipe;
use foiley_app::JobId;
use std::collections::{BTreeSet, HashMap, HashSet};

struct PolarLabel {
    key: (String, String),
    name: String,
}

/// Compute identities once per frame and reuse them across selectors and all
/// four plots. Only settings collisions need a short hash in their label.
fn polar_labels(polars: &[FoilPolar]) -> Vec<PolarLabel> {
    let mut labels: Vec<_> = polars.iter().map(|p| PolarLabel { key: p.key(), name: p.display_name() }).collect();
    let mut counts = HashMap::new();
    for label in &labels { *counts.entry((label.key.0.clone(), label.name.clone())).or_insert(0) += 1; }
    for label in &mut labels {
        if counts[&(label.key.0.clone(), label.name.clone())] > 1 {
            label.name.push_str(&format!(" / {}", &label.key.1[..12]));
        }
    }
    labels
}

/// What an inverse-design result was computed from: the foil (name and
/// node hash) and the solver settings.  A speed distribution is shown and
/// solved only while all of them still hold.
#[derive(Clone, Debug, PartialEq)]
pub struct InvKey {
    pub foil: String,
    pub hash: u64,
    pub mode: InverseMode,
    pub alpha: f64,
    pub paneling: Paneling,
}

pub const GEN_FAMILIES: [&str; 5] = ["NACA", "CST (Kulfan)", "PARSEC", "Karman-Trefftz", "cambered plate"];

const NACA_HELP: &str = "4-digit 2412 \u{2022} 5-digit 23012, reflexed 23112, any design CL 43012 \u{2022} 4-digit modified 0012-64 \u{2022} 16-series 16-212 \u{2022} 6-series 63-206, 64(2)-415, 65-415 a=0.5 \u{2022} 6A-series 64A010";

/// The Create section's generator: one parameter set per family, and the
/// last generated preview (regenerated only when a parameter changes).
pub struct GenUi {
    pub family: usize,
    pub closed_te: bool,
    pub cst: Cst,
    pub fit_order: usize,
    pub fit: Option<Result<(String, CstFit), String>>,
    pub parsec: Parsec,
    pub kt: KarmanTrefftz,
    pub kt_alpha: f64,
    pub plate: Plate,
    pub show: bool,
    cache: Option<(Recipe, Result<Foil, String>)>,
    #[allow(clippy::type_complexity)]
    kt_exact: Option<((KarmanTrefftz, f64), Result<(f64, f64), String>)>,
}

impl Default for GenUi {
    fn default() -> Self {
        GenUi { family: 0, closed_te: false, cst: Cst::default(), fit_order: 8, fit: None, parsec: Parsec::default(), kt: KarmanTrefftz::default(), kt_alpha: 4.0, plate: Plate::default(), show: true, cache: None, kt_exact: None }
    }
}

impl GenUi {
    /// The recipe the editor currently describes (`naca` is the NACA text field).
    pub fn recipe(&self, naca: &str) -> Recipe {
        match self.family {
            1 => Recipe::Cst(self.cst.clone()),
            2 => Recipe::Parsec(self.parsec),
            3 => Recipe::KarmanTrefftz(self.kt),
            4 => Recipe::Plate(self.plate),
            _ => {
                let code = naca.trim();
                let closed = self.closed_te && !code.to_ascii_lowercase().contains("closed");
                Recipe::Naca { designation: if closed { format!("{code} closed TE") } else { code.to_string() } }
            }
        }
    }

    /// Put a foil's recipe into the editor, if it is valid (a saved project
    /// could hold, say, CST weight lists of different lengths).
    pub fn load(&mut self, r: &Recipe, naca: &mut String) -> Result<(), String> {
        r.validate().map_err(|e| format!("cannot edit this recipe: {e}"))?;
        match r {
            Recipe::Naca { designation } => {
                self.family = 0;
                let lower = designation.to_ascii_lowercase();
                self.closed_te = lower.ends_with("closed te");
                *naca = if self.closed_te { designation[..designation.len() - "closed TE".len()].trim().to_string() } else { designation.clone() };
            }
            Recipe::Cst(c) => {
                self.family = 1;
                self.cst = c.clone();
            }
            Recipe::Parsec(p) => {
                self.family = 2;
                self.parsec = *p;
            }
            Recipe::KarmanTrefftz(k) => {
                self.family = 3;
                self.kt = *k;
            }
            Recipe::Plate(p) => {
                self.family = 4;
                self.plate = *p;
            }
        }
        Ok(())
    }

    /// The generated foil for the current parameters (cached).
    pub fn preview(&mut self, naca: &str) -> Result<Foil, String> {
        let r = self.recipe(naca);
        if self.cache.as_ref().map(|c| &c.0) != Some(&r) {
            let name = match &r {
                Recipe::Naca { .. } => None,
                _ => Some(["NACA", "CST", "PARSEC", "Karman-Trefftz", "Plate"][self.family.min(4)]),
            };
            let out = Foil::from_recipe(&r, name).map_err(|e| e.to_string());
            self.cache = Some((r, out));
        }
        self.cache.as_ref().unwrap().1.clone()
    }

    /// The cached preview, if it is valid and shown.
    pub fn shown(&self) -> Option<&Foil> {
        self.cache.as_ref().filter(|_| self.show).and_then(|c| c.1.as_ref().ok())
    }
}

/// UI state for "Use points from 3D analysis" inside the optimiser.
#[derive(Clone, Debug, Default)]
pub struct From3dPicker {
    pub force_open: Option<bool>,
    pub polar: Option<(String, String)>,
    pub wing: usize,
    pub span_pos: Option<f64>,
    pub selected_points: BTreeSet<usize>,
}

/// Which 3D plane, polar and wing station an operating-point table came from.
#[derive(Clone, Debug, PartialEq)]
pub struct SectionOptimOrigin {
    pub plane: String,
    pub polar_name: String,
    pub polar_def: Option<foiley_aero3d::PlanePolarDef>,
    pub wing: usize,
    pub wing_name: String,
    pub span_pos: f64,
    pub foil: String,
    /// Resolved 2D analysis settings of `foil` in the source 3D polar (Mach,
    /// Ncrit, trips, wake controls) so the optimiser and comparison rerun keep
    /// identical transition settings.
    pub source_analysis: Option<AnalysisSettings>,
}

/// Frozen metadata captured when an optimiser job is submitted, keeping the
/// result, spar constraint, base foil name and 3D origin bound to that run.
#[derive(Clone, Debug)]
pub struct OptimRunMeta {
    pub base_foil: String,
    pub spar: Option<SparConstraint>,
    pub origin: Option<SectionOptimOrigin>,
    pub all_target_goals: bool,
}

impl OptimRunMeta {
    pub fn follow_foil_rename(&mut self, old: &str, new: &str) {
        if self.base_foil == old {
            self.base_foil = new.to_string();
        }
        if let Some(o) = &mut self.origin {
            if o.foil == old {
                o.foil = new.to_string();
            }
        }
    }

    pub fn follow_plane_rename(&mut self, old: &str, new: &str) {
        if let Some(o) = &mut self.origin {
            if o.plane == old {
                o.plane = new.to_string();
            }
        }
    }
}

type Apply3dRequest = ((String, String), usize, f64, BTreeSet<usize>);

/// Safe default spar minimum thickness (`0.5%` ..= `cur_t`) for any valid foil,
/// including thin sections below 4% thickness.
fn default_spar_min(cur_t: f64) -> f64 {
    if cur_t.is_finite() && cur_t > 0.005 {
        let stepped = ((cur_t * 200.0).floor() / 200.0) - 0.005;
        let floor = (cur_t * 0.85).max(0.005);
        stepped.max(floor).clamp(0.005, cur_t)
    } else {
        0.005
    }
}

pub struct FoilUi {
    pub visible: HashSet<(String, String)>,
    pub settings: AnalysisSettings,
    pub sweep_mode: usize,
    pub range: [[f64; 3]; 4],
    pub point_value: f64,
    pub point_is_alpha: bool,
    pub batch_re: [f64; 2],
    pub batch_count: usize,
    pub batch_mach: String,
    pub batch_ncrit: String,
    pub batch_foils: HashSet<String>,
    pub plots: [(usize, usize); 4],
    pub naca: String,
    pub flap: [f64; 3],
    pub te_gap: [f64; 2],
    pub le: [f64; 2],
    pub tc: [f64; 2],
    pub high: [f64; 2],
    pub repanel: Paneling,
    pub mix_with: String,
    pub mix_frac: f64,
    pub preview: Option<Foil>,
    pub new_name: String,
    pub bl_var: usize,
    pub bl_arc_length: bool,
    pub cp_inviscid: bool,
    pub show_failed: bool,
    pub inv_mode: InverseMode,
    pub inv_alpha: f64,
    pub qdist: Option<SpeedDist>,
    pub inv_target: Option<foiley_app::InverseTarget>,
    pub inv_upper: bool,
    pub inv_x: [f64; 2],
    pub inv_kind: usize,
    pub inv_val: [f64; 2],
    pub inv_iter: usize,
    /// What the speed distribution was computed from.
    pub inv_src: Option<InvKey>,
    /// Name and node hash of the foil the preview was made from.
    pub preview_for: Option<(String, u64)>,
    pub opt: OptimSettings,
    pub opt_multipoint: bool,
    pub opt_points_saved: Vec<OperatingPoint>,
    pub opt_force_open: Option<bool>,
    pub opt_scroll_to: bool,
    pub opt_sel_pareto: Option<usize>,
    pub opt_save_name: String,
    pub opt_from_3d: From3dPicker,
    pub opt_3d_origin: Option<SectionOptimOrigin>,
    pub opt_job: Option<(JobId, OptimRunMeta)>,
    pub opt_result: Option<(OptimResult, OptimRunMeta)>,
    pub gen: GenUi,
}

impl FoilUi {
    pub fn follow_foil_rename(&mut self, old: &str, new: &str) {
        if let Some(o) = &mut self.opt_3d_origin {
            if o.foil == old {
                o.foil = new.to_string();
            }
        }
        if let Some((_, m)) = &mut self.opt_job {
            m.follow_foil_rename(old, new);
        }
        if let Some((_, m)) = &mut self.opt_result {
            m.follow_foil_rename(old, new);
        }
    }

    pub fn follow_plane_rename(&mut self, old: &str, new: &str) {
        if let Some((pl, _)) = &mut self.opt_from_3d.polar {
            if pl == old {
                *pl = new.to_string();
            }
        }
        if let Some(o) = &mut self.opt_3d_origin {
            if o.plane == old {
                o.plane = new.to_string();
            }
        }
        if let Some((_, m)) = &mut self.opt_job {
            m.follow_plane_rename(old, new);
        }
        if let Some((_, m)) = &mut self.opt_result {
            m.follow_plane_rename(old, new);
        }
    }
}

impl Default for FoilUi {
    fn default() -> Self {
        let opt = OptimSettings {
            parameterization: Parameterization::Cst,
            cst_order: 4,
            cst_max_delta: 0.05,
            operating_points: OptimSettings::default_operating_points(),
            spar: None,
            population: 12,
            iterations: 25,
            ..OptimSettings::default()
        };
        FoilUi {
            visible: HashSet::new(),
            settings: AnalysisSettings::default(),
            sweep_mode: 0,
            range: [[-5.0, 15.0, 0.5], [0.0, 1.2, 0.1], [1e5, 1e6, 1e5], [-10.0, 20.0, 2.0]],
            point_value: 4.0,
            point_is_alpha: true,
            batch_re: [5e4, 1e6],
            batch_count: 6,
            batch_mach: "0".into(),
            batch_ncrit: "9".into(),
            batch_foils: HashSet::new(),
            plots: [(0, 1), (2, 1), (0, 5), (0, 8)],
            naca: "4412".into(),
            flap: [0.75, 0.5, 10.0],
            te_gap: [0.0, 0.8],
            le: [1.0, 0.1],
            tc: [12.0, 2.0],
            high: [0.3, 0.4],
            repanel: Paneling::default(),
            mix_with: String::new(),
            mix_frac: 0.5,
            preview: None,
            new_name: String::new(),
            bl_var: 0,
            bl_arc_length: false,
            cp_inviscid: true,
            show_failed: true,
            inv_mode: InverseMode::Mixed,
            inv_alpha: 2.0,
            qdist: None,
            inv_target: None,
            inv_upper: true,
            inv_x: [0.3, 0.7],
            inv_kind: 0,
            inv_val: [0.97, 0.02],
            inv_iter: 10,
            inv_src: None,
            preview_for: None,
            opt,
            opt_multipoint: true,
            opt_points_saved: Vec::new(),
            opt_force_open: None,
            opt_scroll_to: false,
            opt_sel_pareto: None,
            opt_save_name: String::new(),
            opt_from_3d: From3dPicker::default(),
            opt_3d_origin: None,
            opt_job: None,
            opt_result: None,
            gen: GenUi::default(),
        }
    }
}

pub const VARS: [&str; 13] = ["alpha (deg)", "CL", "CD", "CDp", "CDf", "Cm", "Xtr top", "Xtr bottom", "CL/CD", "CL^1.5/CD", "Re", "Cp min", "flap (deg)"];

pub fn var(p: &FoilPoint, i: usize) -> f64 {
    match i {
        0 => p.alpha,
        1 => p.cl,
        2 => p.cd,
        3 => p.cdp,
        4 => p.cdf,
        5 => p.cm,
        6 => p.xtr_top,
        7 => p.xtr_bot,
        8 => p.ld(),
        9 => {
            if p.cd > 0.0 {
                p.cl.max(0.0).powf(1.5) / p.cd
            } else {
                0.0
            }
        }
        10 => p.re,
        11 => p.cpmin,
        _ => p.flap,
    }
}

fn foil_lines(f: &Foil) -> Vec<[f64; 2]> {
    f.x.iter().zip(&f.y).map(|(x, y)| [*x, *y]).collect()
}

impl App {
    /// Show the distributions of a polar point (stored, or recomputed in the background).
    pub(crate) fn show_point(&mut self, foil: &str, identity: &str, point: FoilPoint) {
        if let Some(ds) = self.details.get(&(foil.to_string(), identity.to_string())) {
            if let Some(d) = ds.iter().find(|d| d.point == point) {
                self.point_detail = Some(d.clone());
                return;
            }
        }
        let Some(p) = self.project.foil_polars.iter().find(|p| p.key() == (foil.to_string(), identity.to_string())).cloned() else { return };
        let Some(mut f) = self.project.foil(foil).cloned() else { return };
        let mut st = p.settings.clone().unwrap_or_else(|| AnalysisSettings {
            re: p.re, mach: p.mach, ncrit: p.ncrit, ncrit_bot: p.ncrit_bot, xtr_top: p.xtr_top, xtr_bot: p.xtr_bot, viscous: p.viscous,
            ..Default::default()
        });
        // Recompute this operating point, including its exact Re/Mach and
        // deflected geometry, rather than the current editor's settings.
        let flap = if p.polar_type == 6 { point.flap } else { p.flap_deg };
        if flap != 0.0 {
            let hinge = if p.polar_type == 6 { st.flap_hinge } else { f.hinge.unwrap_or(st.flap_hinge) };
            match f.with_flap(hinge.0, hinge.1, flap) {
                Ok(deflected) => f = deflected,
                Err(e) => { self.notify(e.to_string(), true); return; }
            }
        }
        st.polar_type = PolarType::FixedSpeed;
        st.re = point.re;
        st.mach = point.mach;
        self.submit(format!("{foil} alpha = {:.2} ({})", point.alpha, p.display_name()), JobKind::FoilPoint { foil: f, settings: st, value: point.alpha, is_alpha: true }, Pending::FoilPoint);
    }

    /// Jump from 3D analysis to the 2D airfoil optimiser, pre-loading slow flight,
    /// cruise and fast glide from `(wing, span_pos)` on `polar_key`.
    pub(crate) fn open_section_optimiser(&mut self, polar_key: (String, String), wing: usize, span_pos: f64) {
        let Some(polar) = self.project.plane_polars.iter().find(|p| p.plane == polar_key.0 && p.name == polar_key.1).cloned() else {
            return;
        };
        let plane = self.project.planes.iter().find(|pl| pl.name == polar.plane);
        let stations = polar.wing_stations(plane, wing);
        let station = stations
            .iter()
            .min_by(|a, b| (a.span_pos - span_pos).abs().total_cmp(&(b.span_pos - span_pos).abs()))
            .cloned();
        let actual_y = station.as_ref().map(|s| s.span_pos).unwrap_or(span_pos);
        let regimes = polar.pick_flight_regimes(wing, actual_y);
        let selected: BTreeSet<usize> = regimes.iter().map(|r| r.point_index).collect();

        self.fui.opt_from_3d.polar = Some(polar_key.clone());
        self.fui.opt_from_3d.wing = wing;
        self.fui.opt_from_3d.span_pos = Some(actual_y);
        self.fui.opt_from_3d.selected_points = selected.clone();
        self.fui.opt_from_3d.force_open = Some(true);
        self.fui.opt_force_open = Some(true);
        self.fui.opt_scroll_to = true;
        self.module = crate::Module::FoilDesign;

        if selected.is_empty() {
            self.notify("selected 3D polar has no valid operating points at this station", true);
            return;
        }
        self.fui.opt_multipoint = true;
        self.apply_3d_station_points(&polar_key, wing, actual_y, &selected);
    }
}

#[cfg(test)]
mod polar_label_regressions {
    use super::*;
    use foiley_app::{JobManager, Project};
    use foiley_aero3d::analysis::{Method, PlaneOpp, PlanePolar, PlanePolarDef, PolarKind, StripResult};

    #[test]
    fn labels_show_exact_re_and_only_disambiguate_settings_collisions() {
        let a = AnalysisSettings { re: 300_000.0, ..Default::default() };
        let b = AnalysisSettings { re: 300_100.0, ..a.clone() };
        let c = AnalysisSettings { cm_ref: (0.5, 0.0), ..a.clone() };
        let polars: Vec<_> = [a, b, c].into_iter().map(|settings| FoilPolar {
            name: settings.polar_name(), foil: "NACA 0012".into(), re: settings.re, settings: Some(settings), ..Default::default()
        }).collect();
        let labels = polar_labels(&polars);
        assert!(labels[0].name.contains(" / "));
        assert!(!labels[1].name.contains(" / "));
        assert!(labels[2].name.contains(" / "));
        assert!(labels[0].name.contains("Re=300000"));
        assert!(labels[1].name.contains("Re=300100"));
        assert_ne!(labels[0].name, labels[2].name);
        assert_ne!(labels[0].key, labels[2].key);
    }

    #[test]
    fn section_optimiser_loads_3d_points_and_reruns_study_on_plane_copy() {
        let mut project = Project::starter();
        let plane = project.planes[0].clone();
        let make_opp = |alpha: f64, v: f64, cl: f64, cd: f64, local_cl: f64| PlaneOpp {
            alpha,
            velocity: v,
            cl,
            cd,
            strips: vec![
                StripResult { wing: 0, span_pos: 0.72, chord: 0.247, cl: local_cl, re: v * 0.247 / 1.5e-5, cdv: 0.009, alpha_eff: alpha, ..Default::default() },
            ],
            ..Default::default()
        };
        let polar = PlanePolar {
            name: "T2-Vlm2".into(),
            plane: plane.name.clone(),
            def: Some(PlanePolarDef { kind: PolarKind::FixedLift, method: Method::Vlm2, viscous: false, ..Default::default() }),
            points: vec![
                make_opp(0.0, 14.5, 0.16, 0.013, 0.18),
                make_opp(4.0, 8.2, 0.52, 0.019, 0.58),
                make_opp(8.0, 6.4, 0.88, 0.038, 0.96),
            ],
            ..Default::default()
        };
        project.add_plane_polar(polar);

        let mut app = App::from_project(project, JobManager::new(1), true);
        app.open_section_optimiser((plane.name.clone(), "T2-Vlm2".into()), 0, 0.72);

        assert_eq!(app.module, crate::Module::FoilDesign);
        assert_eq!(app.sel_foil.as_deref(), Some("NACA 2412"));
        assert!(app.fui.opt_multipoint);
        assert_eq!(app.fui.opt.operating_points.len(), 3);
        assert_eq!(app.fui.opt.operating_points[0].label, "Slow flight");
        assert_eq!(app.fui.opt.operating_points[0].goal, DragGoal::AtMostOriginal);
        assert_eq!(app.fui.opt.operating_points[1].label, "Cruise");
        assert_eq!(app.fui.opt.operating_points[1].goal, DragGoal::Minimise);
        assert_eq!(app.fui.opt.operating_points[2].label, "Fast glide");
        assert!(app.fui.opt.spar.is_some());
        assert!(app.fui.opt_3d_origin.is_some());

        // Saving and rerunning creates a new foil + plane copy without mutating the original plane
        let cand = Candidate {
            genes: vec![],
            foil: app.project.foil("NACA 2412").unwrap().clone(),
            cl: 0.58,
            cd: 0.008,
            cm: -0.05,
            cpmin: -1.1,
            objectives: vec![0.008],
            scores: vec![0.008],
            feasible: true,
            op_points: vec![],
            spar_thickness: Some(0.118),
            violation: 0.0,
        };
        let meta = OptimRunMeta {
            base_foil: "NACA 2412".into(),
            spar: app.fui.opt.spar,
            origin: app.fui.opt_3d_origin.clone(),
            all_target_goals: false,
        };
        app.save_and_rerun_3d_study(&cand, &meta);
        assert_eq!(app.module, crate::Module::PlaneAnalysis);
        assert!(app.project.foil("NACA 2412 opt").is_some());
        assert_eq!(app.project.planes.len(), 2);
        assert_eq!(app.project.planes[0].wings[0].sections[0].foil_right, "NACA 2412");
        assert_eq!(app.project.planes[1].wings[0].sections[0].foil_right, "NACA 2412 opt");
        assert!(app.pui.visible.contains(&(plane.name.clone(), "T2-Vlm2".into())));
        assert!(!app.pending.is_empty(), "a 3D rerun job should have been queued");
        app.jobs.cancel_all();
    }

    #[test]
    fn thin_foil_spar_default_and_stale_candidate_and_transition_settings() {
        // Thin foil (NACA 0003, ~3% t/c) must never panic when computing default spar min
        let thin = Foil::naca("0003").unwrap();
        let t = thin.thickness_at(0.30);
        assert!(t > 0.02 && t < 0.04);
        let d = default_spar_min(t);
        assert!(d >= 0.005 && d <= t, "default_spar_min({t}) = {d}");

        // Setup project with Ncrit=5 polar family AND Ncrit=9 polar family on NACA 2412
        let mut project = Project::starter();
        let mut fp9 = FoilPolar { foil: "NACA 2412".into(), name: "T1-Re200k-N9".into(), re: 2.0e5, ncrit: 9.0, viscous: true, polar_type: 1, ..Default::default() };
        fp9.points.push(FoilPoint { alpha: 0.0, cl: 0.2, cd: 0.01, ..Default::default() });
        fp9.points.push(FoilPoint { alpha: 4.0, cl: 0.6, cd: 0.012, ..Default::default() });
        let mut fp5 = FoilPolar { foil: "NACA 2412".into(), name: "T1-Re200k-N5".into(), re: 2.0e5, ncrit: 5.0, viscous: true, polar_type: 1, ..Default::default() };
        fp5.points.push(FoilPoint { alpha: 0.0, cl: 0.2, cd: 0.011, ..Default::default() });
        fp5.points.push(FoilPoint { alpha: 4.0, cl: 0.6, cd: 0.014, ..Default::default() });
        project.add_foil_polar(fp9);
        project.add_foil_polar(fp5);

        let plane = project.planes[0].clone();
        let make_opp = |alpha: f64, v: f64, cl: f64, cd: f64, local_cl: f64| PlaneOpp {
            alpha,
            velocity: v,
            cl,
            cd,
            strips: vec![
                StripResult { wing: 0, span_pos: 0.72, chord: 0.247, cl: local_cl, re: v * 0.247 / 1.5e-5, cdv: 0.009, alpha_eff: alpha, ..Default::default() },
                StripResult { wing: 1, span_pos: 0.15, chord: 0.11, cl: 0.05, re: v * 0.11 / 1.5e-5, cdv: 0.011, alpha_eff: alpha, ..Default::default() },
            ],
            ..Default::default()
        };
        let mut def = PlanePolarDef { kind: PolarKind::FixedLift, method: Method::Vlm2, viscous: true, ..Default::default() };
        def.family.ncrit = Some(5.0);
        let polar = PlanePolar {
            name: "T2-N5".into(),
            plane: plane.name.clone(),
            def: Some(def),
            points: vec![
                make_opp(0.0, 14.5, 0.16, 0.013, 0.18),
                make_opp(4.0, 8.2, 0.52, 0.019, 0.58),
                make_opp(8.0, 6.4, 0.88, 0.038, 0.96),
            ],
            ..Default::default()
        };
        project.add_plane_polar(polar);

        let mut app = App::from_project(project, JobManager::new(1), true);
        app.open_section_optimiser((plane.name.clone(), "T2-N5".into()), 0, 0.72);
        // Must pick Ncrit=5 from the resolved family, NOT Ncrit=9 from the first polar!
        assert!((app.fui.opt.analysis.ncrit - 5.0).abs() < 1e-9, "got ncrit {}", app.fui.opt.analysis.ncrit);
        assert_eq!(app.fui.opt_3d_origin.as_ref().unwrap().source_analysis.as_ref().unwrap().ncrit, 5.0);

        // Simulate a finished main-wing job stored in opt_job + opt_result, then switch to elevator (wing 1)
        let dummy_job = app.jobs.submit("dummy", JobKind::FoilPoint { foil: Foil::naca("2412").unwrap(), settings: AnalysisSettings::default(), value: 2.0, is_alpha: true });
        let main_meta = OptimRunMeta {
            base_foil: "NACA 2412".into(),
            spar: app.fui.opt.spar,
            origin: app.fui.opt_3d_origin.clone(),
            all_target_goals: false,
        };
        app.fui.opt_job = Some((dummy_job.id, main_meta.clone()));
        app.fui.opt_result = Some((OptimResult::default(), main_meta));
        let elev_pts: BTreeSet<usize> = [0, 1, 2].into_iter().collect();
        app.apply_3d_station_points(&(plane.name.clone(), "T2-N5".into()), 1, 0.15, &elev_pts);
        // Applying elevator points MUST detach the earlier main-wing job and result!
        assert!(app.fui.opt_job.is_none());
        assert!(app.fui.opt_result.is_none());
        assert!(app.live_optim().is_none());
        assert_eq!(app.sel_foil.as_deref(), Some("NACA 0009"));

        // Foil rename updates opt_3d_origin and validation rejects stale origin after foil removal
        app.rename_foil("NACA 0009", "Tail Foil");
        assert_eq!(app.fui.opt_3d_origin.as_ref().unwrap().foil, "Tail Foil");
        let origin_now = app.fui.opt_3d_origin.clone().unwrap();
        assert!(app.validate_rerun_origin(&origin_now, "Tail Foil").is_ok());
        // Removing all matching sections from the elevator makes rerun validation fail cleanly
        for sec in &mut app.project.planes[0].wings[1].sections {
            sec.foil_right = "NACA 2412".into();
            sec.foil_left = "NACA 2412".into();
        }
        assert!(app.validate_rerun_origin(&origin_now, "Tail Foil").is_err());
        app.jobs.cancel_all();
    }
}

