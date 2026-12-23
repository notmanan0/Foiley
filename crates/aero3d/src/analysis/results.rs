use super::types::{PlanePolarDef, PolarKind};
use crate::evaluator::WakeReport;
use crate::geom::Plane;
use crate::mesh::Mesh;
use crate::provenance::RenamedLabels;
use crate::stability::StabilityResult;
use foiley_core::Vec3;
use serde::{Deserialize, Serialize};
use std::collections::HashMap;

/// Raw loads per unit density from a potential solver.
#[derive(Clone, Debug, Default)]
pub struct RawLoads {
    pub panel_force: Vec<Vec3>,
    /// inviscid force without induced drag (near field), per unit density
    pub force: Vec3,
    pub moment: Vec3,
    pub strip_gamma: Vec<f64>,
    /// induced velocity at each strip (half the Trefftz value)
    pub strip_wi: Vec<Vec3>,
    pub strip_force: Vec<Vec3>,
    /// induced-drag force from the Trefftz plane, per unit density
    pub induced_force: Vec3,
    pub cp: Vec<f64>,
    pub mu: Vec<f64>,
    /// total force from the near field (integrated pressures, or
    /// Kutta-Joukowski on the bound vortices in the freestream for VLM), per
    /// unit density
    pub pressure_force: Vec3,
    /// near-field force with the induced velocities, so including induced
    /// drag, per unit density (`pressure_force` for the panel method)
    pub near_force: Vec3,
    /// total force from Kutta-Joukowski on the shed (wake) circulation, per unit density
    pub wake_force: Vec3,
}

impl RawLoads {
    /// `carry`: (start, end, circulation, half-Trefftz velocity) of the
    /// fuselage carry-throughs.
    #[allow(clippy::too_many_arguments)]
    pub fn from_parts(mesh: &Mesh, panel_force: Vec<Vec3>, force: Vec3, moment: Vec3, sg: Vec<f64>, tre: Vec<Vec3>, vinf: Vec3, carry: &[(Vec3, Vec3, f64, Vec3)]) -> RawLoads {
        let mut strip_force = vec![Vec3::ZERO; mesh.strips.len()];
        for (p, f) in mesh.panels.iter().zip(&panel_force) {
            if let Some(s) = p.strip {
                strip_force[s] += *f;
            }
        }
        let ind = trefftz_force(mesh, &sg, &tre, vinf.normalized(), carry);
        let v2 = vinf.norm2().max(1e-30);
        let cp = mesh.panels.iter().zip(&panel_force).map(|(p, f)| -f.dot(p.normal) / (0.5 * v2 * p.area.max(1e-30))).collect();
        let pressure_force = panel_force.iter().fold(Vec3::ZERO, |a, f| a + *f);
        let wake_force = mesh.strips.iter().zip(&sg).fold(Vec3::ZERO, |a, (s, g)| a + vinf.cross(s.te_b - s.te_a) * *g);
        RawLoads { panel_force, force, moment, strip_gamma: sg, strip_wi: tre, strip_force, induced_force: ind, cp, mu: vec![], pressure_force, near_force: pressure_force, wake_force }
    }
}

/// Induced-drag force from the half-Trefftz velocities `tre` at the strips and
/// the fuselage carry-throughs (start, end, circulation, velocity).
pub(crate) fn trefftz_force(mesh: &Mesh, sg: &[f64], tre: &[Vec3], wdir: Vec3, carry: &[(Vec3, Vec3, f64, Vec3)]) -> Vec3 {
    let mut ind = Vec3::ZERO;
    for (s, (g, w)) in mesh.strips.iter().zip(sg.iter().zip(tre)) {
        let f = w.cross(s.te_b - s.te_a) * *g;
        ind += wdir * f.dot(wdir);
    }
    // circulation carried across fuselages
    for &(a, b, g, w) in carry {
        let f = w.cross(b - a) * g;
        ind += wdir * f.dot(wdir);
    }
    ind
}

/// Results for one spanwise strip.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct StripResult {
    pub wing: usize,
    pub span_pos: f64,
    pub chord: f64,
    pub cl: f64,
    pub cdi: f64,
    pub cdv: f64,
    /// induced angle, degrees (negative = downwash)
    pub ai: f64,
    pub re: f64,
    pub xtr_top: f64,
    pub xtr_bot: f64,
    /// circulation, m^2/s
    pub gamma: f64,
    /// lift per unit span, N/m
    pub lift_per_span: f64,
    pub twist: f64,
    /// effective angle of attack seen by the section, degrees
    pub alpha_eff: f64,
    pub cm_c4: f64,
    /// bending moment at this station from the outboard loads, N.m
    pub bending: f64,
    /// viscous interpolation outside the 2D polar envelope (clamped)
    pub out_of_polar: bool,
    /// `foildb::Envelope` of the viscous interpolation, as a u8
    #[serde(default)]
    pub envelope: u8,
    /// deflected strip with no 2D polar family at its flap angle: its
    /// section data came from the nearest family's angle (F003)
    #[serde(default)]
    pub flap_clamped: bool,
}

/// One 3D operating point.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct PlaneOpp {
    pub alpha: f64,
    pub beta: f64,
    pub velocity: f64,
    pub ctrl: f64,
    /// T9 elevator deflection, degrees (+ down)
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub elevator_deg: Option<f64>,
    pub cl: f64,
    pub cd: f64,
    pub cdi: f64,
    pub cdv: f64,
    /// side-force coefficient; None when the method has no lateral model
    pub cy: Option<f64>,
    pub cm: f64,
    /// rolling moment coefficient about the wind axis that points aft (the sign
    /// of xflr5, opposite to `clb`); None when the method has no lateral model
    pub cr: Option<f64>,
    /// yawing moment coefficient about the axis that points up (the sign of
    /// xflr5, opposite to `cnb`); None when the method has no lateral model
    pub cn: Option<f64>,
    pub lift: f64,
    pub drag: f64,
    pub x_cp: f64,
    /// span efficiency (Oswald) CL^2 / (pi AR CDi)
    pub efficiency: f64,
    pub mass: f64,
    pub cog: Vec3,
    pub strips: Vec<StripResult>,
    /// panel pressure coefficients (or loading for VLM), may be empty
    pub cp: Vec<f32>,
    pub warnings: Vec<String>,
    pub stability: Option<StabilityResult>,
    /// why `stability` is missing when derivatives were asked for
    #[serde(default)]
    pub stability_error: Option<String>,
    /// root bending moment of the main wing, N.m
    pub root_bending: f64,
    /// relaxed wake lines (free-wake VLM), for display
    #[serde(default)]
    pub wake: Vec<Vec<[f32; 3]>>,
    /// T3/T9 glide balance: |resultant - weight| / weight at the reported speed
    #[serde(default)]
    pub balance_residual: Option<f64>,
    /// numerical diagnostics (when the definition asks for them)
    #[serde(default)]
    pub diagnostics: Option<PointDiagnostics>,
}

/// Numerical checks of one operating point (`PlanePolarDef.diagnostics`).
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct PointDiagnostics {
    /// min|u_ii| / max|u_ii| of the LU factors (a crude warning sign)
    #[serde(alias = "pivot_ratio")]
    pub diag_ratio: f64,
    /// Hager-Higham estimate of the 1-norm condition number
    pub cond1_estimate: Option<f64>,
    /// ||b - Ax||_inf / (||A||_inf ||x||_inf + ||b||_inf) on the checked rows
    /// (operator re-assembled in f64); None for a relaxed-wake solve, which
    /// re-factors per step and is not checked
    pub backward_error: Option<f64>,
    pub residual_inf: Option<f64>,
    /// rows checked (all of them for `Full`)
    pub rows_checked: usize,
    pub unknowns: usize,
    /// `Full`: iterative refinement kept for at least one unit solution
    pub refined: bool,
    /// near-field minus Trefftz-plane drag coefficient
    pub cd_near_minus_trefftz: f64,
    /// pressure (near-field) minus wake (Kutta-Joukowski on the shed
    /// circulation) lift coefficient
    pub cl_pressure_minus_wake: f64,
    /// relaxed-wake convergence; set on every relaxed-wake point, also with
    /// diagnostics off (the other fields are then zero)
    #[serde(default)]
    pub wake: Option<WakeReport>,
}

impl PlaneOpp {
    pub fn ld(&self) -> f64 {
        if self.cd.abs() > 1e-12 {
            self.cl / self.cd
        } else {
            0.0
        }
    }
    /// sink rate for a gliding point, m/s
    pub fn vz(&self) -> f64 {
        let g = (self.cd / self.cl.max(1e-12)).atan();
        self.velocity * g.sin()
    }
}

#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct PlanePolar {
    pub name: String,
    pub plane: String,
    /// Labels of the plane renamed since the run, under the names the
    /// manifest hashed (see [`PlanePolar::matches_plane_geometry`]).
    #[serde(default, skip_serializing_if = "RenamedLabels::is_empty")]
    pub renamed: RenamedLabels,
    pub def: Option<PlanePolarDef>,
    pub points: Vec<PlaneOpp>,
    pub failed: Vec<String>,
    /// reference dimensions used (area, span, chord)
    pub ref_dims: (f64, f64, f64),
    /// number of panels / unknowns
    pub unknowns: usize,
    /// provenance of the run (F016); None for polars from older versions
    #[serde(default)]
    pub manifest: Option<foiley_core::provenance::RunManifest>,
}

impl PlanePolar {
    /// Follow an edit of this polar's plane from `before` to `after`: the
    /// polar moves with a plane rename, and renamed labels are recorded so
    /// that they do not make the results look out of date.
    pub fn follow_plane_edit(&mut self, before: &Plane, after: &Plane) {
        self.plane.clone_from(&after.name);
        if self.manifest.is_some() {
            self.renamed.follow_plane_edit(before, after);
        }
    }

    /// A file name (without extension) for exports of this polar.
    pub fn export_stem(&self) -> String {
        foiley_core::safe_file_name(&format!("{}_{}", self.plane, self.name))
    }

    /// Move the polar to its plane's new name.
    pub fn rename_plane(&mut self, name: &str) {
        if self.manifest.is_some() {
            self.renamed.follow_plane_rename(&self.plane, name);
        }
        name.clone_into(&mut self.plane);
    }

    /// Follow foil renames (old name -> new name) made in every plane.
    pub fn follow_foil_renames(&mut self, renames: &HashMap<String, String>) {
        if self.manifest.is_some() {
            self.renamed.follow_foil_renames(renames);
        }
    }

    /// Whether `plane` has the geometry this polar ran on: its manifest's
    /// plane hash, with renamed labels put back first.
    pub fn matches_plane_geometry(&self, plane: &Plane) -> bool {
        let Some(manifest) = &self.manifest else { return false; };
        if self.plane != plane.name {
            return false;
        }
        let hash = if self.renamed.is_empty() {
            crate::provenance::plane_hash(plane)
        } else {
            match self.renamed.restore(plane) {
                Some(original) => crate::provenance::plane_hash(&original),
                None => return false,
            }
        };
        manifest.geometry_hash == hash
    }

    /// Hash of `mesh`, a mesh of this polar's plane, comparable with the
    /// manifest's mesh hash: renamed foils are hashed under their run-time names.
    pub fn mesh_hash(&self, mesh: &Mesh) -> foiley_core::hash::Hash32 {
        crate::provenance::mesh_hash_as(mesh, &self.renamed.foils)
    }

    /// Neutral point estimate x_NP = dX_cp*CL / dCL (first to last point).
    pub fn neutral_point(&self) -> Option<f64> {
        let a = self.points.first()?;
        let b = self.points.last()?;
        let d = b.cl - a.cl;
        if d.abs() < 1e-6 {
            return None;
        }
        Some((b.x_cp * b.cl - a.x_cp * a.cl) / d)
    }
    pub fn to_csv(&self) -> String {
        let trimmed = self.def.as_ref().is_some_and(|d| d.kind == PolarKind::TrimmedGlide);
        let mut s = String::from("alpha,beta,V,ctrl,CL,CD,CDi,CDv,CY,Cm,Cl_roll,Cn,L/D,Lift_N,Drag_N,Xcp,efficiency,Vz,root_bending");
        s.push_str(if trimmed { ",elevator_deg\n" } else { "\n" });
        for p in &self.points {
            s.push_str(&format!(
                "{:.3},{:.3},{:.4},{:.4},{:.6},{:.6},{:.6},{:.6},{},{:.6},{},{},{:.4},{:.4},{:.5},{:.5},{:.4},{:.5},{:.4}",
                p.alpha, p.beta, p.velocity, p.ctrl, p.cl, p.cd, p.cdi, p.cdv, opt6(p.cy), p.cm, opt6(p.cr), opt6(p.cn), p.ld(), p.lift, p.drag, p.x_cp, p.efficiency, p.vz(), p.root_bending
            ));
            if trimmed {
                s.push(',');
                s.push_str(&opt6(p.elevator_deg));
            }
            s.push('\n');
        }
        s
    }

    /// Minimum sink and best L/D among the successfully sampled T9 speeds.
    pub fn trimmed_glide_extrema(&self) -> Option<(&PlaneOpp, &PlaneOpp)> {
        let points = self.points.iter().filter(|o| o.elevator_deg.is_some());
        let sink = points.clone().min_by(|a, b| a.vz().total_cmp(&b.vz()))?;
        let glide = points.max_by(|a, b| a.ld().total_cmp(&b.ld()))?;
        Some((sink, glide))
    }

    /// Map a strip's `wing` index to the corresponding `(plane_wing_index, &Wing)` in `plane`.
    fn wing_for_strip<'a>(&self, plane: &'a Plane, strip_wing: usize) -> Option<(usize, &'a crate::geom::Wing)> {
        plane.wings.get(strip_wing).map(|w| (strip_wing, w))
    }

    /// Resolve a strip's `wing` index to the plane's `wings` index.
    pub fn wing_index_for_strip(&self, plane: &Plane, strip_wing: usize) -> Option<usize> {
        self.wing_for_strip(plane, strip_wing).map(|(idx, _)| idx)
    }

    /// Human-readable wing name for a strip's `wing` index.
    pub fn wing_name_for_strip(&self, plane: Option<&Plane>, strip_wing: usize) -> String {
        plane
            .and_then(|pl| self.wing_for_strip(pl, strip_wing))
            .map(|(_, w)| w.name.clone())
            .unwrap_or_else(|| format!("wing {strip_wing}"))
    }

    /// Distinct strip wing indices recorded across all of this polar's points.
    pub fn strip_wings(&self) -> Vec<usize> {
        let mut ws: Vec<usize> = self.points.iter().flat_map(|p| p.strips.iter().map(|s| s.wing)).collect();
        ws.sort_unstable();
        ws.dedup();
        ws
    }

    /// Spanwise stations recorded for `wing` (strip wing index), sorted by `span_pos`.
    pub fn wing_stations(&self, plane: Option<&Plane>, wing: usize) -> Vec<WingStation> {
        let Some(opp) = self.points.iter().find(|p| p.strips.iter().any(|s| s.wing == wing)) else {
            return Vec::new();
        };
        let resolved = plane.and_then(|pl| self.wing_for_strip(pl, wing));
        let wing_name = resolved.map(|(_, w)| w.name.clone()).unwrap_or_else(|| format!("wing {wing}"));
        let two_sided = resolved.is_none_or(|(_, w)| w.two_sided);
        let strip_positions: Vec<f64> = opp.strips.iter().filter(|s| s.wing == wing).map(|s| s.span_pos).collect();
        let (min_pos, max_pos) = if let Some((_, w)) = resolved {
            if w.two_sided {
                let semi = (0.5 * w.planform_span()).max(1e-9);
                (0.0, semi)
            } else {
                let y0 = w.sections.first().map(|s| s.y).unwrap_or(0.0);
                let y1 = w.sections.last().map(|s| s.y).unwrap_or(y0 + w.planform_span());
                let lo = y0.min(y1);
                let hi = y0.max(y1).max(lo + 1e-9);
                // strips of a left half have negative span positions
                if w.left_half {
                    (-lo, -hi)
                } else {
                    (lo, hi)
                }
            }
        } else {
            let lo = strip_positions.iter().copied().fold(f64::INFINITY, f64::min);
            let hi = strip_positions.iter().copied().fold(f64::NEG_INFINITY, f64::max);
            if lo < 0.0 && hi > 0.0 {
                (0.0, lo.abs().max(hi.abs()).max(1e-9))
            } else {
                (lo, hi.max(lo + 1e-9))
            }
        };
        let mut out: Vec<WingStation> = opp
            .strips
            .iter()
            .filter(|s| s.wing == wing)
            .map(|s| {
                let (foil, foil_blend) = match resolved.and_then(|(_, w)| w.foil_at(s.span_pos)) {
                    Some((a, b, _t)) if a == b => (Some(a.to_string()), None),
                    Some((a, b, t)) => {
                        let dom = if t < 0.5 { a } else { b };
                        (Some(dom.to_string()), Some((a.to_string(), b.to_string(), t)))
                    }
                    None => (None, None),
                };
                let span_frac = if two_sided {
                    (s.span_pos.abs() / max_pos.max(1e-9)).clamp(0.0, 1.0)
                } else {
                    ((s.span_pos - min_pos) / (max_pos - min_pos)).clamp(0.0, 1.0)
                };
                WingStation {
                    wing,
                    wing_name: wing_name.clone(),
                    span_pos: s.span_pos,
                    span_frac,
                    chord: s.chord,
                    foil,
                    foil_blend,
                }
            })
            .collect();
        out.sort_by(|a, b| a.span_pos.total_cmp(&b.span_pos));
        out
    }

    /// Strip on `wing` nearest to `span_pos` at `self.points[point_index]`.
    /// When `span_pos` is off-centreline (`|span_pos| > 1e-6`), strips on the
    /// same side of the centreline are preferred so a missing strip never
    /// silently matches the opposite wing half.
    pub fn strip_at(&self, point_index: usize, wing: usize, span_pos: f64) -> Option<&StripResult> {
        let opp = self.points.get(point_index)?;
        let on_wing = |s: &&StripResult| s.wing == wing && s.span_pos.is_finite();
        let best_same = if span_pos.abs() > 1e-6 {
            opp.strips
                .iter()
                .filter(|s| on_wing(s) && s.span_pos.signum() == span_pos.signum())
                .min_by(|a, b| (a.span_pos - span_pos).abs().total_cmp(&(b.span_pos - span_pos).abs()))
        } else {
            None
        };
        if best_same.is_some() {
            return best_same;
        }
        let best_any = opp
            .strips
            .iter()
            .filter(on_wing)
            .min_by(|a, b| (a.span_pos - span_pos).abs().total_cmp(&(b.span_pos - span_pos).abs()))?;
        if span_pos.abs() > 1e-6 && best_any.span_pos.signum() != span_pos.signum() && (best_any.span_pos - span_pos).abs() > 0.05 {
            return None;
        }
        Some(best_any)
    }

    /// Local section operating conditions at `(wing, span_pos)` for `self.points[point_index]`.
    pub fn station_point(&self, point_index: usize, wing: usize, span_pos: f64, label: impl Into<String>) -> Option<StationPoint> {
        let opp = self.points.get(point_index)?;
        let s = self.strip_at(point_index, wing, span_pos)?;
        Some(StationPoint {
            point_index,
            label: label.into(),
            alpha: opp.alpha,
            velocity: opp.velocity,
            plane_cl: opp.cl,
            plane_cd: opp.cd,
            plane_ld: opp.ld(),
            span_pos: s.span_pos,
            chord: s.chord,
            re: s.re,
            cl: s.cl,
            cdv: s.cdv,
            alpha_eff: s.alpha_eff,
            out_of_polar: s.out_of_polar,
            envelope: s.envelope,
            default_goal: foiley_foil2d::optim::DragGoal::Minimise,
        })
    }

    /// Automatically pick up to three representative flight regimes at `(wing, span_pos)`:
    /// * Speed-varying lift sweeps (T2 fixed lift, T3 glide): **Slow flight** (high CL / min sink,
    ///   `<= original` drag cap), **Cruise** (best L/D), **Fast glide** (low positive CL / high speed).
    /// * Fixed-alpha speed sweeps (T4): **Slow flight** (lowest speed, `<= original`), **Cruise**
    ///   (mid speed / best L/D), **Fast glide** (highest speed).
    /// * Fixed-speed sweeps (T1): **High CL** (`<= original`), **Best L/D**, **Low CL**.
    /// * Near-duplicate `(Re, local Cl)` points (e.g. T5 sideslip / T7 stability) are collapsed so
    ///   one operating point is never triple-weighted.
    pub fn pick_flight_regimes(&self, wing: usize, span_pos: f64) -> Vec<StationPoint> {
        use foiley_foil2d::optim::DragGoal;

        let raw: Vec<(usize, &PlaneOpp, &StripResult)> = self
            .points
            .iter()
            .enumerate()
            .filter_map(|(i, o)| {
                let s = self.strip_at(i, wing, span_pos)?;
                if s.re.is_finite()
                    && s.re > 1.0e3
                    && s.cl.is_finite()
                    && o.cl.is_finite()
                    && o.cd.is_finite()
                    && o.cd > 0.0
                    && o.velocity.is_finite()
                    && o.velocity > 0.0
                {
                    Some((i, o, s))
                } else {
                    None
                }
            })
            .collect();
        if raw.is_empty() {
            return Vec::new();
        }

        // Collapse near-duplicate (Re, local Cl) states (e.g. T5 sideslip or T7
        // stability sweeps), keeping the cleanest / highest-L/D representative.
        let mut valid: Vec<(usize, &PlaneOpp, &StripResult)> = Vec::with_capacity(raw.len());
        for cand in raw {
            let near = valid.iter_mut().find(|(_, _, es)| {
                let re_diff = (cand.2.re - es.re).abs() / cand.2.re.max(es.re).max(1.0);
                let cl_diff = (cand.2.cl - es.cl).abs();
                re_diff < 0.015 && cl_diff < 0.015
            });
            if let Some(slot) = near {
                let better = (cand.1.beta.abs() + 1e-6 < slot.1.beta.abs())
                    || ((cand.1.beta.abs() - slot.1.beta.abs()).abs() <= 1e-6 && cand.1.ld() > slot.1.ld());
                if better {
                    *slot = cand;
                }
            } else {
                valid.push(cand);
            }
        }

        let make = |idx: usize, label: &str, goal: DragGoal| -> Option<StationPoint> {
            let mut pt = self.station_point(idx, wing, span_pos, label)?;
            pt.default_goal = goal;
            Some(pt)
        };

        let kind = self.def.as_ref().map(|d| d.kind);
        let (v_min, v_max) = valid.iter().fold((f64::INFINITY, 0.0f64), |(lo, hi), (_, o, _)| (lo.min(o.velocity), hi.max(o.velocity)));
        let (cl_min, cl_max) = valid.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), (_, o, _)| (lo.min(o.cl), hi.max(o.cl)));
        let v_varies = (v_max - v_min) / v_max.max(1e-9) > 0.05;
        let speed_sweep = kind == Some(PolarKind::FixedAlpha) || (v_varies && (cl_max - cl_min) < 0.05);

        if speed_sweep {
            // Order by actual airspeed: slowest (lowest Re) -> mid -> fastest (highest Re).
            valid.sort_by(|a, b| a.1.velocity.total_cmp(&b.1.velocity));
            if valid.len() == 1 {
                return make(valid[0].0, "Cruise", DragGoal::Minimise).into_iter().collect();
            }
            if valid.len() == 2 {
                return [
                    make(valid[0].0, "Slow flight", DragGoal::AtMostOriginal),
                    make(valid[1].0, "Fast glide", DragGoal::Minimise),
                ]
                .into_iter()
                .flatten()
                .collect();
            }
            let slow_idx = valid[0].0;
            let fast_idx = valid.last().unwrap().0;
            let interior = &valid[1..valid.len() - 1];
            let mid_v = 0.5 * (valid[0].1.velocity + valid.last().unwrap().1.velocity);
            let cruise_idx = interior
                .iter()
                .min_by(|a, b| (a.1.velocity - mid_v).abs().total_cmp(&(b.1.velocity - mid_v).abs()))
                .map(|x| x.0)
                .unwrap_or(valid[valid.len() / 2].0);
            return [
                make(slow_idx, "Slow flight", DragGoal::AtMostOriginal),
                make(cruise_idx, "Cruise", DragGoal::Minimise),
                make(fast_idx, "Fast glide", DragGoal::Minimise),
            ]
            .into_iter()
            .flatten()
            .collect();
        }

        // Lift-varying sweep: keep positive-lift states whenever any exist.
        let pos: Vec<_> = valid.iter().copied().filter(|(_, o, s)| o.cl > 0.05 && s.cl > 0.05).collect();
        if !pos.is_empty() {
            valid = pos;
        }
        let (lbl_slow, lbl_cruise, lbl_fast) = if v_varies {
            ("Slow flight", "Cruise", "Fast glide")
        } else {
            ("High CL", "Best L/D", "Low CL")
        };

        // Sort by ascending whole-aircraft CL (fast/low-CL -> cruise -> slow/high-CL),
        // tie-breaking by descending velocity.
        valid.sort_by(|a, b| a.1.cl.total_cmp(&b.1.cl).then_with(|| b.1.velocity.total_cmp(&a.1.velocity)));
        if valid.len() == 1 {
            return make(valid[0].0, lbl_cruise, DragGoal::Minimise).into_iter().collect();
        }
        if valid.len() == 2 {
            return [
                make(valid[1].0, lbl_slow, DragGoal::AtMostOriginal),
                make(valid[0].0, lbl_cruise, DragGoal::Minimise),
            ]
            .into_iter()
            .flatten()
            .collect();
        }

        // Cruise: highest L/D among interior points so slow and fast stay distinct.
        let interior = &valid[1..valid.len() - 1];
        let cruise_pos = 1 + interior
            .iter()
            .enumerate()
            .max_by(|a, b| a.1.1.ld().total_cmp(&b.1.1.ld()))
            .map(|(k, _)| k)
            .unwrap_or(0);
        let cruise_idx = valid[cruise_pos].0;

        // Slow flight: above cruise CL, favour highest CL^1.5/CD (minimum sink)
        // within an attached-flow, in-envelope section CL (<= 1.25 when available).
        let slow_slice = &valid[cruise_pos + 1..];
        let attached_in_env: Vec<_> = slow_slice.iter().copied().filter(|(_, _, s)| s.cl <= 1.25 && !s.out_of_polar).collect();
        let attached: Vec<_> = slow_slice.iter().copied().filter(|(_, _, s)| s.cl <= 1.25).collect();
        let slow_pool = if !attached_in_env.is_empty() {
            &attached_in_env
        } else if !attached.is_empty() {
            &attached
        } else {
            slow_slice
        };
        let sink_score = |o: &PlaneOpp| o.cl.max(0.0).powf(1.5) / o.cd.max(1e-12);
        let slow_idx = slow_pool
            .iter()
            .max_by(|a, b| sink_score(a.1).total_cmp(&sink_score(b.1)))
            .map(|x| x.0)
            .unwrap_or(valid.last().unwrap().0);

        // Fast glide: below cruise CL, lowest positive CL >= 0.12 (preferring in-envelope),
        // or the lowest positive CL below cruise.
        let fast_slice = &valid[..cruise_pos];
        let fast_idx = fast_slice
            .iter()
            .find(|(_, o, s)| o.cl >= 0.12 && s.cl >= 0.08 && !s.out_of_polar)
            .or_else(|| fast_slice.iter().find(|(_, o, s)| o.cl >= 0.12 && s.cl >= 0.08))
            .or_else(|| fast_slice.first())
            .map(|x| x.0)
            .unwrap_or(valid[0].0);

        [
            make(slow_idx, lbl_slow, DragGoal::AtMostOriginal),
            make(cruise_idx, lbl_cruise, DragGoal::Minimise),
            make(fast_idx, lbl_fast, DragGoal::Minimise),
        ]
        .into_iter()
        .flatten()
        .collect()
    }
}

/// Summary of one spanwise wing station available in a 3D polar.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct WingStation {
    /// Strip wing index in `PlaneOpp::strips`.
    pub wing: usize,
    pub wing_name: String,
    /// Signed developed span position, m (negative = port, positive = starboard).
    pub span_pos: f64,
    /// Fraction of wing semi-span (`|span_pos| / (b/2)` for symmetric wings, or
    /// `(span_pos - root) / span` for one-sided surfaces), in 0..=1.
    pub span_frac: f64,
    pub chord: f64,
    /// Dominant foil name at this station (when a `Plane` was supplied).
    pub foil: Option<String>,
    /// If the station lies between two different foils: `(inner, outer, fraction)`.
    pub foil_blend: Option<(String, String, f64)>,
}

/// Local 2D operating point extracted from one 3D polar point at a wing station.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct StationPoint {
    /// Index into `PlanePolar::points`.
    pub point_index: usize,
    /// Regime or point label (e.g. "Slow flight", "Cruise", "Fast glide").
    pub label: String,
    pub alpha: f64,
    pub velocity: f64,
    pub plane_cl: f64,
    pub plane_cd: f64,
    pub plane_ld: f64,
    pub span_pos: f64,
    pub chord: f64,
    pub re: f64,
    pub cl: f64,
    pub cdv: f64,
    pub alpha_eff: f64,
    /// True if viscous lookup clamped or missed the 2D polar envelope.
    #[serde(default)]
    pub out_of_polar: bool,
    /// Raw [`foiley_aero3d::foildb::Envelope`] code recorded on the strip.
    #[serde(default)]
    pub envelope: u8,
    /// Default drag goal recommended for this regime (`AtMostOriginal` for slow/high-CL).
    #[serde(default)]
    pub default_goal: foiley_foil2d::optim::DragGoal,
}

impl StationPoint {
    /// Convert this 3D station point into an optimiser operating-point row,
    /// preserving the extracted Reynolds number without clamping.
    pub fn to_operating_point(&self, goal: foiley_foil2d::optim::DragGoal, weight: f64) -> foiley_foil2d::optim::OperatingPoint {
        foiley_foil2d::optim::OperatingPoint {
            label: self.label.clone(),
            enabled: true,
            re: self.re.round(),
            cl: (self.cl * 1000.0).round() / 1000.0,
            goal,
            weight,
        }
    }

    /// Convert using this regime's recommended [`Self::default_goal`] and weight 1.0.
    pub fn to_default_operating_point(&self) -> foiley_foil2d::optim::OperatingPoint {
        self.to_operating_point(self.default_goal, 1.0)
    }
}

/// A CSV field for an optional coefficient (empty when absent).
fn opt6(v: Option<f64>) -> String {
    v.map(|v| format!("{v:.6}")).unwrap_or_default()
}

