//! AVL 3.52 linear-algebraic multi-RHS solver, bound-midpoint induced velocity,
//! Trefftz-plane far-field drag, hinge moments (`HM`), and shear/bending/torsion (`VM`).

use crate::avl::lattice::AvlLattice;
use crate::avl::model::SymFlag;
use crate::vlm::pg_horseshoe;
use foiley_core::linalg::{DenseMatrix, Lu};
use foiley_core::{Progress, Vec3};
use rayon::prelude::*;
use serde::{Deserialize, Serialize};
use std::f64::consts::PI;

/// Pre-factored AVL aerodynamic influence system.
///
/// One LU factorisation gives the unit solutions of the six flow and rate
/// components, alone and with every control or design variable set to one,
/// together with the velocities they induce at the bound midpoints, which the
/// Kutta-Joukowski forces and moments need (AVL's `Cnp` and `Cnr`).
///
/// The columns come in groups of six, `[u, v, w, p, q, r]` (about `ref_xyz`):
/// the flow itself, then the change per unit of each control and of each
/// design variable, which turn the panel normals in that flow.
pub struct AvlSystem {
    pub lat: AvlLattice,
    /// Factored AIC matrix kept for discrete adjoints (`Lu::solve_transpose`) & custom RHS
    pub lu: Lu,
    /// Vortex circulations of each column
    pub unit: Vec<Vec<f64>>,
    /// Velocity at every bound midpoint of each column; slender bodies included
    unit_velocity: Vec<Vec<Vec3>>,
}

/// Complete aerodynamic solution at one operating state `(alpha, beta, p, q, r, d, g)`.
#[derive(Clone, Debug, Default, Serialize, Deserialize)]
pub struct AvlSolution {
    pub alpha_deg: f64,
    pub beta_deg: f64,
    pub pb2v: f64,
    pub qc2v: f64,
    pub rb2v: f64,
    pub mach: f64,
    pub controls: Vec<(String, f64)>,
    pub designs: Vec<(String, f64)>,
    /// Total wind/stability-axis force coefficients
    pub cl: f64,
    pub cy: f64,
    pub cd: f64,
    pub cdi: f64,
    pub cdv: f64,
    /// Body-axis force coefficients (`CX, CY, CZ`)
    pub cx: f64,
    pub cz: f64,
    /// Stability-axis moment coefficients (`Cl_roll, Cm_pitch, Cn_yaw`)
    pub cl_mom: f64,
    pub cm_mom: f64,
    pub cn_mom: f64,
    /// Body-axis moment coefficients (`Cl_b, Cm_b, Cn_b`)
    pub cl_body: f64,
    pub cm_body: f64,
    pub cn_body: f64,
    /// Far-field Trefftz-plane coefficients (`FT`)
    pub cl_ff: f64,
    pub cy_ff: f64,
    pub cd_ff: f64,
    pub oswald_e: f64,
    /// Per-surface force breakdown (`FN`)
    pub surfaces: Vec<SurfaceForces>,
    /// Per-strip force & structural load breakdown (`FS`, `VM`)
    pub strips: Vec<StripForces>,
    /// Per-element vortex loads (`FE`)
    pub elements: Vec<ElementForces>,
    /// Per-body slender-body forces (`FB`)
    pub bodies: Vec<BodyForces>,
    /// Per-control hinge moment coefficients (`HM`)
    pub hinge_moments: Vec<HingeMoment>,
    /// Raw vortex circulations (at unit speed `V = 1`)
    pub gamma: Vec<f64>,
}

#[derive(Clone, Debug, Default, Serialize, Deserialize)]
pub struct SurfaceForces {
    pub name: String,
    pub area: f64,
    pub cl: f64,
    pub cd: f64,
    pub cy: f64,
    pub cm: f64,
    pub cl_mom: f64,
    pub cn_mom: f64,
}

#[derive(Clone, Debug, Default, Serialize, Deserialize)]
pub struct StripForces {
    pub surface: usize,
    pub y: f64,
    pub z: f64,
    pub chord: f64,
    pub area: f64,
    pub c_cl: f64,
    pub cl: f64,
    pub cd: f64,
    pub cdv: f64,
    pub cm_c4: f64,
    pub ai_deg: f64,
    pub gamma: f64,
    /// Spanwise structural loads (normalized by `q * Sref` or `q * Sref * Bref`, matching AVL `VM`)
    pub shear_z: f64,
    pub bend_x: f64,
    pub torsion_y: f64,
}

#[derive(Clone, Debug, Default, Serialize, Deserialize)]
pub struct ElementForces {
    pub x: f64,
    pub y: f64,
    pub z: f64,
    pub dx: f64,
    pub slope: f64,
    pub dcp: f64,
    pub gamma: f64,
}

#[derive(Clone, Debug, Default, Serialize, Deserialize)]
pub struct BodyForces {
    pub name: String,
    pub length: f64,
    pub volume: f64,
    pub cl: f64,
    pub cy: f64,
    pub cd: f64,
    pub cm: f64,
    pub cn: f64,
}

#[derive(Clone, Debug, Default, Serialize, Deserialize)]
pub struct HingeMoment {
    pub name: String,
    /// AVL hinge moment coefficient `Chinge = M_hinge / (q * Sref * Cref)`
    pub c_hinge: f64,
}

/// Operating state input to `AvlSystem::evaluate`.
#[derive(Clone, Debug, Default)]
pub struct AvlState {
    pub alpha_deg: f64,
    pub beta_deg: f64,
    pub pb2v: f64,
    pub qc2v: f64,
    pub rb2v: f64,
    /// Control deflections in degrees, aligned with `lat.control_names`
    pub controls: Vec<f64>,
    /// Design variable values, aligned with `lat.design_names`
    pub designs: Vec<f64>,
}

impl AvlSystem {
    /// Assemble and factor the influence matrix and solve for all unit solutions.
    pub fn build(lat: AvlLattice, prog: &Progress) -> Result<Self, String> {
        let n = lat.vortices.len();
        let nc = lat.control_names.len();
        let nd = lat.design_names.len();

        let core = |j: usize, i: usize| {
            let vj = &lat.vortices[j];
            if vj.component == lat.vortices[i].component { lat.rc_base } else { lat.rc_base.max(vj.core_cross) }
        };

        // A surface without a wake cannot shed circulation: the last panel of
        // each of its strips has "the strip's circulations add up to zero" in
        // place of the condition at its control point
        let mut closes: Vec<Option<std::ops::Range<usize>>> = vec![None; n];
        for s in lat.strips.iter().filter(|s| s.no_wake && !s.vortices.is_empty()) {
            closes[s.vortices.end - 1] = Some(s.vortices.clone());
        }

        prog.stage(format!("AVL: building {n} x {n} influence matrix"));
        let mut a = DenseMatrix::zeros(n, n);
        a.fill_columns_par(|j, col| {
            for (i, c) in col.iter_mut().enumerate() {
                let vi = &lat.vortices[i];
                *c = match &closes[i] {
                    // divided by a length, like the influence of a vortex
                    Some(strip) => if strip.contains(&j) { 1.0 / vi.dx.max(1e-12) } else { 0.0 },
                    None => lat.horseshoe_velocity(j, vi.ctrl, core(j, i)).dot(vi.normal),
                };
            }
        });

        prog.stage(format!("AVL: factorising {n} x {n} AIC"));
        let lu = Lu::factor_with(a, prog).map_err(|e| e.to_string())?;

        // Build all RHS columns simultaneously
        let nrhs = 6 * (1 + nc + nd);
        let mut rhs = DenseMatrix::zeros(n, nrhs);
        let e = [Vec3::X, Vec3::Y, Vec3::Z];
        for (i, v) in lat.vortices.iter().enumerate() {
            if closes[i].is_some() {
                continue;
            }
            let r = v.ctrl - lat.ref_xyz;
            for (k, &ek) in e.iter().enumerate() {
                // Unit translation (u, v, w) and rotation (p, q, r about ref_xyz;
                // AVL: V_rel = V_inf - omega x r), each with the flow around the bodies
                let (free, turning) = if v.no_albe { (Vec3::ZERO, Vec3::ZERO) } else { (ek, -ek.cross(r)) };
                let onset = [
                    (k, free + lat.body_velocity(v.ctrl, ek, Vec3::ZERO)),
                    (3 + k, turning + lat.body_velocity(v.ctrl, Vec3::ZERO, ek)),
                ];
                for (col, flow) in onset {
                    rhs.set(i, col, -flow.dot(v.normal));
                    // 1 deg of a control and one unit of a design variable turn the normal
                    for vc in &v.ctrl_derivs {
                        rhs.add(i, 6 * (1 + vc.ctrl_idx) + col, -flow.dot(vc.d_normal_per_deg));
                    }
                    for &(di, dn) in &v.design_derivs {
                        rhs.add(i, 6 * (1 + nc + di) + col, -flow.dot(dn));
                    }
                }
            }
        }

        prog.stage("AVL: solving unit flow, control and design solutions");
        lu.solve_many(&mut rhs);

        let unit: Vec<Vec<f64>> = (0..nrhs).map(|k| rhs.col(k).to_vec()).collect();

        let by_target: Vec<Vec<Vec3>> = (0..n)
            .into_par_iter()
            .map(|i| {
                let mid = lat.vortices[i].vmid;
                let mut v = vec![Vec3::ZERO; nrhs];
                for j in 0..n {
                    let mut one = lat.horseshoe_velocity(j, mid, core(j, i));
                    if i == j {
                        // singular at its own midpoint; its wake and images stay
                        let vj = &lat.vortices[j];
                        one -= pg_horseshoe(mid, vj.va, vj.vb, core(j, j), lat.beta_pg, false);
                    }
                    for (k, vk) in v.iter_mut().enumerate() {
                        *vk += one * rhs.at(j, k);
                    }
                }
                for (k, &ek) in e.iter().enumerate() {
                    v[k] += lat.body_velocity(mid, ek, Vec3::ZERO);
                    v[3 + k] += lat.body_velocity(mid, Vec3::ZERO, ek);
                }
                v
            })
            .collect();
        let unit_velocity = (0..nrhs).map(|k| by_target.iter().map(|v| v[k]).collect()).collect();

        Ok(AvlSystem { lat, lu, unit, unit_velocity })
    }

    /// Freestream unit vector and angular rate vector (at unit airspeed `V = 1`)
    /// in AVL stability/body coordinates: `X` aft, `Y` right, `Z` up.
    pub fn flow_vectors(&self, st: &AvlState) -> (Vec3, Vec3) {
        let a = st.alpha_deg * PI / 180.0;
        let b = st.beta_deg * PI / 180.0;
        let vinf = Vec3::new(a.cos() * b.cos(), -b.sin(), a.sin() * b.cos());
        // AVL normalized rates: pb/(2V), qc/(2V), rb/(2V) -> omega at V=1
        // Note AVL stability-axis sign: roll +p right-wing-down (+X body), pitch +q nose-up (+Y), yaw +r nose-right (-Z in X-aft/Z-up)
        let p = 2.0 * st.pb2v / self.lat.bref.max(1e-12);
        let q = 2.0 * st.qc2v / self.lat.cref.max(1e-12);
        let r = 2.0 * st.rb2v / self.lat.bref.max(1e-12);
        // Convert stability-axis rates (p_s, q_s, r_s) to geometry/body axes (X aft, Y right, Z up):
        // x_body_fwd = -X, z_body_down = -Z => omega_geom = (-p_b, q_b, -r_b)
        let p_b = p * a.cos() - r * a.sin();
        let r_b = p * a.sin() + r * a.cos();
        let omega = Vec3::new(-p_b, q, -r_b);
        (vinf, omega)
    }

    /// The factor of every column of `unit` at the state `st`.
    fn column_factors(&self, st: &AvlState) -> Vec<f64> {
        let (vinf, omega) = self.flow_vectors(st);
        let flow = [vinf.x, vinf.y, vinf.z, omega.x, omega.y, omega.z];
        let setting = |v: &[f64], count: usize| (0..count).map(|k| v.get(k).copied().unwrap_or(0.0)).collect::<Vec<f64>>();
        std::iter::once(1.0)
            .chain(setting(&st.controls, self.lat.control_names.len()))
            .chain(setting(&st.designs, self.lat.design_names.len()))
            .flat_map(|s| flow.map(|f| s * f))
            .collect()
    }

    /// Superpose vortex circulations `gamma` at unit speed `V = 1`.
    pub fn solve_gamma(&self, st: &AvlState) -> Vec<f64> {
        let mut g = vec![0.0; self.lat.vortices.len()];
        for (c, unit) in self.column_factors(st).into_iter().zip(&self.unit) {
            if c != 0.0 {
                for (gi, u) in g.iter_mut().zip(unit) {
                    *gi += c * u;
                }
            }
        }
        g
    }

    /// Evaluate full AVL 3.52 forces, moments, Trefftz plane, hinge moments, and
    /// shear/bending/torsion distributions at operating state `st`.
    pub fn evaluate(&self, st: &AvlState) -> AvlSolution {
        let lat = &self.lat;
        let n = lat.vortices.len();
        let (vinf, omega) = self.flow_vectors(st);
        let gamma = self.solve_gamma(st);

        // velocity induced at the bound midpoints
        let mut induced = vec![Vec3::ZERO; n];
        for (c, unit) in self.column_factors(st).into_iter().zip(&self.unit_velocity) {
            if c != 0.0 {
                for (v, u) in induced.iter_mut().zip(unit) {
                    *v += *u * c;
                }
            }
        }

        // Stability / wind axes: wd along freestream, ws right, wn lift (up)
        let a = st.alpha_deg * PI / 180.0;
        let wd = vinf.normalized();
        let wn = Vec3::new(-a.sin(), 0.0, a.cos());
        // AVL's drag and side force stay in the plane of symmetry and normal to
        // it in a sideslip
        let sd = Vec3::new(a.cos(), 0.0, a.sin());
        let ws = Vec3::Y;
        let q_dyn = 0.5; // unit rho = 1, unit V = 1
        let qs = q_dyn * lat.sref.max(1e-12);
        let qsc = qs * lat.cref.max(1e-12);
        let qsb = qs * lat.bref.max(1e-12);

        // Element Kutta-Joukowski forces (induced and slender-body velocities included)
        let mut elem_forces = Vec::with_capacity(n);
        let mut elem_fvec = Vec::with_capacity(n);
        let mut f_tot = Vec3::ZERO;
        let mut m_tot = Vec3::ZERO;
        let (mut f_body, mut m_body) = (Vec3::ZERO, Vec3::ZERO);
        let mut surf_f = vec![Vec3::ZERO; lat.surface_names.len()];
        let mut surf_m = vec![Vec3::ZERO; lat.surface_names.len()];
        let mut surf_area = vec![0.0f64; lat.surface_names.len()];
        let mut hm_acc = vec![0.0f64; lat.control_names.len()];

        for (i, v) in lat.vortices.iter().enumerate() {
            let v_tot = vinf - omega.cross(v.vmid - lat.ref_xyz) + induced[i];
            let dl = v.vb - v.va;
            // Kutta-Joukowski force per unit density: F = Gamma * (V_tot x dl)
            // Note: in our orientation dl runs left->right (+Y), V_tot runs +X, so V_tot x dl points +Z (lift)
            let f = v_tot.cross(dl) * gamma[i];
            let r = v.vmid - lat.ref_xyz;
            let m = r.cross(f);
            let dcp = f.dot(v.normal) / (q_dyn * v.area.max(1e-30));

            elem_fvec.push(f);
            elem_forces.push(ElementForces {
                x: v.vmid.x,
                y: v.vmid.y,
                z: v.vmid.z,
                dx: v.dx,
                slope: v.normal.x,
                dcp,
                gamma: gamma[i],
            });
            surf_area[v.surface] += v.area;
            surf_f[v.surface] += f;
            surf_m[v.surface] += m;
            if !v.no_load {
                f_tot += f;
                m_tot += m;
            }
            // Hinge moment integration (`HM`)
            for vc in &v.ctrl_derivs {
                let rh = v.vmid - vc.hinge_pt;
                let mh = rh.cross(f).dot(vc.hinge_axis) * vc.share;
                hm_acc[vc.ctrl_idx] += mh;
            }
        }

        // Slender-body forces & moments (`FB`) via Munk slender-body crossflow theory
        let mut body_forces = Vec::with_capacity(lat.body_names.len());
        let mut bf_sum = vec![Vec3::ZERO; lat.body_names.len()];
        let mut bm_sum = vec![Vec3::ZERO; lat.body_names.len()];
        let mut blen = vec![0.0f64; lat.body_names.len()];
        let mut bvol = vec![0.0f64; lat.body_names.len()];
        for seg in &lat.body_segs {
            let vloc = vinf - omega.cross(seg.mid - lat.ref_xyz);
            // Munk crossflow force per segment: dF_perp = V_x * dA/dx * V_perp * dx
            let fy = vloc.x * seg.darea_dx * vloc.y * seg.length;
            let fz = vloc.x * seg.darea_dx * vloc.z * seg.length;
            let fb = Vec3::new(0.0, fy, fz);
            let mb = (seg.mid - lat.ref_xyz).cross(fb);
            bf_sum[seg.body] += fb;
            bm_sum[seg.body] += mb;
            blen[seg.body] += seg.length;
            bvol[seg.body] += seg.area_mid * seg.length;
            f_body += fb;
            m_body += mb;
        }
        for (bi, name) in lat.body_names.iter().enumerate() {
            let f = bf_sum[bi];
            let m = bm_sum[bi];
            body_forces.push(BodyForces {
                name: name.clone(),
                length: blen[bi],
                volume: bvol[bi],
                cl: f.dot(wn) / qs,
                cy: f.dot(ws) / qs,
                cd: f.dot(sd) / qs,
                cm: m.y / qsc,
                cn: -m.z / qsb,
            });
        }

        // Far-field Trefftz plane (`FT`)
        let n_strips = lat.strips.len();
        let mut strip_g = vec![0.0f64; n_strips];
        for (si, s) in lat.strips.iter().enumerate() {
            strip_g[si] = s.vortices.clone().map(|j| gamma[j]).sum();
        }
        // The wakes run along x, so the Trefftz plane is a y-z plane.  Velocity
        // `(vy, vz)` at the middle of strip `i` from every wake and its images,
        // half of that far downstream.
        let trefftz_velocity = |i: usize| -> (f64, f64) {
            let target = &lat.strips[i];
            let mid = target.te;
            let mut images = vec![(1.0, false, false)];
            if lat.iysym != SymFlag::None {
                images.push((-lat.iysym.sign(), true, false));
            }
            if lat.izsym != SymFlag::None {
                images.push((-lat.izsym.sign(), false, true));
            }
            if lat.iysym != SymFlag::None && lat.izsym != SymFlag::None {
                images.push((lat.iysym.sign() * lat.izsym.sign(), true, true));
            }
            let (mut vy, mut vz) = (0.0, 0.0);
            for (s, &g) in lat.strips.iter().zip(&strip_g) {
                if s.no_wake || g == 0.0 {
                    continue;
                }
                let own = &lat.vortices[s.vortices.start];
                for &(sign, in_y, in_z) in &images {
                    // the core applies between components, as in the lattice
                    let core = if s.component == target.component { 0.0 } else { own.core_cross };
                    for (at, end) in [(s.te_b, 1.0), (s.te_a, -1.0)] {
                        let y = mid.y - if in_y { -at.y } else { at.y };
                        let z = mid.z - if in_z { 2.0 * lat.zsym - at.z } else { at.z };
                        let r2 = (y * y + z * z).hypot(core * core);
                        if r2 > 1e-16 {
                            let k = end * sign * g / (4.0 * PI * r2);
                            vy -= k * z;
                            vz += k * y;
                        }
                    }
                }
            }
            (vy, vz)
        };

        let mut f_ff_lift = 0.0;
        let mut f_ff_side = 0.0;
        let mut f_ff_drag = 0.0;
        let mut cdv_strips = 0.0;
        let mut strips_out = Vec::with_capacity(n_strips);

        for (si, s) in lat.strips.iter().enumerate() {
            let mut sf = Vec3::ZERO;
            let mut sm_c4 = Vec3::ZERO;
            for j in s.vortices.clone() {
                sf += elem_fvec[j];
                sm_c4 += (lat.vortices[j].vmid - s.c4).cross(elem_fvec[j]);
            }
            let q_strip = q_dyn * s.area.max(1e-30);
            // lift is normal to the stream and to the strip's own span
            let along = Vec3::new(0.0, s.normal.z, -s.normal.y);
            let cl_s = sf.dot(wd.cross(along).normalized()) / q_strip;
            let cd_s = sf.dot(sd) / q_strip;
            let cm_c4 = sm_c4.y / (q_strip * s.chord.max(1e-12));
            // section drag acts along the local stream at the quarter chord
            let arm = s.c4 - lat.ref_xyz;
            let local = vinf - omega.cross(arm);
            let drag = local * (local.norm() * s.cdcl.map_or(0.0, |p| p.eval(cl_s)));
            let cdv_s = drag.dot(wd);
            let (f_visc, m_visc) = (drag * q_strip, arm.cross(drag * q_strip));
            surf_f[s.surface] += f_visc;
            surf_m[s.surface] += m_visc;
            if !s.no_load {
                cdv_strips += cdv_s * s.area / lat.sref.max(1e-12);
                f_tot += f_visc;
                m_tot += m_visc;
            }
            let (wy, wz) = if s.no_wake { (0.0, 0.0) } else { trefftz_velocity(si) };
            let (dy, dz) = (s.te_b.y - s.te_a.y, s.te_b.z - s.te_a.z);
            if !s.no_wake && !s.no_load {
                f_ff_lift += strip_g[si] * dy;
                f_ff_side -= strip_g[si] * dz;
                f_ff_drag += strip_g[si] * (wy * dz - wz * dy);
            }
            let ai_deg = ((wy * dz - wz * dy) / dy.hypot(dz).max(1e-12)).atan().to_degrees();
            strips_out.push(StripForces {
                surface: s.surface,
                y: s.c4.y,
                z: s.c4.z,
                chord: s.chord,
                area: s.area,
                c_cl: s.chord * cl_s,
                cl: cl_s,
                cd: cd_s + cdv_s,
                cdv: cdv_s,
                cm_c4,
                ai_deg,
                gamma: strip_g[si],
                shear_z: 0.0,
                bend_x: 0.0,
                torsion_y: 0.0,
            });
        }

        // O(N) tip-to-root structural load integration (`VM`: shear, bending, torsion) per surface
        for surf_idx in 0..lat.surface_names.len() {
            let mut idxs: Vec<usize> = (0..n_strips).filter(|&i| lat.strips[i].surface == surf_idx).collect();
            if idxs.is_empty() {
                continue;
            }
            // Sort by |y| descending (or |z| for vertical fins) -> tip to root
            let y_span = idxs.iter().map(|&i| strips_out[i].y).fold(f64::MIN, f64::max)
                - idxs.iter().map(|&i| strips_out[i].y).fold(f64::MAX, f64::min);
            let z_span = idxs.iter().map(|&i| strips_out[i].z).fold(f64::MIN, f64::max)
                - idxs.iter().map(|&i| strips_out[i].z).fold(f64::MAX, f64::min);
            let use_y = y_span >= z_span;
            idxs.sort_by(|&a, &b| {
                let pa = if use_y { strips_out[a].y.abs() } else { strips_out[a].z.abs() };
                let pb = if use_y { strips_out[b].y.abs() } else { strips_out[b].z.abs() };
                pb.total_cmp(&pa)
            });
            let mut cum_v = 0.0;
            let mut cum_m = 0.0;
            let mut cum_t = 0.0;
            let mut prev_pos = if use_y { strips_out[idxs[0]].y.abs() } else { strips_out[idxs[0]].z.abs() };
            for &i in &idxs {
                let pos = if use_y { strips_out[i].y.abs() } else { strips_out[i].z.abs() };
                let ds = (prev_pos - pos).abs();
                cum_m += cum_v * ds;
                let df = strips_out[i].cl * strips_out[i].area / lat.sref.max(1e-12);
                let dt = strips_out[i].cm_c4 * strips_out[i].area * strips_out[i].chord / (lat.sref * lat.cref).max(1e-12);
                cum_v += df;
                cum_t += dt;
                strips_out[i].shear_z = cum_v;
                strips_out[i].bend_x = cum_m / lat.bref.max(1e-12);
                strips_out[i].torsion_y = cum_t;
                prev_pos = pos;
            }
        }

        // A symmetric half model stands for both halves of the lifting surfaces:
        // the image doubles x, z and pitch and cancels y, roll and yaw.  Bodies
        // lie on the symmetry plane and are already whole.
        let mirrored = lat.iysym == SymFlag::Symmetric;
        let sym_mult = if mirrored { 2.0 } else { 1.0 };
        if mirrored {
            f_tot = Vec3::new(2.0 * f_tot.x, 0.0, 2.0 * f_tot.z);
            m_tot = Vec3::new(0.0, 2.0 * m_tot.y, 0.0);
            f_ff_side = 0.0;
        }
        f_tot += f_body;
        let cd = f_tot.dot(sd) / qs + lat.cdp;
        f_tot += vinf * (lat.cdp * qs);
        m_tot += m_body;
        let cl = f_tot.dot(wn) / qs;
        let cy = f_tot.dot(ws) / qs;
        let cl_ff = sym_mult * f_ff_lift / qs;
        let cy_ff = f_ff_side / qs;
        let cd_ff = (sym_mult * f_ff_drag / qs).max(0.0);
        let ar = lat.bref * lat.bref / lat.sref.max(1e-12);
        let oswald_e = if cd_ff > 1e-12 { (cl_ff * cl_ff + cy_ff * cy_ff) / (PI * ar * cd_ff) } else { 0.0 };
        let cdv = lat.cdp + sym_mult * cdv_strips;

        // Body-axis & stability-axis moments (AVL sign convention: +Cl roll right-wing-down = -Mx_geom, +Cm nose-up = +My_geom, +Cn nose-right = -Mz_geom)
        let cx = -f_tot.x / qs;
        let cz = -f_tot.z / qs;
        let cl_body = -m_tot.x / qsb;
        let cm_body = m_tot.y / qsc;
        let cn_body = -m_tot.z / qsb;
        let cl_mom = cl_body * a.cos() + cn_body * a.sin();
        let cm_mom = cm_body;
        let cn_mom = -cl_body * a.sin() + cn_body * a.cos();

        let surfaces: Vec<SurfaceForces> = lat
            .surface_names
            .iter()
            .enumerate()
            .map(|(i, name)| {
                let f = surf_f[i];
                let m = surf_m[i];
                let clb = -m.x / qsb;
                let cnb = -m.z / qsb;
                SurfaceForces {
                    name: name.clone(),
                    area: surf_area[i],
                    cl: f.dot(wn) / qs,
                    cd: f.dot(sd) / qs,
                    cy: f.dot(ws) / qs,
                    cm: m.y / qsc,
                    cl_mom: clb * a.cos() + cnb * a.sin(),
                    cn_mom: -clb * a.sin() + cnb * a.cos(),
                }
            })
            .collect();

        let hinge_moments: Vec<HingeMoment> = lat
            .control_names
            .iter()
            .enumerate()
            .map(|(k, name)| HingeMoment { name: name.clone(), c_hinge: hm_acc[k] / qsc })
            .collect();

        AvlSolution {
            alpha_deg: st.alpha_deg,
            beta_deg: st.beta_deg,
            pb2v: st.pb2v,
            qc2v: st.qc2v,
            rb2v: st.rb2v,
            mach: lat.mach,
            controls: lat.control_names.iter().enumerate().map(|(i, n)| (n.clone(), st.controls.get(i).copied().unwrap_or(0.0))).collect(),
            designs: lat.design_names.iter().enumerate().map(|(i, n)| (n.clone(), st.designs.get(i).copied().unwrap_or(0.0))).collect(),
            cl,
            cy,
            cd,
            cdi: cd - cdv,
            cdv,
            cx,
            cz,
            cl_mom,
            cm_mom,
            cn_mom,
            cl_body,
            cm_body,
            cn_body,
            cl_ff,
            cy_ff,
            cd_ff,
            oswald_e,
            surfaces,
            strips: strips_out,
            elements: elem_forces,
            bodies: body_forces,
            hinge_moments,
            gamma,
        }
    }

    /// Solve the discrete adjoint equation `A^T lambda = dJ_dgamma` with the
    /// factored matrix.  `lambda` gives the sensitivity of the objective `J`
    /// to every panel's boundary condition.
    pub fn solve_adjoint(&self, dj_dgamma: &[f64]) -> Vec<f64> {
        let mut lambda = dj_dgamma.to_vec();
        self.lu.solve_transpose(&mut lambda);
        lambda
    }
}
