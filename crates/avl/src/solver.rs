//! AVL 3.52 linear-algebraic multi-RHS solver, bound-midpoint induced velocity,
//! Trefftz-plane far-field drag, hinge moments (`HM`), and shear/bending/torsion (`VM`).

use crate::lattice::{pg_horseshoe, AvlLattice};
use crate::model::SymFlag;
use foiley_core::linalg::{DenseMatrix, Lu};
use foiley_core::{Progress, Vec3};
use rayon::prelude::*;
use serde::{Deserialize, Serialize};
use std::f64::consts::PI;

/// Pre-factored AVL aerodynamic influence system.
///
/// Solves all `6` flow/rate unit RHS + `N_ctrl` control-deflection unit RHS +
/// `N_des` design-variable unit RHS against ONE single LU factorization, AND
/// caches the bound-midpoint induced velocity operator so Kutta-Joukowski force
/// and moment integration includes `V_ind` (matching AVL 3.52 `Cnp` and `Cnr`).
pub struct AvlSystem {
    pub lat: AvlLattice,
    /// Factored AIC matrix kept for discrete adjoints (`Lu::solve_transpose`) & custom RHS
    pub lu: Lu,
    /// Unit vortex circulations for `[u, v, w, p, q, r]` (about `ref_xyz`)
    pub unit_flow: [Vec<f64>; 6],
    /// Unit vortex circulations per degree of each control variable
    pub unit_ctrl: Vec<Vec<f64>>,
    /// Unit vortex circulations per unit of each design variable
    pub unit_design: Vec<Vec<f64>>,
    /// Cached bound-midpoint unit induced velocity `bind_v[j * n + i]` = velocity
    /// at bound midpoint `i` due to unit horseshoe `j` (column-major for cache-friendly GEMV).
    bind_vx: Vec<f64>,
    bind_vy: Vec<f64>,
    bind_vz: Vec<f64>,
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
    /// Assemble the AIC + bound-midpoint velocity operator, LU-factor ONCE, and
    /// solve all `6 + N_ctrl + N_des` unit solutions in parallel.
    pub fn build(lat: AvlLattice, prog: &Progress) -> Result<Self, String> {
        let n = lat.vortices.len();
        let nc = lat.control_names.len();
        let nd = lat.design_names.len();

        // Pack SoA target arrays for cache-friendly inner loops
        let ctrl_pts: Vec<Vec3> = lat.vortices.iter().map(|v| v.ctrl).collect();
        let normals: Vec<Vec3> = lat.vortices.iter().map(|v| v.normal).collect();
        let vmids: Vec<Vec3> = lat.vortices.iter().map(|v| v.vmid).collect();
        let comps: Vec<usize> = lat.vortices.iter().map(|v| v.component).collect();

        prog.stage(format!("AVL: building {n} x {n} AIC and bound-midpoint operators"));
        let mut a = DenseMatrix::zeros(n, n);
        let mut bind_vx = vec![0.0f64; n * n];
        let mut bind_vy = vec![0.0f64; n * n];
        let mut bind_vz = vec![0.0f64; n * n];

        // Parallel column fill for AIC and bound-midpoint induced velocity
        let bvx_ptr = bind_vx.as_mut_ptr() as usize;
        let bvy_ptr = bind_vy.as_mut_ptr() as usize;
        let bvz_ptr = bind_vz.as_mut_ptr() as usize;
        a.data.par_chunks_mut(n).enumerate().for_each(|(j, col)| {
            let vj = &lat.vortices[j];
            let c_same = lat.rc_base;
            let c_cross = lat.rc_base.max(vj.core_cross);
            // SAFETY: each column `j` writes strictly disjoint slice `[j*n .. (j+1)*n]`.
            let (col_vx, col_vy, col_vz) = unsafe {
                (
                    std::slice::from_raw_parts_mut((bvx_ptr as *mut f64).add(j * n), n),
                    std::slice::from_raw_parts_mut((bvy_ptr as *mut f64).add(j * n), n),
                    std::slice::from_raw_parts_mut((bvz_ptr as *mut f64).add(j * n), n),
                )
            };
            for i in 0..n {
                let rc = if vj.component == comps[i] { c_same } else { c_cross };
                let vel_c = lat.horseshoe_velocity(j, ctrl_pts[i], rc);
                col[i] = vel_c.dot(normals[i]);

                // Bound-midpoint induced velocity (exclude self bound filament singularity; keep wake/images)
                let vel_b = if i == j {
                    // Self-induced velocity from wake legs + images only
                    let wake_self = pg_horseshoe(vmids[i], vj.va, vj.vb, rc, lat.beta_pg, !vj.no_wake)
                        - pg_horseshoe(vmids[i], vj.va, vj.vb, rc, lat.beta_pg, false);
                    // Add symmetry images of full horseshoe
                    let full_minus_direct = lat.horseshoe_velocity(j, vmids[i], rc)
                        - pg_horseshoe(vmids[i], vj.va, vj.vb, rc, lat.beta_pg, !vj.no_wake);
                    wake_self + full_minus_direct
                } else {
                    lat.horseshoe_velocity(j, vmids[i], rc)
                };
                col_vx[i] = vel_b.x;
                col_vy[i] = vel_b.y;
                col_vz[i] = vel_b.z;
            }
        });

        prog.stage(format!("AVL: factorising {n} x {n} AIC"));
        let lu = Lu::factor_with(a, prog).map_err(|e| e.to_string())?;

        // Build all 6 + nc + nd RHS columns simultaneously
        let nrhs = 6 + nc + nd;
        let mut rhs = DenseMatrix::zeros(n, nrhs);
        let e = [Vec3::X, Vec3::Y, Vec3::Z];
        for (i, v) in lat.vortices.iter().enumerate() {
            let r = v.ctrl - lat.ref_xyz;
            // Translation unit flows (u, v, w) + slender-body interference
            for k in 0..3 {
                let v_body = lat.body_velocity(v.ctrl, e[k], Vec3::ZERO);
                let v_free = if v.no_albe { Vec3::ZERO } else { e[k] };
                rhs.set(i, k, -(v_free + v_body).dot(v.normal));
            }
            // Rotation unit flows (p, q, r about ref_xyz; AVL: V_rel = V_inf - omega x r)
            for k in 0..3 {
                let v_rot = -e[k].cross(r);
                let v_body = lat.body_velocity(v.ctrl, Vec3::ZERO, e[k]);
                rhs.set(i, 3 + k, -(v_rot + v_body).dot(v.normal));
            }
            // Control unit deflections (1 deg control -> normal rotation d_normal; unit freestream +X)
            for vc in &v.ctrl_derivs {
                let col = 6 + vc.ctrl_idx;
                rhs.add(i, col, -Vec3::X.dot(vc.d_normal_per_deg));
            }
            // Design unit perturbations
            for &(di, dn) in &v.design_derivs {
                let col = 6 + nc + di;
                rhs.add(i, col, -Vec3::X.dot(dn));
            }
        }

        prog.stage("AVL: solving unit flow, control and design solutions");
        lu.solve_many(&mut rhs);

        let unit_flow = std::array::from_fn(|k| rhs.col(k).to_vec());
        let unit_ctrl: Vec<Vec<f64>> = (0..nc).map(|k| rhs.col(6 + k).to_vec()).collect();
        let unit_design: Vec<Vec<f64>> = (0..nd).map(|k| rhs.col(6 + nc + k).to_vec()).collect();

        Ok(AvlSystem { lat, lu, unit_flow, unit_ctrl, unit_design, bind_vx, bind_vy, bind_vz })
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

    /// Superpose vortex circulations `gamma` at unit speed `V = 1` in O(N * (6 + nc + nd)).
    pub fn solve_gamma(&self, st: &AvlState) -> Vec<f64> {
        let (vinf, omega) = self.flow_vectors(st);
        let c = [vinf.x, vinf.y, vinf.z, omega.x, omega.y, omega.z];
        let n = self.lat.vortices.len();
        let mut g = vec![0.0; n];
        for (k, &ck) in c.iter().enumerate() {
            if ck != 0.0 {
                for (gi, &uk) in g.iter_mut().zip(&self.unit_flow[k]) {
                    *gi += ck * uk;
                }
            }
        }
        for (k, &dk) in st.controls.iter().enumerate() {
            if dk != 0.0 && k < self.unit_ctrl.len() {
                for (gi, &uk) in g.iter_mut().zip(&self.unit_ctrl[k]) {
                    *gi += dk * uk;
                }
            }
        }
        for (k, &gk) in st.designs.iter().enumerate() {
            if gk != 0.0 && k < self.unit_design.len() {
                for (gi, &uk) in g.iter_mut().zip(&self.unit_design[k]) {
                    *gi += gk * uk;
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

        // Compute bound-midpoint induced velocities via cached column-major GEMV:
        // V_ind[i] = sum_j bind_v[j*n + i] * gamma[j]
        let mut vind_x = vec![0.0f64; n];
        let mut vind_y = vec![0.0f64; n];
        let mut vind_z = vec![0.0f64; n];
        for (j, &gj) in gamma.iter().enumerate() {
            if gj == 0.0 {
                continue;
            }
            let base = j * n;
            let bx = &self.bind_vx[base..base + n];
            let by = &self.bind_vy[base..base + n];
            let bz = &self.bind_vz[base..base + n];
            for i in 0..n {
                vind_x[i] += bx[i] * gj;
                vind_y[i] += by[i] * gj;
                vind_z[i] += bz[i] * gj;
            }
        }

        // Stability / wind axes: wd along freestream, ws right, wn lift (up)
        let a = st.alpha_deg * PI / 180.0;
        let b = st.beta_deg * PI / 180.0;
        let wd = vinf.normalized();
        let wn = Vec3::new(-a.sin(), 0.0, a.cos());
        let ws = wn.cross(wd).normalized();
        let q_dyn = 0.5; // unit rho = 1, unit V = 1
        let qs = q_dyn * lat.sref.max(1e-12);
        let qsc = qs * lat.cref.max(1e-12);
        let qsb = qs * lat.bref.max(1e-12);

        // Element Kutta-Joukowski forces (including V_ind & slender-body velocity!)
        let mut elem_forces = Vec::with_capacity(n);
        let mut elem_fvec = Vec::with_capacity(n);
        let mut f_tot = Vec3::ZERO;
        let mut m_tot = Vec3::ZERO;
        let mut surf_f = vec![Vec3::ZERO; lat.surface_names.len()];
        let mut surf_m = vec![Vec3::ZERO; lat.surface_names.len()];
        let mut surf_area = vec![0.0f64; lat.surface_names.len()];
        let mut hm_acc = vec![0.0f64; lat.control_names.len()];

        for (i, v) in lat.vortices.iter().enumerate() {
            let v_body = lat.body_velocity(v.vmid, vinf, omega);
            let v_tot = vinf - omega.cross(v.vmid - lat.ref_xyz) + Vec3::new(vind_x[i], vind_y[i], vind_z[i]) + v_body;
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
                let mh = rh.cross(f).dot(vc.hinge_axis) * vc.sign;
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
            f_tot += fb;
            m_tot += mb;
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
                cd: f.dot(wd) / qs,
                cm: m.y / qsc,
                cn: -m.z / qsb,
            });
        }

        // Far-field Trefftz plane (`FT`) with `IYsym` / `IZsym` image reflections
        let n_strips = lat.strips.len();
        let mut strip_g = vec![0.0f64; n_strips];
        for (si, s) in lat.strips.iter().enumerate() {
            strip_g[si] = s.vortices.clone().map(|j| gamma[j]).sum();
        }
        let trefftz_vel = |m: Vec3| -> Vec3 {
            let proj = |pt: Vec3| pt - wd * pt.dot(wd);
            let pm = proj(m);
            let mut w = Vec3::ZERO;
            let add_leg = |w: &mut Vec3, at: Vec3, g: f64, sign: f64| {
                let r = pm - proj(at);
                let r2 = r.norm2();
                if r2 > 1e-16 {
                    *w += wd.cross(r) * (sign * g / (4.0 * PI * r2));
                }
            };
            for (si, s) in lat.strips.iter().enumerate() {
                if s.no_wake {
                    continue;
                }
                let g = strip_g[si];
                if g == 0.0 {
                    continue;
                }
                add_leg(&mut w, s.te_b, g, 1.0);
                add_leg(&mut w, s.te_a, g, -1.0);
                if lat.iysym != SymFlag::None {
                    let sy = lat.iysym.sign();
                    let ma = Vec3::new(s.te_a.x, -s.te_a.y, s.te_a.z);
                    let mb = Vec3::new(s.te_b.x, -s.te_b.y, s.te_b.z);
                    add_leg(&mut w, mb, g, -sy);
                    add_leg(&mut w, ma, g, sy);
                }
                if lat.izsym != SymFlag::None {
                    let sz = lat.izsym.sign();
                    let ma = Vec3::new(s.te_a.x, s.te_a.y, 2.0 * lat.zsym - s.te_a.z);
                    let mb = Vec3::new(s.te_b.x, s.te_b.y, 2.0 * lat.zsym - s.te_b.z);
                    add_leg(&mut w, mb, g, -sz);
                    add_leg(&mut w, ma, g, sz);
                }
            }
            w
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
            let cl_s = sf.dot(wn) / q_strip;
            let cd_s = sf.dot(wd) / q_strip;
            let cm_c4 = sm_c4.y / (q_strip * s.chord.max(1e-12));
            let cdv_s = s.cdcl.map(|p| p.eval(cl_s)).unwrap_or(0.0);
            if !s.no_load {
                cdv_strips += cdv_s * s.area / lat.sref.max(1e-12);
            }
            let mid_te = (s.te_a + s.te_b) * 0.5;
            let wi = if s.no_wake { Vec3::ZERO } else { trefftz_vel(mid_te) };
            let dl_te = s.te_b - s.te_a;
            if !s.no_wake && !s.no_load {
                let f_tre = wd.cross(dl_te) * strip_g[si];
                f_ff_lift += f_tre.dot(wn);
                f_ff_side += f_tre.dot(ws);
                let f_ind = wi.cross(dl_te) * strip_g[si];
                f_ff_drag += f_ind.dot(wd);
            }
            let ai_deg = (-wi.dot(wn)).atan2(1.0) * 180.0 / PI;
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

        // Totals (double if IYsym != None and half-span model)
        let sym_mult = if lat.iysym == SymFlag::Symmetric { 2.0 } else { 1.0 };
        let cl = sym_mult * f_tot.dot(wn) / qs;
        let cy = sym_mult * f_tot.dot(ws) / qs;
        let cdi_nf = sym_mult * f_tot.dot(wd) / qs;
        let cl_ff = sym_mult * f_ff_lift / qs;
        let cy_ff = sym_mult * f_ff_side / qs;
        let cd_ff = (sym_mult * f_ff_drag / qs).max(0.0);
        let ar = lat.bref * lat.bref / lat.sref.max(1e-12);
        let oswald_e = if cd_ff > 1e-12 { (cl_ff * cl_ff + cy_ff * cy_ff) / (PI * ar * cd_ff) } else { 0.0 };
        let cdv = lat.cdp + sym_mult * cdv_strips;
        let cd = cd_ff + cdv;

        // Body-axis & stability-axis moments (AVL sign convention: +Cl roll right-wing-down = -Mx_geom, +Cm nose-up = +My_geom, +Cn nose-right = -Mz_geom)
        let cx = -sym_mult * f_tot.x / qs;
        let cz = -sym_mult * f_tot.z / qs;
        let cl_body = -sym_mult * m_tot.x / qsb;
        let cm_body = sym_mult * m_tot.y / qsc;
        let cn_body = -sym_mult * m_tot.z / qsb;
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
                    cd: f.dot(wd) / qs,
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

        let _ = (b, cdi_nf);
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
            cdi: cd_ff,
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

    /// Solve the discrete adjoint equation `A^T lambda = dJ_dgamma` in O(N^2)
    /// reusing the already-factored LU (`Lu::solve_transpose`).
    /// Gives exact sensitivities of any aerodynamic objective `J` w.r.t. all
    /// panel normal/twist/camber/control variables in ONE back-substitution!
    pub fn solve_adjoint(&self, dj_dgamma: &[f64]) -> Vec<f64> {
        let mut lambda = dj_dgamma.to_vec();
        self.lu.solve_transpose(&mut lambda);
        lambda
    }
}
