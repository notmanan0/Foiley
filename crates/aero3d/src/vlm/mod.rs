//! Vortex-lattice methods on thin (camber-surface) meshes.
//!
//! * VLM1: one horseshoe vortex per panel (bound at 1/4, legs to the far
//!   field along +x).
//! * VLM2: one vortex ring per panel (front edge at the panel's 1/4 chord,
//!   rear edge at the next panel's 1/4 chord); the trailing ring sheds
//!   semi-infinite legs.
//!
//! The influence matrix is factored once; the six unit solutions (unit
//! freestream along x, y, z and unit rotations p, q, r about the CoG) are
//! superposed for any operating point.

use crate::mesh::{Mesh, PanelKind};
use crate::PlaneError;
use foiley_core::linalg::{diagnose, DenseMatrix, Diagnostics, FnRows, Lu, SolveReport};
use foiley_core::{Progress, Vec3};
use rayon::prelude::*;
use std::f64::consts::PI;

mod free_wake;
mod lattice;

pub use crate::evaluator::WakeReport;
pub use free_wake::{FreeWake, WakeSettings};
pub use lattice::{leishman_horseshoe, pg_horseshoe, segment, semi_infinite, Ground, Lattice};

/// Right-hand sides of the six unit solutions (u, v, w, p, q, r about `cog`),
/// including slender-body interference when `body_segs` is non-empty.
pub(super) fn unit_rhs(mesh: &Mesh, cog: Vec3, body_segs: &[crate::avl::lattice::BodySegment], beta: f64, ground: Option<f64>) -> DenseMatrix {
    let n = mesh.panels.len();
    let mut rhs = DenseMatrix::zeros(n, 6);
    let z_sym = ground.map(|h| (1.0, -h));
    let e = [Vec3::X, Vec3::Y, Vec3::Z];
    for (i, p) in mesh.panels.iter().enumerate() {
        let r = p.ctrl - cog;
        for (k, &ek) in e.iter().enumerate() {
            let vb_t = crate::avl::lattice::slender_body_velocity(body_segs, cog, beta, z_sym, p.ctrl, ek, Vec3::ZERO);
            let vb_r = crate::avl::lattice::slender_body_velocity(body_segs, cog, beta, z_sym, p.ctrl, Vec3::ZERO, ek);
            rhs.set(i, k, -(ek + vb_t).dot(p.normal));
            rhs.set(i, 3 + k, -(r.cross(ek) + vb_r).dot(p.normal));
        }
    }
    rhs
}

type BindVel = (Vec<f64>, Vec<f64>, Vec<f64>);

/// Cached column-major bound-midpoint induced velocity operator (`n <= 3000`).
fn build_bind_v(lat: &Lattice<'_>, prog: &Progress) -> Result<Option<BindVel>, PlaneError> {
    let n = lat.mesh.panels.len();
    if n == 0 || n > 3000 {
        return Ok(None);
    }
    let mids: Vec<Vec3> = lat.mesh.panels.iter().map(|p| (p.va + p.vb) * 0.5).collect();
    let wings: Vec<usize> = lat.mesh.panels.iter().map(|p| p.wing).collect();
    let mut bx = vec![0.0f64; n * n];
    let mut by = vec![0.0f64; n * n];
    let mut bz = vec![0.0f64; n * n];
    bx.par_chunks_mut(n)
        .zip(by.par_chunks_mut(n))
        .zip(bz.par_chunks_mut(n))
        .enumerate()
        .for_each(|(j, ((cx, cy), cz))| {
            if prog.is_cancelled() {
                return;
            }
            let src_wing = wings[j];
            let rc_same = lat.rc;
            let rc_cross = lat.source_cross_core(j);
            for i in 0..n {
                let rc = if src_wing == wings[i] { rc_same } else { rc_cross };
                let v = lat.bound_midpoint_velocity(j, mids[i], rc, i == j);
                cx[i] = v.x;
                cy[i] = v.y;
                cz[i] = v.z;
            }
        });
    prog.check()?;
    Ok(Some((bx, by, bz)))
}

/// Factored VLM system with unit solutions, bound-midpoint induced velocity
/// operator (for AVL-accurate Kutta-Joukowski moments), and optional slender bodies.
pub struct VlmSystem<'a> {
    pub lat: Lattice<'a>,
    pub cog: Vec3,
    /// unit solutions: u, v, w, p, q, r
    pub unit: [Vec<f64>; 6],
    /// cached bound-midpoint velocity operator (column-major)
    bind_v: Option<BindVel>,
    /// optional slender-body fuselage segments
    pub body_segs: Vec<crate::avl::lattice::BodySegment>,
    /// linear-solve diagnostics (empty when off)
    pub report: SolveReport,
}

impl<'a> VlmSystem<'a> {
    pub fn build(mesh: &'a Mesh, rings: bool, cog: Vec3, ground: Option<f64>, prog: &Progress) -> Result<Self, PlaneError> {
        Self::build_with(mesh, rings, cog, ground, prog, Diagnostics::Off)
    }

    pub fn build_with(mesh: &'a Mesh, rings: bool, cog: Vec3, ground: Option<f64>, prog: &Progress, diag: Diagnostics) -> Result<Self, PlaneError> {
        Self::build_full(mesh, rings, cog, ground, 0.0, &[], prog, diag)
    }

    #[allow(clippy::too_many_arguments)]
    pub fn build_full(
        mesh: &'a Mesh,
        rings: bool,
        cog: Vec3,
        ground: Option<f64>,
        mach: f64,
        fuses: &[crate::geom::Fuse],
        prog: &Progress,
        diag: Diagnostics,
    ) -> Result<Self, PlaneError> {
        if mesh.thick {
            return Err(PlaneError::Input("VLM needs a thin mesh".into()));
        }
        let lat = Lattice::with_mach(mesh, rings, ground, mach);
        let n = mesh.panels.len();
        if n == 0 {
            return Err(PlaneError::Geometry("empty mesh".into()));
        }
        debug_assert!(mesh.panels.iter().all(|p| p.kind == PanelKind::Mid));
        prog.stage(format!("Building {n} x {n} vortex influence matrix"));
        let mut a = DenseMatrix::zeros(n, n);
        let done = std::sync::atomic::AtomicUsize::new(0);
        let cancelled = std::sync::atomic::AtomicBool::new(false);
        let sub = prog.sub(0.0, 0.7);
        a.fill_columns_par(|j, col| {
            if cancelled.load(std::sync::atomic::Ordering::Relaxed) {
                return;
            }
            let src_wing = mesh.panels[j].wing;
            let rc_same = lat.rc;
            let rc_cross = lat.source_cross_core(j);
            for (i, v) in col.iter_mut().enumerate() {
                let pi = &mesh.panels[i];
                let rc = if src_wing == pi.wing { rc_same } else { rc_cross };
                *v = lat.element_velocity_with_core(j, pi.ctrl, false, rc).dot(pi.normal);
            }
            let d = done.fetch_add(1, std::sync::atomic::Ordering::Relaxed) + 1;
            if d.is_multiple_of(64) {
                sub.set(d as f64 / n as f64);
                if sub.is_cancelled() {
                    cancelled.store(true, std::sync::atomic::Ordering::Relaxed);
                }
            }
        });
        prog.check()?;
        prog.stage(format!("Factorising ({n} unknowns)"));
        let lu = Lu::factor_with(a, prog)?;
        prog.set(0.85);
        prog.check()?;
        let body_segs = crate::avl::lattice::slender_body_segments(fuses);
        let mut rhs = unit_rhs(mesh, cog, &body_segs, lat.beta, lat.ground);
        let b0 = if diag != Diagnostics::Off { rhs.clone() } else { DenseMatrix::default() };
        lu.solve_many(&mut rhs);
        let report = if diag != Diagnostics::Off {
            prog.stage("Checking the solve");
            // rows re-assembled in f64 exactly as in the fill above
            let op = FnRows {
                n,
                block: 1,
                fill: |i: usize, out: &mut [f64]| {
                    let pi = &mesh.panels[i];
                    for (j, o) in out.iter_mut().enumerate() {
                        *o = lat.control_velocity(j, i).dot(pi.normal);
                    }
                },
            };
            let te: Vec<usize> = mesh.strips.iter().filter_map(|s| s.panels.last().copied()).collect();
            diagnose(diag, &lu, &op, &b0, &mut rhs, &te, 64)
        } else {
            SolveReport::default()
        };
        let unit = std::array::from_fn(|k| rhs.col(k).to_vec());
        let bind_v = build_bind_v(&lat, prog)?;
        prog.set(1.0);
        Ok(VlmSystem { lat, cog, unit, bind_v, body_segs, report })
    }

    /// Circulations for freestream `vinf` (relative air velocity) and body rates `omega`.
    pub fn solve(&self, vinf: Vec3, omega: Vec3) -> Vec<f64> {
        crate::wake::combine_unit(&self.unit, vinf, omega)
    }

    /// Aerodynamic loads (in N / (rho) i.e. per unit density) for given circulations.
    pub fn loads(&self, gamma: &[f64], vinf: Vec3, omega: Vec3) -> crate::analysis::RawLoads {
        let mesh = self.lat.mesh;
        let n = mesh.panels.len();
        let bound = self.lat.bound_circulation(gamma);
        let sg = self.lat.strip_circulation(gamma);
        let wdir = vinf.normalized();
        // Bound-midpoint induced velocity via cached column-major GEMV (matches AVL 3.52 moments)
        let mut vind_x = vec![0.0f64; n];
        let mut vind_y = vec![0.0f64; n];
        let mut vind_z = vec![0.0f64; n];
        if let Some((bx, by, bz)) = &self.bind_v {
            for (j, &gj) in gamma.iter().enumerate() {
                if gj == 0.0 {
                    continue;
                }
                let base = j * n;
                let (cx, cy, cz) = (&bx[base..base + n], &by[base..base + n], &bz[base..base + n]);
                for i in 0..n {
                    vind_x[i] += cx[i] * gj;
                    vind_y[i] += cy[i] * gj;
                    vind_z[i] += cz[i] * gj;
                }
            }
        }
        let z_sym = self.lat.ground.map(|h| (1.0, -h));
        let mut panel_force = vec![Vec3::ZERO; n];
        let mut force = Vec3::ZERO;
        let mut moment = Vec3::ZERO;
        for (j, p) in mesh.panels.iter().enumerate() {
            let mid = (p.va + p.vb) * 0.5;
            let dl = p.vb - p.va;
            let vloc = vinf - omega.cross(mid - self.cog);
            let f = vloc.cross(dl) * bound[j];
            panel_force[j] = f;
            force += f;
            let v_body = crate::avl::lattice::slender_body_velocity(&self.body_segs, self.cog, self.lat.beta, z_sym, mid, vinf, omega);
            let v_mom = vloc + Vec3::new(vind_x[j], vind_y[j], vind_z[j]) + v_body;
            let f_mom = v_mom.cross(dl) * bound[j];
            moment += (mid - self.cog).cross(f_mom);
        }
        if !self.body_segs.is_empty() {
            let (fb, mb) = crate::avl::lattice::slender_body_loads(&self.body_segs, self.cog, vinf, omega);
            force += fb;
            moment += mb;
        }
        // Trefftz-plane induced velocities at the strip trailing edges
        let carry = carry_segments(mesh, &sg);
        let tre: Vec<Vec3> = mesh
            .strips
            .par_iter()
            .map(|s| {
                let m = (s.te_a + s.te_b) * 0.5;
                trefftz_velocity_with_carry(mesh, &sg, &carry, m, wdir, self.lat.ground)
            })
            .collect();
        crate::analysis::RawLoads::from_parts_with_ground(mesh, panel_force, force, moment, sg, tre, vinf, self.lat.ground)
    }
}


/// Half the Trefftz-plane induced velocity (= the velocity the trailing
/// vortex sheet induces at the lifting line) at point `m`, for strip
/// circulations `sg`, with the wake aligned with the wind `w`.
pub fn trefftz_velocity(mesh: &Mesh, sg: &[f64], m: Vec3, w: Vec3, ground: Option<f64>) -> Vec3 {
    let carry = carry_segments(mesh, sg);
    trefftz_velocity_with_carry(mesh, sg, &carry, m, w, ground)
}

/// Allocation-free inner version of [`trefftz_velocity`] taking precomputed
/// fuselage carry-through segments.
pub fn trefftz_velocity_with_carry(mesh: &Mesh, sg: &[f64], carry: &[(Vec3, Vec3, f64)], m: Vec3, w: Vec3, ground: Option<f64>) -> Vec3 {
    let proj = |p: Vec3| p - w * p.dot(w);
    let pm = proj(m);
    let mut v = Vec3::ZERO;
    let add = |v: &mut Vec3, at: Vec3, g: f64, sign: f64| {
        let r = pm - proj(at);
        let r2 = r.norm2();
        if r2 > 1e-16 {
            // infinite line along w with circulation g; half of it
            *v += w.cross(r) * (sign * g / (2.0 * PI * r2) * 0.5);
        }
    };
    let mut accum_seg = |a: Vec3, b: Vec3, g: f64| {
        if g == 0.0 {
            return;
        }
        add(&mut v, b, g, 1.0);
        add(&mut v, a, g, -1.0);
        if let Some(h) = ground {
            let mir = |p: Vec3| Vec3::new(p.x, p.y, -p.z - 2.0 * h);
            add(&mut v, mir(b), g, -1.0);
            add(&mut v, mir(a), g, 1.0);
        }
    };
    for (s, &g) in mesh.strips.iter().zip(sg) {
        accum_seg(s.te_a, s.te_b, g);
    }
    for &(a, b, g) in carry {
        accum_seg(a, b, g);
    }
    v
}

/// Carry-through segments across fuselages: (start, end, circulation).
pub fn carry_segments(mesh: &Mesh, sg: &[f64]) -> Vec<(Vec3, Vec3, f64)> {
    mesh.carry.iter().map(|&(l, r)| (mesh.strips[l].te_b, mesh.strips[r].te_a, 0.5 * (sg[l] + sg[r]))).collect()
}
