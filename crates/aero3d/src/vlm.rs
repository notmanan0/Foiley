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

use crate::evaluator::WakeReport;
use crate::mesh::{Mesh, PanelKind};
use crate::PlaneError;
use foiley_core::linalg::{diagnose, DenseMatrix, Diagnostics, FnRows, Lu, SolveReport};
use foiley_core::{Progress, Vec3};
use rayon::prelude::*;
use std::f64::consts::PI;

pub const FOUR_PI: f64 = 4.0 * PI;

#[cfg(test)]
mod junction_tests {
    use super::*;
    use crate::{foildb::FoilDb, geom::Plane, mesh::{build, MeshOptions}};

    #[test]
    fn leishman_wake_retains_the_analytic_velocity_at_one_core_radius() {
        let a = -Vec3::Y;
        let b = Vec3::Y;
        let far_downstream = Vec3::X * 1e6;
        let velocity = leishman_horseshoe(far_downstream, a, b, 1.0);
        // Two opposite trailing legs each contribute 1/(2*pi*sqrt(2)).
        assert!((velocity.z + 1.0 / (PI * 2.0_f64.sqrt())).abs() < 1e-10);
        assert!(leishman_horseshoe(a, a, b, 1.0).is_finite());
        let p = Vec3::new(0.3, 0.1, -0.7);
        let finite = leishman_horseshoe(p, a, b, 0.1);
        assert!((finite + leishman_horseshoe(p, b, a, 0.1)).norm() < 1e-14);
        let filament = segment(p, a, b, 0.0) + semi_infinite(p, b, Vec3::X, 0.0)
            - semi_infinite(p, a, Vec3::X, 0.0);
        assert!((leishman_horseshoe(p, a, b, 1e-8) - filament).norm() < 1e-14);
    }

    #[test]
    fn nearby_foreign_collocation_point_has_bounded_influence() {
        let plane = Plane::default_plane("flat", "flat");
        let options = MeshOptions { allow_missing_foils: true, ..Default::default() };
        let mut mesh = build(&plane, &FoilDb::new(), &options).unwrap();
        let source = &mesh.panels[0];
        let i = mesh.panels.iter().position(|p| p.wing != source.wing).unwrap();
        let probe = (source.va + source.vb) * 0.5 + Vec3::Z * 1e-6;
        mesh.panels[i].ctrl = probe;
        for rings in [false, true] {
            let lattice = Lattice::new(&mesh, rings, None);
            assert_eq!(lattice.control_velocity(0, 0), lattice.element_velocity(0, mesh.panels[0].ctrl, false));
            assert!(lattice.control_velocity(0, i).norm() < 0.01 * lattice.element_velocity(0, probe, false).norm());
        }
    }
}

/// Velocity induced at `p` by a straight vortex segment a->b of unit
/// circulation (Biot-Savart), with a small viscous core `rc`.
#[inline]
pub fn segment(p: Vec3, a: Vec3, b: Vec3, rc: f64) -> Vec3 {
    let r0 = b - a;
    let r1 = p - a;
    let r2 = p - b;
    let c = r1.cross(r2);
    let c2 = c.norm2();
    let n1 = r1.norm();
    let n2 = r2.norm();
    let l0 = r0.norm2();
    if n1 < 1e-10 || n2 < 1e-10 || c2 < 1e-24 * l0.max(1e-30) {
        return Vec3::ZERO;
    }
    // distance from the line, for the core
    let h2 = c2 / l0.max(1e-30);
    let damp = if rc > 0.0 { h2 / (h2 + rc * rc) } else { 1.0 };
    let k = r0.dot(r1 / n1 - r2 / n2) / (FOUR_PI * c2) * damp;
    c * k
}

/// Velocity of a semi-infinite vortex starting at `a` going along unit `d`.
#[inline]
pub fn semi_infinite(p: Vec3, a: Vec3, d: Vec3, rc: f64) -> Vec3 {
    let r = p - a;
    let c = d.cross(r);
    let c2 = c.norm2();
    if c2 < 1e-24 {
        return Vec3::ZERO;
    }
    let damp = if rc > 0.0 { c2 / (c2 + rc * rc) } else { 1.0 };
    let cosb = r.dot(d) / r.norm().max(1e-30);
    // V = G/(4 pi h) (1 + cos b) e,  e = d x r / |d x r|
    c * ((1.0 + cosb) / (FOUR_PI * c2) * damp)
}

/// Prandtl-Glauert scaled Leishman R^4 horseshoe vortex kernel (exact AVL 3.52 kernel).
#[inline]
pub fn pg_horseshoe(p: Vec3, va: Vec3, vb: Vec3, core: f64, beta: f64, with_wake: bool) -> Vec3 {
    let inv_b = 1.0 / beta;
    let a = Vec3::new((va.x - p.x) * inv_b, va.y - p.y, va.z - p.z);
    let b = Vec3::new((vb.x - p.x) * inv_b, vb.y - p.y, vb.z - p.z);
    let cross = a.cross(b);
    let dot = a.dot(b);
    let ab = b - a;
    let (r2_a, r2_b) = (a.norm2(), b.norm2());
    let rc2 = core * core;
    let rc4 = rc2 * rc2;
    let bound = if rc2 > 0.0 {
        let line = cross.norm2().hypot(ab.norm2() * rc2);
        if line > 1e-30 {
            let ta = (r2_a - dot) / (r2_a * r2_a + rc4).sqrt().sqrt();
            let tb = (r2_b - dot) / (r2_b * r2_b + rc4).sqrt().sqrt();
            cross * ((ta + tb) / line)
        } else {
            Vec3::ZERO
        }
    } else {
        let (ra, rb) = (r2_a.sqrt(), r2_b.sqrt());
        let denom = ra * rb * (ra * rb + dot);
        if denom > 1e-24 { cross * ((ra + rb) / denom) } else { Vec3::ZERO }
    };
    let wake = if with_wake {
        let leg = |r: Vec3, r2: f64| -> Vec3 {
            if r2 <= 1e-30 {
                return Vec3::ZERO;
            }
            let tr2 = r.y * r.y + r.z * r.z;
            let denom = if rc2 > 0.0 { tr2.hypot(rc2) } else { tr2 };
            if denom <= 1e-30 {
                return Vec3::ZERO;
            }
            let factor = (1.0 - r.x / r2.sqrt()) / denom;
            Vec3::new(0.0, r.z * factor, -r.y * factor)
        };
        leg(b, r2_b) - leg(a, r2_a)
    } else {
        Vec3::ZERO
    };
    let v_pg = (bound + wake) / FOUR_PI;
    Vec3::new(v_pg.x * inv_b, v_pg.y, v_pg.z)
}

/// Unit-circulation incompressible horseshoe with a Leishman core and straight +x wake legs.
#[inline]
pub fn leishman_horseshoe(p: Vec3, start: Vec3, end: Vec3, radius: f64) -> Vec3 {
    pg_horseshoe(p, start, end, radius.max(0.0), 1.0, true)
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
pub enum Ground {
    None,
    /// ground plane at z = -height (mirror image with reversed circulation)
    Ground { height_mm: i64 },
}

/// The vortex elements of a thin mesh.
#[derive(Clone)]
pub struct Lattice<'a> {
    pub mesh: &'a Mesh,
    pub rings: bool,
    /// downstream neighbour in the strip (None = trailing panel)
    next: Vec<Option<usize>>,
    pub rc: f64,
    /// ground plane height below the origin (None = free flight)
    pub ground: Option<f64>,
    /// Prandtl-Glauert compressibility factor sqrt(1 - M^2) (1.0 = incompressible)
    pub beta: f64,
}

impl<'a> Lattice<'a> {
    pub fn new(mesh: &'a Mesh, rings: bool, ground: Option<f64>) -> Self {
        Self::with_mach(mesh, rings, ground, 0.0)
    }

    pub fn with_mach(mesh: &'a Mesh, rings: bool, ground: Option<f64>, mach: f64) -> Self {
        let mut next = vec![None; mesh.panels.len()];
        for s in &mesh.strips {
            for w in s.panels.windows(2) {
                next[w[0]] = Some(w[1]);
            }
        }
        let size = mesh.panels.iter().map(|p| p.size).fold(0.0, f64::max);
        let m = mach.clamp(0.0, 0.85);
        let beta = if m >= 0.05 { (1.0 - m * m).sqrt() } else { 1.0 };
        Lattice { mesh, rings, next, rc: 1e-6 * size.max(1e-3), ground, beta }
    }

    #[inline]
    fn with_ground_fn(&self, p: Vec3, f: impl Fn(Vec3) -> Vec3) -> Vec3 {
        let v = f(p);
        match self.ground {
            None => v,
            Some(h) => {
                let m = f(Vec3::new(p.x, p.y, -p.z - 2.0 * h));
                v + Vec3::new(m.x, m.y, -m.z)
            }
        }
    }

    /// Velocity at `p` induced by element `j` with unit circulation.
    /// `wake_only` keeps only the trailing legs (Trefftz-type evaluations).
    pub fn element_velocity(&self, j: usize, p: Vec3, wake_only: bool) -> Vec3 {
        self.element_velocity_with_core(j, p, wake_only, self.rc)
    }

    #[inline]
    fn source_cross_core(&self, j: usize) -> f64 {
        let source = &self.mesh.panels[j];
        let width = source.vb - source.va;
        self.rc.max(2.0 * width.y.hypot(width.z))
    }

    #[inline]
    fn collocation_core(&self, j: usize, i: usize) -> f64 {
        if self.mesh.panels[j].wing == self.mesh.panels[i].wing {
            self.rc
        } else {
            self.source_cross_core(j)
        }
    }

    /// Unit influence at the specified panel's collocation point.
    pub fn control_velocity(&self, j: usize, i: usize) -> Vec3 {
        self.element_velocity_with_core(j, self.mesh.panels[i].ctrl, false, self.collocation_core(j, i))
    }

    fn element_velocity_with_core(&self, j: usize, p: Vec3, wake_only: bool, rc: f64) -> Vec3 {
        self.with_ground_fn(p, |q| self.element_velocity_free(j, q, wake_only, rc))
    }

    fn element_velocity_free(&self, j: usize, p: Vec3, wake_only: bool, rc: f64) -> Vec3 {
        let pj = &self.mesh.panels[j];
        let (va, vb) = (pj.va, pj.vb);
        let inv_b = 1.0 / self.beta;
        let pg_pt = |q: Vec3| if self.beta < 1.0 { Vec3::new(q.x * inv_b, q.y, q.z) } else { q };
        let pg_vel = |v: Vec3| if self.beta < 1.0 { Vec3::new(v.x * inv_b, v.y, v.z) } else { v };
        let pp = pg_pt(p);
        let (pva, pvb) = (pg_pt(va), pg_pt(vb));
        let d = Vec3::X;
        if !self.rings {
            let legs = semi_infinite(pp, pvb, d, rc) - semi_infinite(pp, pva, d, rc);
            return pg_vel(if wake_only { legs } else { legs + segment(pp, pva, pvb, rc) });
        }
        let v = match self.next[j] {
            Some(k) => {
                if wake_only {
                    return Vec3::ZERO;
                }
                let (na, nb) = (pg_pt(self.mesh.panels[k].va), pg_pt(self.mesh.panels[k].vb));
                segment(pp, pva, pvb, rc) + segment(pp, pvb, nb, rc) + segment(pp, nb, na, rc) + segment(pp, na, pva, rc)
            }
            None => {
                let [la, ta, tb, lb] = pj.nodes;
                let ca = pg_pt(ta + (ta - la) * 0.25);
                let cb = pg_pt(tb + (tb - lb) * 0.25);
                let legs = semi_infinite(pp, cb, d, rc) - semi_infinite(pp, ca, d, rc);
                if wake_only {
                    legs + segment(pp, pvb, cb, rc) + segment(pp, ca, pva, rc)
                } else {
                    segment(pp, pva, pvb, rc) + segment(pp, pvb, cb, rc) + segment(pp, ca, pva, rc) + legs
                }
            }
        };
        pg_vel(v)
    }

    /// Bound-midpoint velocity of element `j` at `p`, excluding the singular self-bound segment when `exclude_bound` is true.
    fn bound_midpoint_velocity(&self, j: usize, p: Vec3, rc: f64, exclude_bound: bool) -> Vec3 {
        let mut v = self.element_velocity_with_core(j, p, false, rc);
        if exclude_bound {
            let pj = &self.mesh.panels[j];
            let inv_b = 1.0 / self.beta;
            let pg_pt = |q: Vec3| if self.beta < 1.0 { Vec3::new(q.x * inv_b, q.y, q.z) } else { q };
            let bs = segment(pg_pt(p), pg_pt(pj.va), pg_pt(pj.vb), rc);
            v -= if self.beta < 1.0 { Vec3::new(bs.x * inv_b, bs.y, bs.z) } else { bs };
        }
        v
    }

    /// Net bound circulation on the 1/4-chord segment of each panel.
    pub fn bound_circulation(&self, gamma: &[f64]) -> Vec<f64> {
        if !self.rings {
            return gamma.to_vec();
        }
        let mut b = gamma.to_vec();
        for (j, nx) in self.next.iter().enumerate() {
            if let Some(k) = nx {
                b[*k] -= gamma[j];
            }
        }
        b
    }

    /// Circulation shed by each strip (strength of its trailing legs).
    pub fn strip_circulation(&self, gamma: &[f64]) -> Vec<f64> {
        self.mesh
            .strips
            .iter()
            .map(|s| if self.rings { s.panels.last().map(|&j| gamma[j]).unwrap_or(0.0) } else { s.panels.iter().map(|&j| gamma[j]).sum() })
            .collect()
    }

    /// Total induced velocity at a point (all elements).
    pub fn induced(&self, gamma: &[f64], p: Vec3) -> Vec3 {
        let mut v = Vec3::ZERO;
        for (j, g) in gamma.iter().enumerate() {
            if *g != 0.0 {
                v += self.element_velocity(j, p, false) * *g;
            }
        }
        v
    }
}

/// Right-hand sides of the six unit solutions (u, v, w, p, q, r about `cog`),
/// including slender-body interference when `body_segs` is non-empty.
fn unit_rhs(mesh: &Mesh, cog: Vec3, body_segs: &[crate::avl::lattice::BodySegment], beta: f64, ground: Option<f64>) -> DenseMatrix {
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

/// Cached column-major bound-midpoint induced velocity operator (`n <= 3000`).
fn build_bind_v(lat: &Lattice<'_>) -> Option<(Vec<f64>, Vec<f64>, Vec<f64>)> {
    let n = lat.mesh.panels.len();
    if n == 0 || n > 3000 {
        return None;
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
    Some((bx, by, bz))
}

/// Factored VLM system with unit solutions, bound-midpoint induced velocity
/// operator (for AVL-accurate Kutta-Joukowski moments), and optional slender bodies.
pub struct VlmSystem<'a> {
    pub lat: Lattice<'a>,
    pub cog: Vec3,
    /// unit solutions: u, v, w, p, q, r
    pub unit: [Vec<f64>; 6],
    /// cached bound-midpoint velocity operator (column-major)
    bind_v: Option<(Vec<f64>, Vec<f64>, Vec<f64>)>,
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
        let bind_v = build_bind_v(&lat);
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

/// Relaxed (free) wake: polylines shed from the trailing-element corners.
#[derive(Clone, Debug, Default)]
pub struct FreeWake {
    pub lines: Vec<Vec<Vec3>>,
    /// per element: (line of corner A, line of corner B) for trailing elements
    pub legs: Vec<Option<(usize, usize)>>,
    /// direction of the semi-infinite tail of every line (the freestream
    /// direction the wake was relaxed in)
    pub dir: Vec3,
}

/// Settings of a relaxed-wake solve (`evaluator::WakeModel::Relaxed`).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct WakeSettings {
    /// relaxation steps at most (each re-builds and re-factors the matrix)
    pub max_iter: usize,
    /// stop when the max node displacement / `c_ref` and the relative
    /// circulation change are both below this
    pub tol: f64,
    /// segments per wake line
    pub nseg: usize,
    /// under-relaxation of the node update (1 = move fully onto the new streamline)
    pub relax: f64,
    /// wake length, m
    pub length: f64,
    /// reference chord for the displacement residual, m
    pub c_ref: f64,
}

impl<'a> VlmSystem<'a> {
    /// Velocity of element j without its trailing legs.
    fn element_core(&self, j: usize, p: Vec3, rc: f64) -> Vec3 {
        let lat = &self.lat;
        let pj = &lat.mesh.panels[j];
        let (va, vb) = (pj.va, pj.vb);
        if !lat.rings {
            return segment(p, va, vb, rc);
        }
        match lat.next[j] {
            Some(k) => {
                let (na, nb) = (lat.mesh.panels[k].va, lat.mesh.panels[k].vb);
                segment(p, va, vb, rc) + segment(p, vb, nb, rc) + segment(p, nb, na, rc) + segment(p, na, va, rc)
            }
            None => {
                let [la, ta, tb, lb] = pj.nodes;
                let ca = ta + (ta - la) * 0.25;
                let cb = tb + (tb - lb) * 0.25;
                segment(p, va, vb, rc) + segment(p, vb, cb, rc) + segment(p, ca, va, rc)
            }
        }
    }

    fn corners(&self, j: usize) -> (Vec3, Vec3) {
        let pj = &self.lat.mesh.panels[j];
        if !self.lat.rings {
            return (pj.va, pj.vb);
        }
        let [la, ta, tb, lb] = pj.nodes;
        (ta + (ta - la) * 0.25, tb + (tb - lb) * 0.25)
    }

    fn polyline(&self, line: &[Vec3], dir: Vec3, p: Vec3, rc: f64) -> Vec3 {
        let mut v = Vec3::ZERO;
        for w in line.windows(2) {
            v += segment(p, w[0], w[1], rc);
        }
        if let Some(last) = line.last() {
            v += semi_infinite(p, *last, dir, rc);
        }
        v
    }

    fn with_ground(&self, p: Vec3, f: impl Fn(Vec3) -> Vec3) -> Vec3 {
        self.lat.with_ground_fn(p, f)
    }

    /// Segment lengths along a wake line (geometric, fine near the trailing edge).
    fn wake_segments(length: f64, nseg: usize) -> Vec<f64> {
        let nseg = nseg.max(2);
        let r: f64 = 1.15;
        let tot: f64 = (0..nseg).map(|k| r.powi(k as i32)).sum();
        (0..nseg).map(|k| length * r.powi(k as i32) / tot).collect()
    }

    /// Straight wake lines along `dir` from the trailing-element corners.
    pub fn rigid_wake(&self, dir: Vec3, length: f64, nseg: usize) -> FreeWake {
        let mesh = self.lat.mesh;
        let n = mesh.panels.len();
        let tol = 1e-9 * length.max(1e-9);
        let mut starts: Vec<Vec3> = Vec::new();
        let mut legs = vec![None; n];
        for (j, leg) in legs.iter_mut().enumerate() {
            if self.lat.next[j].is_none() {
                let (a, b) = self.corners(j);
                let mut idx = |p: Vec3| -> usize {
                    if let Some(i) = starts.iter().position(|q| (*q - p).norm() < tol) {
                        i
                    } else {
                        starts.push(p);
                        starts.len() - 1
                    }
                };
                let ia = idx(a);
                let ib = idx(b);
                *leg = Some((ia, ib));
            }
        }
        let seg_len = Self::wake_segments(length, nseg);
        let lines = starts
            .iter()
            .map(|s| {
                let mut l = vec![*s];
                for d in &seg_len {
                    let last = *l.last().unwrap();
                    l.push(last + dir * *d);
                }
                l
            })
            .collect();
        FreeWake { lines, legs, dir }
    }

    /// Influence matrix with the trailing legs replaced by the wake lines of `fw`.
    fn wake_matrix(&self, fw: &FreeWake) -> DenseMatrix {
        let mesh = self.lat.mesh;
        let n = mesh.panels.len();
        let mut a = DenseMatrix::zeros(n, n);
        a.fill_columns_par(|j, col| {
            let src_wing = mesh.panels[j].wing;
            let rc_same = self.lat.rc;
            let rc_cross = self.lat.source_cross_core(j);
            let leg_j = fw.legs[j];
            for (i, v) in col.iter_mut().enumerate() {
                let p = &mesh.panels[i];
                let rc = if src_wing == p.wing { rc_same } else { rc_cross };
                let vel = self.with_ground(p.ctrl, |x| {
                    let mut w = self.element_core(j, x, rc);
                    if let Some((la, lb)) = leg_j {
                        w += self.polyline(&fw.lines[lb], fw.dir, x, rc) - self.polyline(&fw.lines[la], fw.dir, x, rc);
                    }
                    w
                });
                *v = vel.dot(p.normal);
            }
        });
        a
    }

    /// Solve with a relaxed wake for one freestream `vinf` and body rates
    /// `omega` using an exact Sherman-Morrison-Woodbury low-rank update:
    /// the invariant wing-body matrix `A_0` is factored ONCE, and each wake
    /// relaxation iteration updates ONLY the `N_te` trailing-wake columns
    /// via a tiny `N_te x N_te` capacitance solve (exact to ~1e-14, 5-25x faster).
    pub fn solve_free_wake(&self, vinf: Vec3, omega: Vec3, ws: &WakeSettings, prog: &Progress) -> Result<(Vec<f64>, FreeWake, WakeReport), PlaneError> {
        let mesh = self.lat.mesh;
        let n = mesh.panels.len();
        let dir = vinf.normalized();
        let seg_len = Self::wake_segments(ws.length, ws.nseg);
        let mut fw = self.rigid_wake(dir, ws.length, ws.nseg);
        let rhs0: Vec<f64> = mesh.panels.iter().map(|p| -(vinf - omega.cross(p.ctrl - self.cog)).dot(p.normal)).collect();
        let c_ref = ws.c_ref.max(1e-12);
        let relax = ws.relax;

        // Identify the trailing-edge columns whose wake legs move during relaxation
        let te_cols: Vec<usize> = (0..n).filter(|&j| fw.legs[j].is_some()).collect();
        let m_te = te_cols.len();

        // Build and factor the invariant wing-body base matrix A_0 ONCE
        let mut a0 = DenseMatrix::zeros(n, n);
        a0.fill_columns_par(|j, col| {
            let src_wing = mesh.panels[j].wing;
            let rc_same = self.lat.rc;
            let rc_cross = self.lat.source_cross_core(j);
            for (i, v) in col.iter_mut().enumerate() {
                let p = &mesh.panels[i];
                let rc = if src_wing == p.wing { rc_same } else { rc_cross };
                *v = self.with_ground(p.ctrl, |x| self.element_core(j, x, rc)).dot(p.normal);
            }
        });
        let lu0 = Lu::factor_with(a0, prog)?;
        let mut g0 = rhs0.clone();
        lu0.solve(&mut g0);

        let mut gamma = vec![0.0; n];
        let mut rep = WakeReport { relaxed: true, ..Default::default() };
        for it in 0..=ws.max_iter {
            prog.check()?;
            prog.stage(format!("Free wake iteration {}/{}", it, ws.max_iter));
            let g = if m_te == 0 {
                g0.clone()
            } else {
                // Build ONLY the N x N_te wake-leg delta columns W
                let mut z = DenseMatrix::zeros(n, m_te);
                z.data.par_chunks_mut(n).enumerate().for_each(|(c_idx, col)| {
                    let j = te_cols[c_idx];
                    let src_wing = mesh.panels[j].wing;
                    let rc_same = self.lat.rc;
                    let rc_cross = self.lat.source_cross_core(j);
                    let (la, lb) = fw.legs[j].unwrap();
                    for (i, v) in col.iter_mut().enumerate() {
                        let p = &mesh.panels[i];
                        let rc = if src_wing == p.wing { rc_same } else { rc_cross };
                        let vel = self.with_ground(p.ctrl, |x| {
                            self.polyline(&fw.lines[lb], fw.dir, x, rc) - self.polyline(&fw.lines[la], fw.dir, x, rc)
                        });
                        *v = vel.dot(p.normal);
                    }
                });
                // Solve A_0 Z = W against the cached base LU
                lu0.solve_many(&mut z);
                // Capacitance matrix C = I + E^T Z (size N_te x N_te)
                let mut cap = DenseMatrix::zeros(m_te, m_te);
                for cj in 0..m_te {
                    let zcol = z.col(cj);
                    for ci in 0..m_te {
                        let diag = if ci == cj { 1.0 } else { 0.0 };
                        cap.set(ci, cj, diag + zcol[te_cols[ci]]);
                    }
                }
                let mut y: Vec<f64> = te_cols.iter().map(|&j| g0[j]).collect();
                if let Ok(lu_c) = Lu::factor(cap) {
                    lu_c.solve(&mut y);
                    let mut g = g0.clone();
                    for (cj, &yj) in y.iter().enumerate() {
                        if yj != 0.0 {
                            let zcol = z.col(cj);
                            for i in 0..n {
                                g[i] -= zcol[i] * yj;
                            }
                        }
                    }
                    g
                } else {
                    // Fallback to full solve if capacitance is singular
                    let lu = Lu::factor_with(self.wake_matrix(&fw), prog)?;
                    let mut g = rhs0.clone();
                    lu.solve(&mut g);
                    g
                }
            };
            if it > 0 {
                let gmax = g.iter().fold(0.0f64, |a, x| a.max(x.abs())).max(1e-300);
                rep.circulation = g.iter().zip(&gamma).fold(0.0f64, |a, (x, y)| a.max((x - y).abs())) / gmax;
            }
            gamma = g;
            rep.iterations = it;
            if it > 0 && rep.displacement < ws.tol && rep.circulation < ws.tol {
                rep.converged = true;
                break;
            }
            if it == ws.max_iter {
                break;
            }
            // net circulation of each wake line
            let lines = &fw.lines;
            let mut lg = vec![0.0; lines.len()];
            for (j, &gj) in gamma[..n].iter().enumerate() {
                if let Some((la, lb)) = fw.legs[j] {
                    lg[lb] += gj;
                    lg[la] -= gj;
                }
            }
            let induced = |x: Vec3| -> Vec3 {
                self.with_ground(x, |y| {
                    let mut v = Vec3::ZERO;
                    for (j, &gj) in gamma[..n].iter().enumerate() {
                        if gj != 0.0 {
                            v += self.element_core(j, y, self.lat.rc) * gj;
                        }
                    }
                    for (l, g) in lines.iter().zip(&lg) {
                        if *g != 0.0 {
                            v += self.polyline(l, dir, y, self.lat.rc) * *g;
                        }
                    }
                    v
                })
            };
            let new_lines: Vec<Vec<Vec3>> = lines
                .par_iter()
                .map(|l| {
                    let mut out = vec![l[0]];
                    for (k, d) in seg_len.iter().enumerate() {
                        let v = vinf - omega.cross(l[k] - self.cog) + induced(l[k]);
                        let step = *out.last().unwrap() + v.normalized() * *d;
                        out.push(l[k + 1] * (1.0 - relax) + step * relax);
                    }
                    out
                })
                .collect();
            let disp = new_lines.iter().zip(lines).flat_map(|(a, b)| a.iter().zip(b).map(|(p, q)| (*p - *q).norm())).fold(0.0f64, f64::max) / c_ref;
            rep.displacement = if disp.is_finite() { disp } else { f64::MAX };
            fw.lines = new_lines;
            prog.set((it + 1) as f64 / (ws.max_iter + 1) as f64);
        }
        if !rep.circulation.is_finite() {
            rep.circulation = f64::MAX;
        }
        Ok((gamma, fw, rep))
    }

    /// A system whose wake is frozen in the shape `fw`: the matrix with
    /// those wake lines, factored once, and its six unit solutions, so that
    /// perturbations about a relaxed reference state superpose.
    pub fn frozen(&self, fw: &FreeWake, prog: &Progress) -> Result<VlmSystem<'a>, PlaneError> {
        let lu = Lu::factor_with(self.wake_matrix(fw), prog)?;
        let mut rhs = unit_rhs(self.lat.mesh, self.cog, &self.body_segs, self.lat.beta, self.lat.ground);
        lu.solve_many(&mut rhs);
        let unit = std::array::from_fn(|k| rhs.col(k).to_vec());
        Ok(VlmSystem {
            lat: self.lat.clone(),
            cog: self.cog,
            unit,
            bind_v: self.bind_v.clone(),
            body_segs: self.body_segs.clone(),
            report: SolveReport::default(),
        })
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
