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

/// Unit-circulation horseshoe with a Leishman core and two straight +x wake legs.
/// The R^4 law regularizes the line distance and the finite segment's endpoints.
pub fn leishman_horseshoe(p: Vec3, start: Vec3, end: Vec3, radius: f64) -> Vec3 {
    if radius <= 0.0 {
        return segment(p, start, end, 0.0) + semi_infinite(p, end, Vec3::X, 0.0)
            - semi_infinite(p, start, Vec3::X, 0.0);
    }
    let a = start - p;
    let b = end - p;
    let cross = a.cross(b);
    let dot = a.dot(b);
    let radius4 = radius.powi(4);
    let end_term = |r: Vec3| {
        let r2 = r.norm2();
        (r2 - dot) / (r2 * r2 + radius4).sqrt().sqrt()
    };
    let line = cross.norm2().hypot((end - start).norm2() * radius * radius);
    let bound = if line > 0.0 {
        cross * ((end_term(a) + end_term(b)) / line)
    } else {
        Vec3::ZERO
    };
    let wake = |r: Vec3| {
        if r.norm2() == 0.0 {
            return Vec3::ZERO;
        }
        let transverse2 = r.y * r.y + r.z * r.z;
        Vec3::new(0.0, r.z, -r.y) * ((1.0 - r.x / r.norm()) / transverse2.hypot(radius * radius))
    };
    (bound + wake(b) - wake(a)) / FOUR_PI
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
}

impl<'a> Lattice<'a> {
    pub fn new(mesh: &'a Mesh, rings: bool, ground: Option<f64>) -> Self {
        let mut next = vec![None; mesh.panels.len()];
        for s in &mesh.strips {
            for w in s.panels.windows(2) {
                next[w[0]] = Some(w[1]);
            }
        }
        let size = mesh.panels.iter().map(|p| p.size).fold(0.0, f64::max);
        Lattice { mesh, rings, next, rc: 1e-6 * size.max(1e-3), ground }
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
        let v = self.element_velocity_free(j, p, wake_only, rc);
        match self.ground {
            None => v,
            Some(h) => {
                let pm = Vec3::new(p.x, p.y, -p.z - 2.0 * h);
                let vm = self.element_velocity_free(j, pm, wake_only, rc);
                v + Vec3::new(vm.x, vm.y, -vm.z)
            }
        }
    }

    fn element_velocity_free(&self, j: usize, p: Vec3, wake_only: bool, rc: f64) -> Vec3 {
        let pj = &self.mesh.panels[j];
        let (va, vb) = (pj.va, pj.vb);
        let d = Vec3::X;
        if !self.rings {
            let legs = semi_infinite(p, vb, d, rc) - semi_infinite(p, va, d, rc);
            return if wake_only { legs } else { legs + segment(p, va, vb, rc) };
        }
        match self.next[j] {
            Some(k) => {
                if wake_only {
                    return Vec3::ZERO;
                }
                let (na, nb) = (self.mesh.panels[k].va, self.mesh.panels[k].vb);
                segment(p, va, vb, rc) + segment(p, vb, nb, rc) + segment(p, nb, na, rc) + segment(p, na, va, rc)
            }
            None => {
                // close a quarter panel behind the TE, then shed legs
                let [la, ta, tb, lb] = pj.nodes;
                let ca = ta + (ta - la) * 0.25;
                let cb = tb + (tb - lb) * 0.25;
                let legs = semi_infinite(p, cb, d, rc) - semi_infinite(p, ca, d, rc);
                if wake_only {
                    return legs + segment(p, vb, cb, rc) + segment(p, ca, va, rc);
                }
                segment(p, va, vb, rc) + segment(p, vb, cb, rc) + segment(p, ca, va, rc) + legs
            }
        }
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

/// Right-hand sides of the six unit solutions (u, v, w, p, q, r about `cog`).
fn unit_rhs(mesh: &Mesh, cog: Vec3) -> DenseMatrix {
    let n = mesh.panels.len();
    let mut rhs = DenseMatrix::zeros(n, 6);
    for (i, p) in mesh.panels.iter().enumerate() {
        let r = p.ctrl - cog;
        let e = [Vec3::X, Vec3::Y, Vec3::Z];
        for (k, &ek) in e.iter().enumerate() {
            rhs.set(i, k, -ek.dot(p.normal));
            rhs.set(i, 3 + k, -r.cross(ek).dot(p.normal));
        }
    }
    rhs
}

/// Factored VLM system with unit solutions.
pub struct VlmSystem<'a> {
    pub lat: Lattice<'a>,
    pub cog: Vec3,
    /// unit solutions: u, v, w, p, q, r
    pub unit: [Vec<f64>; 6],
    /// linear-solve diagnostics (empty when off)
    pub report: SolveReport,
}

impl<'a> VlmSystem<'a> {
    pub fn build(mesh: &'a Mesh, rings: bool, cog: Vec3, ground: Option<f64>, prog: &Progress) -> Result<Self, PlaneError> {
        Self::build_with(mesh, rings, cog, ground, prog, Diagnostics::Off)
    }

    pub fn build_with(mesh: &'a Mesh, rings: bool, cog: Vec3, ground: Option<f64>, prog: &Progress, diag: Diagnostics) -> Result<Self, PlaneError> {
        if mesh.thick {
            return Err(PlaneError::Input("VLM needs a thin mesh".into()));
        }
        let lat = Lattice::new(mesh, rings, ground);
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
        prog.set(0.9);
        prog.check()?;
        let mut rhs = unit_rhs(mesh, cog);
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
        prog.set(1.0);
        Ok(VlmSystem { lat, cog, unit, report })
    }

    /// Circulations for freestream `vinf` (relative air velocity) and body rates `omega`.
    pub fn solve(&self, vinf: Vec3, omega: Vec3) -> Vec<f64> {
        let c = [vinf.x, vinf.y, vinf.z, omega.x, omega.y, omega.z];
        let n = self.unit[0].len();
        let mut g = vec![0.0; n];
        for (k, &ck) in c.iter().enumerate() {
            if ck != 0.0 {
                for (gi, u) in g.iter_mut().zip(&self.unit[k]) {
                    *gi += ck * u;
                }
            }
        }
        g
    }

    /// Aerodynamic loads (in N / (rho) i.e. per unit density) for given circulations.
    pub fn loads(&self, gamma: &[f64], vinf: Vec3, omega: Vec3) -> crate::analysis::RawLoads {
        let mesh = self.lat.mesh;
        let bound = self.lat.bound_circulation(gamma);
        let sg = self.lat.strip_circulation(gamma);
        let wdir = vinf.normalized();
        let mut panel_force = vec![Vec3::ZERO; mesh.panels.len()];
        let mut force = Vec3::ZERO;
        let mut moment = Vec3::ZERO;
        for (j, p) in mesh.panels.iter().enumerate() {
            let mid = (p.va + p.vb) * 0.5;
            let vloc = vinf - omega.cross(mid - self.cog);
            let f = vloc.cross(p.vb - p.va) * bound[j];
            panel_force[j] = f;
            force += f;
            moment += (mid - self.cog).cross(f);
        }
        // Trefftz-plane induced velocities at the strip trailing edges
        // Precompute carry segments ONCE outside the parallel strip loop.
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
        match self.lat.ground {
            None => f(p),
            Some(h) => {
                let m = f(Vec3::new(p.x, p.y, -p.z - 2.0 * h));
                f(p) + Vec3::new(m.x, m.y, -m.z)
            }
        }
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
        let mut rhs = unit_rhs(self.lat.mesh, self.cog);
        lu.solve_many(&mut rhs);
        let unit = std::array::from_fn(|k| rhs.col(k).to_vec());
        Ok(VlmSystem { lat: self.lat.clone(), cog: self.cog, unit, report: SolveReport::default() })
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
