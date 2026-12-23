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

use crate::avl::body::Inside;
use crate::mesh::{Mesh, PanelKind};
use crate::PlaneError;
use foiley_core::linalg::{diagnose, DenseMatrix, Diagnostics, FnRows, Lu, SolveReport};
use foiley_core::{Progress, Vec3};
use rayon::prelude::*;
use std::f64::consts::PI;

mod free_wake;
mod lattice;

pub use crate::evaluator::WakeReport;
pub(crate) use lattice::foreign_core;
pub use free_wake::{FreeWake, RelaxedWake, WakeSettings};
pub use lattice::{leishman_horseshoe, pg_horseshoe, segment, semi_infinite, Lattice};

/// Right-hand sides of the six unit solutions (u, v, w, p, q, r about `cog`),
/// including slender-body interference when `body_segs` is non-empty.
fn unit_rhs(cog: Vec3, body_segs: &[crate::avl::lattice::BodySegment], lat: &Lattice<'_>) -> DenseMatrix {
    let mut rhs = DenseMatrix::zeros(lat.mesh.panels.len(), 6);
    let e = [Vec3::X, Vec3::Y, Vec3::Z];
    for (i, p) in lat.mesh.panels.iter().enumerate() {
        let r = p.ctrl - cog;
        for (k, &ek) in e.iter().enumerate() {
            let vb_t = body_velocity_on(body_segs, lat, cog, p.ctrl_line(), ek, Vec3::ZERO);
            let vb_r = body_velocity_on(body_segs, lat, cog, p.ctrl_line(), Vec3::ZERO, ek);
            rhs.set(i, k, -(ek + vb_t).dot(p.normal));
            rhs.set(i, 3 + k, -(r.cross(ek) + vb_r).dot(p.normal));
        }
    }
    rhs
}

/// Velocities at every bound midpoint for each circulation set in `gammas`.
/// `velocity(j, p, core)` is the influence of element `j`; a panel's own bound
/// segment, singular at its midpoint, is left out.
fn bound_velocities<const K: usize>(
    lat: &Lattice<'_>,
    gammas: &[&[f64]; K],
    velocity: impl Fn(usize, Vec3, f64) -> Vec3 + Sync,
    prog: &Progress,
) -> Result<[Vec<Vec3>; K], PlaneError> {
    let panels = &lat.mesh.panels;
    let at: Vec<[Vec3; K]> = panels
        .par_iter()
        .enumerate()
        .map(|(i, target)| {
            let mut v = [Vec3::ZERO; K];
            if prog.is_cancelled() {
                return v;
            }
            let mid = (target.va + target.vb) * 0.5;
            for j in 0..panels.len() {
                let mut unit = velocity(j, mid, lat.collocation_core(j, i));
                if i == j {
                    unit -= lat.own_bound_velocity(j, mid);
                }
                for (vk, g) in v.iter_mut().zip(gammas) {
                    *vk += unit * g[j];
                }
            }
            v
        })
        .collect();
    prog.check()?;
    Ok(std::array::from_fn(|k| at.iter().map(|v| v[k]).collect()))
}

/// Factored VLM system: the unit solutions, the velocities they induce at the
/// bound midpoints (for the Kutta-Joukowski moments) and the slender bodies.
pub struct VlmSystem<'a> {
    pub lat: Lattice<'a>,
    pub cog: Vec3,
    /// unit solutions: u, v, w, p, q, r
    pub unit: [Vec<f64>; 6],
    /// bound-midpoint velocities of the unit solutions, bodies included
    unit_velocity: [Vec<Vec3>; 6],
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
        mesh.check_above_ground(ground)?;
        if let Some(h) = ground {
            let z_min = fuses.iter().map(|f| f.lowest_z()).fold(f64::INFINITY, f64::min);
            if z_min <= -h {
                return Err(PlaneError::Input("the fuselage must lie above the ground plane".into()));
            }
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
            for (i, v) in col.iter_mut().enumerate() {
                *v = lat.control_velocity(j, i).dot(mesh.panels[i].normal);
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
        let mut rhs = unit_rhs(cog, &body_segs, &lat);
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
        prog.set(0.9);
        let sys = Self::from_unit(lat, cog, unit, body_segs, report, |lat, j, p, rc| lat.element_velocity_with_core(j, p, false, rc), prog)?;
        prog.set(1.0);
        Ok(sys)
    }

    /// Assemble a system from its unit circulations; `velocity` is the
    /// influence of one element with the wake those circulations belong to.
    fn from_unit(
        lat: Lattice<'a>,
        cog: Vec3,
        unit: [Vec<f64>; 6],
        body_segs: Vec<crate::avl::lattice::BodySegment>,
        report: SolveReport,
        velocity: impl Fn(&Lattice<'a>, usize, Vec3, f64) -> Vec3 + Sync,
        prog: &Progress,
    ) -> Result<Self, PlaneError> {
        let gammas: [&[f64]; 6] = std::array::from_fn(|k| unit[k].as_slice());
        let mut unit_velocity = bound_velocities(&lat, &gammas, |j, p, rc| velocity(&lat, j, p, rc), prog)?;
        if !body_segs.is_empty() {
            let e = [Vec3::X, Vec3::Y, Vec3::Z];
            for (k, vel) in unit_velocity.iter_mut().enumerate() {
                let (vinf, omega) = if k < 3 { (e[k], Vec3::ZERO) } else { (Vec3::ZERO, e[k - 3]) };
                for (v, p) in vel.iter_mut().zip(&lat.mesh.panels) {
                    *v += body_velocity_on(&body_segs, &lat, cog, (p.va, p.vb), vinf, omega);
                }
            }
        }
        Ok(VlmSystem { lat, cog, unit, unit_velocity, body_segs, report })
    }

    /// Circulations for freestream `vinf` (relative air velocity) and body rates `omega`.
    pub fn solve(&self, vinf: Vec3, omega: Vec3) -> Vec<f64> {
        crate::wake::combine_unit(&self.unit, vinf, omega)
    }

    /// Loads per unit density at the state `solve(vinf, omega)` describes.
    /// O(n), plus the Trefftz-plane sum over strips.
    pub fn loads_at(&self, vinf: Vec3, omega: Vec3) -> crate::analysis::RawLoads {
        let c = [vinf.x, vinf.y, vinf.z, omega.x, omega.y, omega.z];
        let mut induced = vec![Vec3::ZERO; self.lat.mesh.panels.len()];
        for (unit, ck) in self.unit_velocity.iter().zip(c) {
            if ck != 0.0 {
                for (v, u) in induced.iter_mut().zip(unit) {
                    *v += *u * ck;
                }
            }
        }
        self.loads_from(&self.solve(vinf, omega), &induced, vinf, omega)
    }

    /// Loads per unit density of any circulation set.  O(n^2): the velocities
    /// at the bound midpoints are summed anew.  Use [`Self::loads_at`] for the
    /// system's own solutions.
    pub fn loads(&self, gamma: &[f64], vinf: Vec3, omega: Vec3) -> crate::analysis::RawLoads {
        let Ok([induced]) = self.velocities_of(gamma, vinf, omega, |j, p, rc| self.lat.element_velocity_with_core(j, p, false, rc), &Progress::none()) else {
            unreachable!("only a cancelled Progress stops the sum")
        };
        self.loads_from(gamma, &induced, vinf, omega)
    }

    /// Bound-midpoint velocities of one circulation set, bodies included.
    fn velocities_of(&self, gamma: &[f64], vinf: Vec3, omega: Vec3, velocity: impl Fn(usize, Vec3, f64) -> Vec3 + Sync, prog: &Progress) -> Result<[Vec<Vec3>; 1], PlaneError> {
        let mut induced = bound_velocities(&self.lat, &[gamma], velocity, prog)?;
        for (v, p) in induced[0].iter_mut().zip(&self.lat.mesh.panels) {
            *v += body_velocity_on(&self.body_segs, &self.lat, self.cog, (p.va, p.vb), vinf, omega);
        }
        Ok(induced)
    }

    /// Loads of circulations `gamma` with the velocities `induced` at the
    /// bound midpoints.  The induced velocity enters the moment only: the
    /// induced force comes from the Trefftz plane.
    fn loads_from(&self, gamma: &[f64], induced: &[Vec3], vinf: Vec3, omega: Vec3) -> crate::analysis::RawLoads {
        let mesh = self.lat.mesh;
        let bound = self.lat.bound_circulation(gamma);
        let sg = self.lat.strip_circulation(gamma);
        let wdir = vinf.normalized();
        let mut panel_force = vec![Vec3::ZERO; mesh.panels.len()];
        let mut force = Vec3::ZERO;
        let mut moment = Vec3::ZERO;
        let mut near_force = Vec3::ZERO;
        for (j, p) in mesh.panels.iter().enumerate() {
            let arm = (p.va + p.vb) * 0.5 - self.cog;
            let vortex = (p.vb - p.va) * bound[j];
            let vloc = vinf - omega.cross(arm);
            let f = vloc.cross(vortex);
            panel_force[j] = f;
            force += f;
            let f_near = (vloc + induced[j]).cross(vortex);
            near_force += f_near;
            moment += arm.cross(f_near);
        }
        if !self.body_segs.is_empty() {
            let (fb, mb) = crate::avl::lattice::slender_body_loads(&self.body_segs, self.cog, vinf, omega);
            force += fb;
            moment += mb;
        }
        // Trefftz-plane induced velocities at the strip trailing edges
        let lines = trefftz_lines(mesh, &sg);
        let (strips, carry) = lines.split_at(mesh.strips.len());
        let velocity = |t: &TrefftzLine| trefftz_strip_velocity(&lines, t, wdir, self.lat.ground);
        let tre: Vec<Vec3> = strips.par_iter().map(velocity).collect();
        let carry: Vec<_> = carry.iter().map(|t| (t.a, t.b, t.gamma, velocity(t))).collect();
        let raw = crate::analysis::RawLoads::from_parts(mesh, panel_force, force, moment, sg, tre, vinf, &carry);
        crate::analysis::RawLoads { near_force, ..raw }
    }
}

/// Velocity the slender bodies induce at `p`.
fn body_velocity(segs: &[crate::avl::lattice::BodySegment], lat: &Lattice<'_>, cog: Vec3, p: Vec3, vinf: Vec3, omega: Vec3) -> Vec3 {
    crate::avl::lattice::slender_body_velocity(segs, cog, lat.beta, lat.ground.map(|h| (1.0, -h)), p, vinf, omega, Inside::Undisturbed)
}

/// Velocity the slender bodies induce on a panel, averaged over the line from
/// `a` to `b` across it.  The crossflow drops at a body's side, so a sample at
/// the middle would let the lift jump when that side passes the middle.
fn body_velocity_on(segs: &[crate::avl::lattice::BodySegment], lat: &Lattice<'_>, cog: Vec3, (a, b): (Vec3, Vec3), vinf: Vec3, omega: Vec3) -> Vec3 {
    const SAMPLES: usize = 8;
    let (middle, width) = ((a + b) * 0.5, (b - a).norm());
    let near = segs.iter().any(|s| (middle.y - s.mid.y).hypot(middle.z - s.mid.z) < s.radius1.max(s.radius2) + width);
    if !near {
        return body_velocity(segs, lat, cog, middle, vinf, omega);
    }
    let at = |k: usize| body_velocity(segs, lat, cog, a.lerp(b, (k as f64 + 0.5) / SAMPLES as f64), vinf, omega);
    (0..SAMPLES).fold(Vec3::ZERO, |v, k| v + at(k)) / SAMPLES as f64
}

/// The trailing edge of a strip (or a carry-through across a fuselage) in the
/// Trefftz plane: it sheds +`gamma` at `b` and -`gamma` at `a`.
#[derive(Clone, Copy, Debug)]
pub struct TrefftzLine {
    pub a: Vec3,
    pub b: Vec3,
    pub gamma: f64,
    /// `WingMesh::component` of its wing
    pub component: Option<usize>,
}

/// The lines of strip circulations `sg`: one per strip, then the fuselage
/// carry-throughs (`Mesh::carry`).
pub fn trefftz_lines(mesh: &Mesh, sg: &[f64]) -> Vec<TrefftzLine> {
    let strips = mesh.strips.iter().zip(sg).map(|(s, &gamma)| TrefftzLine { a: s.te_a, b: s.te_b, gamma, component: mesh.component(s.wing) });
    let carry = mesh.carry.iter().map(|&(l, r)| TrefftzLine {
        a: mesh.strips[l].te_b,
        b: mesh.strips[r].te_a,
        gamma: 0.5 * (sg[l] + sg[r]),
        component: mesh.component(mesh.strips[l].wing),
    });
    strips.chain(carry).collect()
}

/// `f(a, b, sign)` for a line and its ground image.
pub(crate) fn with_ground_image(a: Vec3, b: Vec3, ground: Option<f64>, mut f: impl FnMut(Vec3, Vec3, f64)) {
    f(a, b, 1.0);
    if let Some(h) = ground {
        let mir = |p: Vec3| Vec3::new(p.x, p.y, -p.z - 2.0 * h);
        f(mir(a), mir(b), -1.0);
    }
}

/// Half the Trefftz-plane induced velocity (= the velocity the trailing
/// vortex sheet induces at the lifting line) at point `m`, for strip
/// circulations `sg`, with the wake aligned with the wind `w`.
pub fn trefftz_velocity(mesh: &Mesh, sg: &[f64], m: Vec3, w: Vec3, ground: Option<f64>) -> Vec3 {
    let mut v = Vec3::ZERO;
    for l in trefftz_lines(mesh, sg) {
        with_ground_image(l.a, l.b, ground, |a, b, sign| v += point_velocity(a, b, l.gamma * sign, m, w));
    }
    v
}

/// Half the velocity at `m` of a line's two vortices, infinite along `w`.
fn point_velocity(a: Vec3, b: Vec3, g: f64, m: Vec3, w: Vec3) -> Vec3 {
    let at = |c: Vec3| {
        let r = (m - c) - w * (m - c).dot(w);
        let r2 = r.norm2();
        if r2 > 1e-16 { w.cross(r) * (0.5 * g / (2.0 * PI * r2)) } else { Vec3::ZERO }
    };
    at(b) - at(a)
}

/// Half the velocity of a line's two vortices, averaged over the target line
/// `t`; the vortices are smoothed over half their own strip's width.
fn mean_velocity(a: Vec3, b: Vec3, g: f64, t: &TrefftzLine, w: Vec3) -> Vec3 {
    let proj = |p: Vec3| p - w * p.dot(w);
    let d = proj(t.b - t.a);
    let len = d.norm();
    let core = 0.5 * proj(b - a).norm();
    if len < 1e-12 || core < 1e-12 {
        return point_velocity(a, b, g, (t.a + t.b) * 0.5, w);
    }
    let e = d / len;
    // mean of r / (r^2 + core^2) along the target
    let at = |c: Vec3| {
        let r0 = proj(t.a - c);
        let u0 = r0.dot(e);
        let u1 = u0 + len;
        let normal = r0 - e * u0;
        let h2 = normal.norm2() + core * core;
        let h = h2.sqrt();
        let mean = e * (0.5 * ((u1 * u1 + h2) / (u0 * u0 + h2)).ln()) + normal * (((u1 / h).atan() - (u0 / h).atan()) / h);
        w.cross(mean) * (0.5 * g / (2.0 * PI * len))
    };
    at(b) - at(a)
}

/// Half the Trefftz-plane velocity of all `lines` on one of them.
///
/// Vortices of the target's own surface act at its midpoint, half a strip from
/// the nearest.  A wake of another surface can cross the target anywhere, and
/// there a midpoint sample gave spikes in the induced drag that moved with the
/// mesh, so its velocity is averaged over the target strip.
pub fn trefftz_strip_velocity(lines: &[TrefftzLine], target: &TrefftzLine, w: Vec3, ground: Option<f64>) -> Vec3 {
    let mid = (target.a + target.b) * 0.5;
    let mut v = Vec3::ZERO;
    for l in lines.iter().filter(|l| l.gamma != 0.0) {
        let own = l.component == target.component;
        with_ground_image(l.a, l.b, ground, |a, b, sign| {
            v += if own { point_velocity(a, b, l.gamma * sign, mid, w) } else { mean_velocity(a, b, l.gamma * sign, target, w) };
        });
    }
    v
}
