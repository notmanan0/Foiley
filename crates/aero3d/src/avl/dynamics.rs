//! Full coupled 12-state AVL flight dynamics (`MODE` & `TIME`):
//! state vector `x = [u, w, q, theta, v, p, r, phi, x_e, y_e, z_e, psi]`,
//! supporting non-level trimmed attitudes (`theta0`, `phi0`, steady turns),
//! full eigenmode decomposition, multi-case root locus, and coupled 12-state
//! RK4 linear time-domain simulation with multi-control input schedules.

use crate::avl::lattice::AvlLattice;
use crate::avl::model::{LumpedMass, RunCase, SymFlag};
use crate::avl::solver::{AvlState, AvlSystem};
use crate::stability::classify;
use foiley_core::linalg::eigen;
use foiley_core::vec3::Mat3;
use foiley_core::Vec3;
use serde::{Deserialize, Serialize};
use std::f64::consts::PI;

/// Full 12-state linearized dynamics system matching AVL's `.sys` / `MODE` format.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct AvlDynamics {
    /// 12×12 coupled state matrix `A` for `[u, w, q, theta, v, p, r, phi, x, y, z, psi]`
    pub a_12: [[f64; 12]; 12],
    /// 12×N_ctrl control matrix `B` (columns correspond to `control_names`, units per degree)
    pub b_12: Vec<[f64; 12]>,
    pub control_names: Vec<String>,
    /// Eigenvalues `(re, im)` of the 8-state dynamic core `[u, w, q, theta, v, p, r, phi]`
    pub modes: Vec<AvlMode>,
    /// Trim velocity (m/s), and pitch and bank of the stability axes (rad)
    pub v0: f64,
    pub theta0_rad: f64,
    pub phi0_rad: f64,
}

#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct AvlMode {
    pub re: f64,
    pub im: f64,
    pub frequency_hz: f64,
    pub damping_ratio: f64,
    pub period_s: Option<f64>,
    pub half_life_s: Option<f64>,
    pub label: String,
}

/// The aircraft as a rigid body in the axes `x` forward, `y` right, `z` down
/// that are fixed to it, `x` along the trimmed flow (the stability axes of the
/// trimmed state).
struct RigidBody<'a> {
    sys: &'a AvlSystem,
    case: &'a RunCase,
    trim: &'a AvlState,
    /// The axes above in geometry axes (`x` aft, `y` right, `z` up)
    axes: [Vec3; 3],
    /// Mass and moments of inertia with those of the air that moves along,
    /// and their inverses
    mass: Mat3,
    mass_inv: Mat3,
    inertia: Mat3,
    inertia_inv: Mat3,
    /// Reference area, chord and span in metres
    area: f64,
    chord: f64,
    span: f64,
    /// Freestream direction of the trimmed state, in geometry axes
    stream: Vec3,
}

impl<'a> RigidBody<'a> {
    fn new(sys: &'a AvlSystem, case: &'a RunCase, m: LumpedMass, trim: &'a AvlState) -> Result<Self, String> {
        let (sa, ca) = trim.alpha_deg.to_radians().sin_cos();
        let axes = [Vec3::new(-ca, 0.0, -sa), Vec3::Y, Vec3::new(sa, 0.0, -ca)];
        // moments of inertia and minus the products, in geometry axes
        let tensor = [[m.ixx, -m.ixy, -m.ixz], [-m.ixy, m.iyy, -m.iyz], [-m.ixz, -m.iyz, m.izz]];
        let (air_mass, air_inertia) = apparent_mass(&sys.lat, case.lunit);
        let sum = |own: [[f64; 3]; 3], air: Mat3| Mat3(std::array::from_fn(|r| std::array::from_fn(|c| own[r][c] + case.density * air.0[r][c])));
        let mass = rotated(&sum([[m.mass, 0.0, 0.0], [0.0, m.mass, 0.0], [0.0, 0.0, m.mass]], air_mass), &axes);
        let inertia = rotated(&sum(tensor, air_inertia), &axes);
        let l = case.lunit;
        Ok(RigidBody {
            sys,
            case,
            trim,
            axes,
            mass_inv: inverse(&mass).ok_or("AVL MODE: the mass matrix is singular")?,
            inertia_inv: inverse(&inertia).ok_or("AVL MODE: the moments of inertia do not belong to a solid body")?,
            mass,
            inertia,
            area: sys.lat.sref * l * l,
            chord: sys.lat.cref * l,
            span: sys.lat.bref * l,
            stream: sys.flow_vectors(trim).0,
        })
    }

    fn to_geometry(&self, v: Vec3) -> Vec3 {
        self.axes[0] * v.x + self.axes[1] * v.y + self.axes[2] * v.z
    }

    fn to_stability(&self, v: Vec3) -> Vec3 {
        Vec3::new(self.axes[0].dot(v), self.axes[1].dot(v), self.axes[2].dot(v))
    }

    /// Linear and angular acceleration at the velocity `v` and the rates `w`
    /// in still air, without gravity.
    fn accelerations(&self, v: Vec3, w: Vec3, controls: &[f64]) -> (Vec3, Vec3) {
        let speed = v.norm();
        let stream = self.to_geometry(v) * (-1.0 / speed);
        let alpha = stream.z.atan2(stream.x);
        let (sa, ca) = alpha.sin_cos();
        // rates about the stability axes of this angle of attack
        let turn = self.to_geometry(w);
        let (p_body, r_body) = (-turn.x, -turn.z);
        let state = AvlState {
            alpha_deg: alpha.to_degrees(),
            beta_deg: (-stream.y).clamp(-1.0, 1.0).asin().to_degrees(),
            pb2v: (p_body * ca + r_body * sa) * self.span / (2.0 * speed),
            qc2v: turn.y * self.chord / (2.0 * speed),
            rb2v: (r_body * ca - p_body * sa) * self.span / (2.0 * speed),
            controls: controls.to_vec(),
            designs: self.trim.designs.clone(),
        };
        let sol = self.sys.evaluate(&state);
        let qs = 0.5 * self.case.density * speed * speed * self.area;
        let mut force = Vec3::new(-sol.cx, sol.cy, -sol.cz) * qs;
        let mut moment = Vec3::new(-sol.cl_body * self.span, sol.cm_body * self.chord, -sol.cn_body * self.span) * qs;
        // viscous additions of the run case, with AVL's signs: they act on the
        // changes of the flow along x and z
        let v0 = self.case.velocity;
        let change = stream * (speed / v0) - self.stream;
        let qs0 = 0.5 * self.case.density * v0 * v0 * self.area;
        let [cl_a, cl_u, cm_a, cm_u] = self.case.visc;
        force.z += qs0 * (cl_a * change.z - cl_u * change.x);
        moment.y += qs0 * self.chord * (cm_a * change.z - cm_u * change.x);
        let (force, moment) = (self.to_stability(force), self.to_stability(moment));
        (
            self.mass_inv.mul_vec(force - w.cross(self.mass.mul_vec(v))),
            self.inertia_inv.mul_vec(moment - w.cross(self.inertia.mul_vec(w))),
        )
    }
}

/// Mass and moments of inertia (about the centre of gravity) of the air that
/// the surfaces move with them, per unit density: for each strip a cylinder of
/// air on its chord, felt normal to the strip.  AVL takes the moments about
/// the origin of the geometry instead of the centre of gravity.
fn apparent_mass(lat: &AvlLattice, lunit: f64) -> (Mat3, Mat3) {
    let (mut mass, mut inertia) = (Mat3::zero(), Mat3::zero());
    let add = |m: &mut Mat3, v: Vec3, k: f64| {
        let v = [v.x, v.y, v.z];
        for (row, a) in m.0.iter_mut().zip(v) {
            for (cell, b) in row.iter_mut().zip(v) {
                *cell += k * a * b;
            }
        }
    };
    let mirror = |v: Vec3| Vec3::new(v.x, -v.y, v.z);
    for s in lat.strips.iter().filter(|s| !s.no_load) {
        let normal = Vec3::new(0.0, s.normal.y, s.normal.z).normalized();
        let half = |le: Vec3, te: Vec3| (le + te) * 0.5;
        let along = (half(s.le_b, s.te_b) - half(s.le_a, s.te_a)).normalized();
        let middle = s.c4.lerp(s.te, 1.0 / 3.0);
        let chord = s.chord * (along.y * normal.z - along.z * normal.y).abs();
        let width = (s.le_b.y - s.le_a.y).hypot(s.le_b.z - s.le_a.z);
        let m = 0.25 * PI * s.chord * width * chord;
        let twist = m * chord * chord / 64.0;
        let mut one = |normal: Vec3, along: Vec3, middle: Vec3| {
            add(&mut mass, normal, m * lunit.powi(3));
            add(&mut inertia, (middle - lat.ref_xyz).cross(normal), m * lunit.powi(5));
            add(&mut inertia, along, twist * lunit.powi(5));
        };
        one(normal, along, middle);
        if lat.iysym == SymFlag::Symmetric {
            one(mirror(normal), mirror(along), mirror(middle));
        }
    }
    (mass, inertia)
}

/// The tensor `t` in the axes `to`, given in its own axes.
fn rotated(t: &Mat3, to: &[Vec3; 3]) -> Mat3 {
    Mat3(std::array::from_fn(|r| std::array::from_fn(|c| to[r].dot(t.mul_vec(to[c])))))
}

/// Inverse of a positive definite matrix; `None` for any other.
fn inverse(m: &Mat3) -> Option<Mat3> {
    let a = &m.0;
    let minor = |r: usize, c: usize| {
        let (r1, r2, c1, c2) = ((r + 1) % 3, (r + 2) % 3, (c + 1) % 3, (c + 2) % 3);
        a[r1][c1] * a[r2][c2] - a[r1][c2] * a[r2][c1]
    };
    let det: f64 = (0..3).map(|c| a[0][c] * minor(0, c)).sum();
    let positive = a[0][0] > 0.0 && minor(2, 2) > 0.0 && det > 0.0;
    positive.then(|| Mat3(std::array::from_fn(|r| std::array::from_fn(|c| minor(c, r) / det))))
}

/// The state vector in the order of [`AvlDynamics::a_12`].
type State = [f64; 12];

/// Rates of the state that gravity and the kinematics give.
fn kinematics(x: &State, g: f64) -> State {
    let [u, w, q, theta, v, p, r, phi, _, _, _, psi] = *x;
    let (st, ct) = theta.sin_cos();
    let (sp, cp) = phi.sin_cos();
    let (sy, cy) = psi.sin_cos();
    let mut d = [0.0; 12];
    d[0] = -g * st;
    d[1] = g * ct * cp;
    d[4] = g * ct * sp;
    d[3] = q * cp - r * sp;
    d[7] = p + (q * sp + r * cp) * st / ct;
    d[11] = (q * sp + r * cp) / ct;
    // position in earth axes: north, east, down
    d[8] = u * ct * cy + v * (sp * st * cy - cp * sy) + w * (cp * st * cy + sp * sy);
    d[9] = u * ct * sy + v * (sp * st * sy + cp * cy) + w * (cp * st * sy - sp * cy);
    d[10] = -u * st + v * sp * ct + w * cp * ct;
    d
}

/// Build the full 12-state linear system `(A, B)` about the state `st` and
/// compute all dynamic eigenmodes (`MODE`).
///
/// The equations of a rigid body are linearised numerically about the trimmed
/// flight, steady turns included.  As in AVL the air the surfaces move adds to
/// the mass and the moments of inertia, and gravity is not reduced by it.
pub fn build_dynamics(sys: &AvlSystem, case: &RunCase, mass_in: LumpedMass, st: &AvlState) -> Result<AvlDynamics, String> {
    let given = |v: f64, what: &str| if v > 0.0 { Ok(v) } else { Err(format!("AVL MODE: {what} is zero; give it with a .mass or .run file or OPER's M menu")) };
    let v0 = given(case.velocity, "the velocity")?;
    given(mass_in.mass, "the aircraft mass")?;
    given(mass_in.ixx, "Ixx")?;
    given(mass_in.iyy, "Iyy")?;
    given(mass_in.izz, "Izz")?;
    let body = RigidBody::new(sys, case, mass_in, st)?;
    let (stream, omega) = sys.flow_vectors(st);
    let velocity = body.to_stability(stream * -v0);
    let turn = body.to_stability(omega * (v0 / case.lunit));

    // attitude of the stability axes
    let phi = case.bank_deg.to_radians();
    let (theta0, phi0) = match case.elevation_deg {
        // of the body axes: the direction of gravity turned into stability axes
        Some(e) => {
            let (sa, ca) = st.alpha_deg.to_radians().sin_cos();
            let (se, ce) = e.to_radians().sin_cos();
            let down = Vec3::new(-se, ce * phi.sin(), ce * phi.cos());
            let (x, z) = (down.x * ca + down.z * sa, down.z * ca - down.x * sa);
            ((-x).clamp(-1.0, 1.0).asin(), down.y.atan2(z))
        }
        // level flight: no velocity up or down
        None => ((phi.sin() * velocity.y / velocity.x).atan(), phi),
    };
    let x0: State = [velocity.x, velocity.z, turn.y, theta0, velocity.y, turn.x, turn.z, phi0, 0.0, 0.0, 0.0, 0.0];

    let accelerations = |x: &State, controls: &[f64]| -> [f64; 6] {
        let (v, w) = body.accelerations(Vec3::new(x[0], x[4], x[1]), Vec3::new(x[5], x[2], x[6]), controls);
        [v.x, v.z, w.y, v.y, w.x, w.z]
    };
    // rows of the accelerations in the state, and the states that change them
    const ROWS: [usize; 6] = [0, 1, 2, 4, 5, 6];
    let mut a = [[0.0f64; 12]; 12];
    for col in 0..12 {
        let step = match col {
            0 | 1 | 4 => 1e-4 * v0,
            2 => 1e-4 * v0 / body.chord,
            5 | 6 => 1e-4 * v0 / body.span,
            _ => 1e-5,
        };
        let moved = |h: f64| {
            let mut x = x0;
            x[col] += h;
            x
        };
        let (xp, xm) = (moved(step), moved(-step));
        let (kp, km) = (kinematics(&xp, case.gravity), kinematics(&xm, case.gravity));
        for (row, line) in a.iter_mut().enumerate() {
            line[col] = (kp[row] - km[row]) / (2.0 * step);
        }
        if ROWS.contains(&col) {
            let (fp, fm) = (accelerations(&xp, &st.controls), accelerations(&xm, &st.controls));
            for (k, &row) in ROWS.iter().enumerate() {
                a[row][col] += (fp[k] - fm[k]) / (2.0 * step);
            }
        }
    }

    // Control matrix B (12 x N_ctrl, per degree of control deflection)
    let control_names = sys.lat.control_names.clone();
    let b_12: Vec<State> = (0..control_names.len())
        .map(|k| {
            const STEP: f64 = 1e-2;
            let at = |h: f64| {
                let mut c = st.controls.clone();
                c.resize(control_names.len(), 0.0);
                c[k] += h;
                accelerations(&x0, &c)
            };
            let (fp, fm) = (at(STEP), at(-STEP));
            let mut col = [0.0; 12];
            for (i, &row) in ROWS.iter().enumerate() {
                col[row] = (fp[i] - fm[i]) / (2.0 * STEP);
            }
            col
        })
        .collect();

    // Eigenvalues of the 8×8 dynamic core
    let a8: [[f64; 8]; 8] = std::array::from_fn(|r| std::array::from_fn(|c| a[r][c]));
    let rows: Vec<Vec<f64>> = a8.iter().map(|r| r.to_vec()).collect();
    let (eigs, _) = eigen(&rows).map_err(|e| e.to_string())?;
    let named = classify(&a8, v0).map_err(|e| e.to_string())?;
    let mut modes = Vec::with_capacity(eigs.len());
    for c_eig in eigs {
        let (re, im) = (c_eig.re, c_eig.im);
        let wn = re.hypot(im);
        let zeta = if wn > 1e-12 { -re / wn } else { 0.0 };
        let freq = im.abs() / (2.0 * PI);
        let period = if im.abs() > 1e-9 { Some(2.0 * PI / im.abs()) } else { None };
        let half_life = if re.abs() > 1e-9 { Some((2.0f64.ln() / re.abs()) * if re < 0.0 { 1.0 } else { -1.0 }) } else { None };
        // `classify` names one of each conjugate pair
        let label = named
            .iter()
            .find(|n| (n.eigenvalue.re - re).abs() <= 1e-9 * wn && (n.eigenvalue.im.abs() - im.abs()).abs() <= 1e-9 * wn)
            .map_or_else(|| "Real root".to_string(), |n| n.name.clone());
        modes.push(AvlMode {
            re,
            im,
            frequency_hz: freq,
            damping_ratio: zeta,
            period_s: period,
            half_life_s: half_life,
            label,
        });
    }
    modes.sort_by(|a, b| a.re.total_cmp(&b.re));

    Ok(AvlDynamics { a_12: a, b_12, control_names, modes, v0, theta0_rad: theta0, phi0_rad: phi0 })
}

/// Coupled 12-state RK4 time-domain simulation (`TIME`) with arbitrary multi-control
/// input schedule `u_fn(t) -> &[f64]` (degrees per control).
pub fn simulate_12state(
    dyn_sys: &AvlDynamics,
    x0: [f64; 12],
    t_end: f64,
    dt: f64,
    mut control_schedule: impl FnMut(f64, &mut [f64]),
) -> Vec<(f64, [f64; 12])> {
    let mut u = vec![0.0; dyn_sys.b_12.len()];
    foiley_core::interp::rk4_integrate(x0, t_end, dt.max(1e-4), usize::MAX, None, |t, state| {
        control_schedule(t, &mut u);
        std::array::from_fn(|r| {
            let mut sum = (0..12).map(|c| dyn_sys.a_12[r][c] * state[c]).sum::<f64>();
            for (k, &uk) in u.iter().enumerate() {
                if uk != 0.0 {
                    sum += dyn_sys.b_12[k][r] * uk;
                }
            }
            sum
        })
    })
}
