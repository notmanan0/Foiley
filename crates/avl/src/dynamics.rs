//! Full coupled 12-state AVL flight dynamics (`MODE` & `TIME`):
//! state vector `x = [u, w, q, theta, v, p, r, phi, x_e, y_e, z_e, psi]`,
//! supporting non-level trimmed attitudes (`theta0`, `phi0`, steady turns),
//! full eigenmode decomposition, multi-case root locus, and coupled 12-state
//! RK4 linear time-domain simulation with multi-control input schedules.

use crate::model::{LumpedMass, RunCase};
use crate::oper::AvlDerivatives;
use crate::solver::{AvlSolution, AvlSystem};
use foiley_core::linalg::eigen;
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
    /// Reference trim velocity (m/s), pitch `theta0` (rad), bank `phi0` (rad)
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

/// Build the full 12-state linear system `(A, B)` and compute all dynamic eigenmodes (`MODE`).
pub fn build_dynamics(
    sys: &AvlSystem,
    case: &RunCase,
    mass_in: LumpedMass,
    sol: &AvlSolution,
    derivs: &AvlDerivatives,
) -> Result<AvlDynamics, String> {
    let m = mass_in.mass;
    if m <= 0.0 {
        return Err("AVL MODE requires positive aircraft mass (load a .mass file)".into());
    }
    let v0 = case.velocity.max(1e-3);
    let rho = case.density;
    let g = case.gravity;
    let s = sys.lat.sref;
    let c = sys.lat.cref;
    let b = sys.lat.bref;
    let q_dyn = 0.5 * rho * v0 * v0;
    let qs = q_dyn * s;
    let qsc = qs * c;
    let qsb = qs * b;

    let theta0 = case.elevation_deg * PI / 180.0;
    let phi0 = case.bank_deg * PI / 180.0;
    let (st0, ct0) = theta0.sin_cos();
    let (sp0, cp0) = phi0.sin_cos();

    // Rotate inertia tensor into stability axes by alpha0 (if needed)
    let a0 = sol.alpha_deg * PI / 180.0;
    let (sa, ca) = a0.sin_cos();
    let ixx = mass_in.ixx * ca * ca + mass_in.izz * sa * sa - 2.0 * mass_in.ixz * sa * ca;
    let iyy = mass_in.iyy.max(1e-12);
    let izz = mass_in.ixx * sa * sa + mass_in.izz * ca * ca + 2.0 * mass_in.ixz * sa * ca;
    let ixz = (mass_in.ixx - mass_in.izz) * sa * ca + mass_in.ixz * (ca * ca - sa * sa);

    let det_xz = (ixx * izz - ixz * ixz).max(1e-24);
    let inv_ixx = izz / det_xz;
    let inv_izz = ixx / det_xz;
    let inv_ixz = ixz / det_xz;

    // Stability-axis dimensional force & moment derivatives (divided by m or I)
    // Longitudinal: u, w, q, theta (indices 0, 1, 2, 3)
    let xu = -2.0 * qs * sol.cd / (m * v0);
    let xw = qs * (sol.cl - 0.0) / (m * v0); // dX/dw = qS/V * (CL - CDa)
    let zu = -2.0 * qs * sol.cl / (m * v0);
    let zw = -qs * (derivs.cla + sol.cd) / (m * v0);
    let zq = -qs * derivs.clq * c / (2.0 * m * v0);
    let mu = 0.0;
    let mw = qsc * derivs.cma / (iyy * v0);
    let mq = qsc * derivs.cmq * c / (2.0 * iyy * v0);

    // Lateral: v, p, r, phi (indices 4, 5, 6, 7)
    let yv = qs * derivs.cyb / (m * v0);
    let yp = qs * derivs.cyp * b / (2.0 * m * v0);
    let yr = qs * derivs.cyr * b / (2.0 * m * v0);

    let lv_raw = qsb * derivs.clb / v0;
    let lp_raw = qsb * derivs.clp * b / (2.0 * v0);
    let lr_raw = qsb * derivs.clr * b / (2.0 * v0);
    let nv_raw = qsb * derivs.cnb / v0;
    let np_raw = qsb * derivs.cnp * b / (2.0 * v0);
    let nr_raw = qsb * derivs.cnr * b / (2.0 * v0);

    let lv = inv_ixx * lv_raw + inv_ixz * nv_raw;
    let lp = inv_ixx * lp_raw + inv_ixz * np_raw;
    let lr = inv_ixx * lr_raw + inv_ixz * nr_raw;
    let nv = inv_ixz * lv_raw + inv_izz * nv_raw;
    let np = inv_ixz * lp_raw + inv_izz * np_raw;
    let nr = inv_ixz * lr_raw + inv_izz * nr_raw;

    // Cross-coupling derivatives (for asymmetric aircraft / sideslip)
    let xv = qs * derivs.cya / (m * v0) * 0.0;
    let zv = -qs * derivs.clb_l / (m * v0);
    let mv = qsc * derivs.cmb / (iyy * v0);
    let yw = qs * derivs.cya / (m * v0);
    let lw_raw = qsb * derivs.cl_a / v0;
    let nw_raw = qsb * derivs.cna / v0;
    let lw = inv_ixx * lw_raw + inv_ixz * nw_raw;
    let nw = inv_ixz * lw_raw + inv_izz * nw_raw;

    // Steady turn rates in body/stability axes
    let r0 = 2.0 * sol.rb2v * v0 / b.max(1e-12);
    let q0 = 2.0 * sol.qc2v * v0 / c.max(1e-12);

    let mut a = [[0.0f64; 12]; 12];
    // Row 0: u_dot
    a[0][0] = xu;
    a[0][1] = xw - q0;
    a[0][3] = -g * ct0;
    a[0][4] = xv + r0;
    // Row 1: w_dot
    a[1][0] = zu + q0;
    a[1][1] = zw;
    a[1][2] = v0 + zq;
    a[1][3] = -g * st0 * cp0;
    a[1][4] = zv;
    a[1][7] = -g * ct0 * sp0;
    // Row 2: q_dot
    a[2][0] = mu;
    a[2][1] = mw;
    a[2][2] = mq;
    a[2][4] = mv;
    // Row 3: theta_dot = q*cos(phi0) - r*sin(phi0)
    a[3][2] = cp0;
    a[3][6] = -sp0;
    a[3][7] = -q0 * sp0 - r0 * cp0;

    // Row 4: v_dot
    a[4][0] = -r0;
    a[4][1] = yw;
    a[4][4] = yv;
    a[4][5] = yp;
    a[4][6] = yr - v0;
    a[4][7] = g * ct0 * cp0;
    a[4][3] = -g * st0 * sp0;
    // Row 5: p_dot
    a[5][1] = lw;
    a[5][4] = lv;
    a[5][5] = lp;
    a[5][6] = lr;
    // Row 6: r_dot
    a[6][1] = nw;
    a[6][4] = nv;
    a[6][5] = np;
    a[6][6] = nr;
    // Row 7: phi_dot = p + (q*sin(phi0) + r*cos(phi0))*tan(theta0)
    let tt0 = st0 / ct0.abs().max(1e-3).copysign(ct0);
    a[7][5] = 1.0;
    a[7][2] = sp0 * tt0;
    a[7][6] = cp0 * tt0;

    // Kinematic navigation states: x_e (8), y_e (9), z_e (10), psi (11)
    a[8][0] = ct0;
    a[8][1] = st0 * cp0;
    a[8][3] = -v0 * st0;
    a[9][4] = cp0;
    a[9][11] = v0 * ct0;
    a[10][0] = -st0;
    a[10][1] = ct0 * cp0;
    a[10][3] = -v0 * ct0;
    a[11][2] = sp0 / ct0.abs().max(1e-3);
    a[11][6] = cp0 / ct0.abs().max(1e-3);

    // Control matrix B (12 x N_ctrl, per degree of control deflection)
    let mut b_12 = Vec::with_capacity(derivs.control_derivs.len());
    let mut control_names = Vec::with_capacity(derivs.control_derivs.len());
    for cd in &derivs.control_derivs {
        control_names.push(cd.name.clone());
        let mut col = [0.0f64; 12];
        col[0] = -qs * cd.cd_ff / m;
        col[1] = -qs * cd.cl / m;
        col[2] = qsc * cd.cm_mom / iyy;
        col[4] = qs * cd.cy / m;
        let l_raw = qsb * cd.cl_mom;
        let n_raw = qsb * cd.cn_mom;
        col[5] = inv_ixx * l_raw + inv_ixz * n_raw;
        col[6] = inv_ixz * l_raw + inv_izz * n_raw;
        b_12.push(col);
    }

    // Eigenvalues of the 8×8 dynamic core
    let a8: Vec<Vec<f64>> = (0..8).map(|r| a[r][0..8].to_vec()).collect();
    let (eigs, _) = eigen(&a8).map_err(|e| e.to_string())?;
    let mut modes = Vec::with_capacity(eigs.len());
    for c_eig in eigs {
        let (re, im) = (c_eig.re, c_eig.im);
        let wn = re.hypot(im);
        let zeta = if wn > 1e-12 { -re / wn } else { 0.0 };
        let freq = im.abs() / (2.0 * PI);
        let period = if im.abs() > 1e-9 { Some(2.0 * PI / im.abs()) } else { None };
        let half_life = if re.abs() > 1e-9 { Some((2.0f64.ln() / re.abs()) * if re < 0.0 { 1.0 } else { -1.0 }) } else { None };
        let label = if im.abs() > 1e-6 {
            if wn > 1.5 {
                "Short-period / Dutch-roll"
            } else {
                "Phugoid / Oscillatory"
            }
        } else if re < -1.0 {
            "Roll subsidence"
        } else {
            "Spiral / Real"
        }
        .to_string();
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
    let dt = dt.max(1e-4);
    let steps = (t_end / dt).ceil().max(1.0) as usize;
    let nc = dyn_sys.b_12.len();
    let mut u = vec![0.0; nc];
    let mut out = Vec::with_capacity(steps + 1);
    let mut x = x0;
    out.push((0.0, x));

    fn rhs<F: FnMut(f64, &mut [f64])>(dyn_sys: &AvlDynamics, t: f64, state: &[f64; 12], u_buf: &mut [f64], f: &mut F) -> [f64; 12] {
        f(t, u_buf);
        let mut dx = [0.0f64; 12];
        for r in 0..12 {
            let mut sum = 0.0;
            for c in 0..12 {
                sum += dyn_sys.a_12[r][c] * state[c];
            }
            for (k, &uk) in u_buf.iter().enumerate() {
                if uk != 0.0 {
                    sum += dyn_sys.b_12[k][r] * uk;
                }
            }
            dx[r] = sum;
        }
        dx
    }

    for step in 0..steps {
        let t = step as f64 * dt;
        let k1 = rhs(dyn_sys, t, &x, &mut u, &mut control_schedule);
        let x2 = std::array::from_fn(|i| x[i] + 0.5 * dt * k1[i]);
        let k2 = rhs(dyn_sys, t + 0.5 * dt, &x2, &mut u, &mut control_schedule);
        let x3 = std::array::from_fn(|i| x[i] + 0.5 * dt * k2[i]);
        let k3 = rhs(dyn_sys, t + 0.5 * dt, &x3, &mut u, &mut control_schedule);
        let x4 = std::array::from_fn(|i| x[i] + dt * k3[i]);
        let k4 = rhs(dyn_sys, t + dt, &x4, &mut u, &mut control_schedule);
        for i in 0..12 {
            x[i] += (dt / 6.0) * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i]);
        }
        out.push(((step + 1) as f64 * dt, x));
    }
    out
}
