//! General coupled AVL `OPER` constraint Newton solver and full stability-axis (`ST`),
//! body-axis (`SB`), control, and design derivatives.

use crate::avl::model::*;
use crate::avl::solver::{AvlSolution, AvlState, AvlSystem};
use foiley_core::linalg::{DenseMatrix, Lu};
use serde::{Deserialize, Serialize};
use std::f64::consts::PI;

/// Complete stability-axis (`ST`) & body-axis (`SB`) derivatives + control/design derivatives.
#[derive(Clone, Debug, Default, Serialize, Deserialize)]
pub struct AvlDerivatives {
    /// Stability-axis flow & rate derivatives:
    /// rows = `[CL, CY, Cl_mom, Cm_mom, Cn_mom]`,
    /// cols = `[alpha(rad), beta(rad), pb/2V, qc/2V, rb/2V]`
    pub cla: f64,
    pub cya: f64,
    pub cl_a: f64,
    pub cma: f64,
    pub cna: f64,
    /// `dCD/dalpha` (near-field induced plus profile drag)
    #[serde(default)]
    pub cda: f64,
    pub clb_l: f64, // CLb
    pub cyb: f64,
    pub clb: f64,   // Clb (dihedral effect)
    pub cmb: f64,
    pub cnb: f64,
    pub clp_l: f64, // CLp
    pub cyp: f64,
    pub clp: f64,   // roll damping
    pub cmp: f64,
    pub cnp: f64,
    pub clq: f64,
    pub cyq: f64,
    pub cl_q: f64,
    pub cmq: f64,
    pub cnq: f64,
    pub clr_l: f64, // CLr
    pub cyr: f64,
    pub clr: f64,
    pub cmr: f64,
    pub cnr: f64,
    /// Body-axis derivatives (`SB`: `[CX, CY, CZ, Cl_b, Cm_b, Cn_b]` w.r.t. `[u/V, v/V, w/V, pb/2V, qc/2V, rb/2V]`)
    pub body_derivs: [[f64; 6]; 6],
    /// Per-control derivatives (per degree): `(name, CLd, CYd, Cld, Cmd, Cnd, CDffd, ed)`
    pub control_derivs: Vec<ControlDeriv>,
    /// Per-design-variable derivatives: `(name, CLg, CYg, Clg, Cmg, Cng, CDffg, eg)`
    pub design_derivs: Vec<ControlDeriv>,
    /// Neutral point `Xnp = Xref - Cref * (Cma / CLa)`
    pub x_np: f64,
    /// Spiral stability parameter `Clb * Cnr / (Clr * Cnb)` (> 1 is spiral stable)
    pub spiral_param: f64,
}

#[derive(Clone, Debug, Default, Serialize, Deserialize)]
pub struct ControlDeriv {
    pub name: String,
    pub cl: f64,
    pub cy: f64,
    pub cl_mom: f64,
    pub cm_mom: f64,
    pub cn_mom: f64,
    pub cd_ff: f64,
    pub oswald_e: f64,
}

/// Solve an AVL `RunCase` with arbitrary coupled `constraints` via Newton iteration
/// on the superposed `AvlSystem`; the matrix is not factored again.
/// An iteration that does not reach the constraints is an error.
pub fn solve_run_case(sys: &AvlSystem, case: &RunCase) -> Result<(AvlState, AvlSolution), String> {
    let lat = &sys.lat;
    let nc = lat.control_names.len();
    let nd = lat.design_names.len();

    let mut st = AvlState {
        alpha_deg: case.alpha_deg,
        beta_deg: case.beta_deg,
        pb2v: case.pb2v,
        qc2v: case.qc2v,
        rb2v: case.rb2v,
        controls: vec![0.0; nc],
        designs: vec![0.0; nd],
    };
    for (name, val) in &case.controls {
        if let Some(i) = lat.control_names.iter().position(|n| n.eq_ignore_ascii_case(name)) {
            st.controls[i] = *val;
        }
    }
    for (name, val) in &case.designs {
        if let Some(i) = lat.design_names.iter().position(|n| n.eq_ignore_ascii_case(name)) {
            st.designs[i] = *val;
        }
    }

    // Build active constraint list: apply direct value assignments first, collect coupled equations
    let mut active_vars: Vec<TrimVar> = Vec::new();
    let mut active_cons: Vec<TrimConstraint> = Vec::new();
    for (var, con) in &case.constraints {
        match (var, con) {
            (TrimVar::Alpha, TrimConstraint::AlphaDeg(v)) => st.alpha_deg = *v,
            (TrimVar::Beta, TrimConstraint::BetaDeg(v)) => st.beta_deg = *v,
            (TrimVar::Pb2V, TrimConstraint::Pb2V(v)) => st.pb2v = *v,
            (TrimVar::Qc2V, TrimConstraint::Qc2V(v)) => st.qc2v = *v,
            (TrimVar::Rb2V, TrimConstraint::Rb2V(v)) => st.rb2v = *v,
            (TrimVar::Control(name), TrimConstraint::ControlDeg(v)) => {
                if let Some(i) = lat.control_names.iter().position(|n| n.eq_ignore_ascii_case(name)) {
                    st.controls[i] = *v;
                }
            }
            _ => {
                active_vars.push(var.clone());
                active_cons.push(*con);
            }
        }
    }

    // If steady banked/level flight trim requested and no explicit CL constraint is given,
    // enforce CL = m*g / (0.5*rho*V^2*Sref*cos(bank))
    if case.trim_flight_state && case.mass > 0.0 && case.velocity > 0.0 {
        let bank = case.bank_deg * PI / 180.0;
        let q = 0.5 * case.density * case.velocity * case.velocity;
        // the geometry is in units of `lunit` metres
        let l = case.lunit;
        let cl_req = case.mass * case.gravity / (q * lat.sref * l * l * bank.cos().max(0.1));
        if !active_cons.iter().any(|c| matches!(c, TrimConstraint::Cl(_))) {
            active_vars.push(TrimVar::Alpha);
            active_cons.push(TrimConstraint::Cl(cl_req));
        }
        // Coordinated turn rates: omega_turn = g*tan(bank)/V
        if bank.abs() > 1e-6 {
            let omega_turn = case.gravity * bank.tan() / case.velocity;
            let q_turn = omega_turn * bank.sin();
            let r_turn = omega_turn * bank.cos();
            st.qc2v = q_turn * lat.cref * l / (2.0 * case.velocity);
            st.rb2v = r_turn * lat.bref * l / (2.0 * case.velocity);
        }
    }

    let m = active_vars.len();
    if m == 0 {
        let sol = sys.evaluate(&st);
        return Ok((st, sol));
    }

    let get_var = |s: &AvlState, v: &TrimVar| -> f64 {
        match v {
            TrimVar::Alpha => s.alpha_deg,
            TrimVar::Beta => s.beta_deg,
            TrimVar::Pb2V => s.pb2v,
            TrimVar::Qc2V => s.qc2v,
            TrimVar::Rb2V => s.rb2v,
            TrimVar::Control(name) => lat
                .control_names
                .iter()
                .position(|n| n.eq_ignore_ascii_case(name))
                .map(|i| s.controls[i])
                .unwrap_or(0.0),
        }
    };
    let set_var = |s: &mut AvlState, v: &TrimVar, val: f64| match v {
        TrimVar::Alpha => s.alpha_deg = val,
        TrimVar::Beta => s.beta_deg = val,
        TrimVar::Pb2V => s.pb2v = val,
        TrimVar::Qc2V => s.qc2v = val,
        TrimVar::Rb2V => s.rb2v = val,
        TrimVar::Control(name) => {
            if let Some(i) = lat.control_names.iter().position(|n| n.eq_ignore_ascii_case(name)) {
                s.controls[i] = val;
            }
        }
    };
    let residual = |s: &AvlState, sol: &AvlSolution, c: TrimConstraint| -> f64 {
        match c {
            TrimConstraint::AlphaDeg(t) => s.alpha_deg - t,
            TrimConstraint::BetaDeg(t) => s.beta_deg - t,
            TrimConstraint::Pb2V(t) => s.pb2v - t,
            TrimConstraint::Qc2V(t) => s.qc2v - t,
            TrimConstraint::Rb2V(t) => s.rb2v - t,
            TrimConstraint::Cl(t) => sol.cl - t,
            TrimConstraint::Cy(t) => sol.cy - t,
            TrimConstraint::Crm(t) => sol.cl_mom - t,
            TrimConstraint::Cm(t) => sol.cm_mom - t,
            TrimConstraint::Cn(t) => sol.cn_mom - t,
            TrimConstraint::ControlDeg(_) => 0.0,
        }
    };

    let mut max_r = 0.0f64;
    for _ in 0..25 {
        let sol = sys.evaluate(&st);
        let mut r = vec![0.0; m];
        max_r = 0.0;
        for i in 0..m {
            r[i] = residual(&st, &sol, active_cons[i]);
            max_r = max_r.max(r[i].abs());
        }
        if max_r < 1e-10 {
            return Ok((st, sol));
        }

        let mut jac = DenseMatrix::zeros(m, m);
        for (j, var) in active_vars.iter().enumerate() {
            let eps = match var {
                TrimVar::Alpha | TrimVar::Beta | TrimVar::Control(_) => 1e-4,
                _ => 1e-5,
            };
            let v0 = get_var(&st, var);
            let mut sp = st.clone();
            let mut sm = st.clone();
            set_var(&mut sp, var, v0 + eps);
            set_var(&mut sm, var, v0 - eps);
            let sol_p = sys.evaluate(&sp);
            let sol_m = sys.evaluate(&sm);
            for (i, &con) in active_cons.iter().enumerate() {
                let dr = (residual(&sp, &sol_p, con) - residual(&sm, &sol_m, con)) / (2.0 * eps);
                jac.set(i, j, dr);
            }
        }
        let Ok(lu) = Lu::factor(jac) else {
            return Err("AVL OPER trim: singular constraint Jacobian (check variable/constraint pairing)".into());
        };
        let mut rhs: Vec<f64> = r.iter().map(|v| -v).collect();
        lu.solve(&mut rhs);
        // Safeguarded damping to keep angles physical
        let max_step = rhs.iter().map(|v| v.abs()).fold(0.0f64, f64::max);
        let relax = if max_step > 15.0 { 15.0 / max_step } else { 1.0 };
        for j in 0..m {
            let v0 = get_var(&st, &active_vars[j]);
            set_var(&mut st, &active_vars[j], v0 + relax * rhs[j]);
        }
    }
    Err(format!("AVL OPER trim: constraints not met after 25 iterations (largest residual {max_r:.2e})"))
}

/// Stability-axis (`ST`), body-axis (`SB`), control and design derivatives about
/// state `st`, by central differences on the factored system.
pub fn compute_derivatives(sys: &AvlSystem, st: &AvlState) -> AvlDerivatives {
    let mut d = AvlDerivatives::default();
    let deg_to_rad = PI / 180.0;

    fn diff_state(sys: &AvlSystem, st: &AvlState, mut f: impl FnMut(&mut AvlState, f64), eps: f64) -> (AvlSolution, AvlSolution) {
        let mut sp = st.clone();
        let mut sm = st.clone();
        f(&mut sp, eps);
        f(&mut sm, -eps);
        (sys.evaluate(&sp), sys.evaluate(&sm))
    }

    // Single pass of central differences reused for both stability-axis (ST) and body-axis (SB) derivatives.
    let (ea, er, ec) = (1e-3, 1e-4, 1e-2);
    let (inv, inv_r, inv_c) = (1.0 / (2.0 * ea * deg_to_rad), 1.0 / (2.0 * er), 1.0 / (2.0 * ec));
    let (spa, sma) = diff_state(sys, st, |s, h| s.alpha_deg += h, ea);
    let (spb, smb) = diff_state(sys, st, |s, h| s.beta_deg += h, ea);
    let (spp, smp) = diff_state(sys, st, |s, h| s.pb2v += h, er);
    let (spq, smq) = diff_state(sys, st, |s, h| s.qc2v += h, er);
    let (spr, smr) = diff_state(sys, st, |s, h| s.rb2v += h, er);

    let stab5 = |p: &AvlSolution, m: &AvlSolution, s: f64| {
        ((p.cl - m.cl) * s, (p.cy - m.cy) * s, (p.cl_mom - m.cl_mom) * s, (p.cm_mom - m.cm_mom) * s, (p.cn_mom - m.cn_mom) * s)
    };
    (d.cla, d.cya, d.cl_a, d.cma, d.cna) = stab5(&spa, &sma, inv);
    d.cda = (spa.cd - sma.cd) * inv;
    (d.clb_l, d.cyb, d.clb, d.cmb, d.cnb) = stab5(&spb, &smb, inv);
    (d.clp_l, d.cyp, d.clp, d.cmp, d.cnp) = stab5(&spp, &smp, inv_r);
    (d.clq, d.cyq, d.cl_q, d.cmq, d.cnq) = stab5(&spq, &smq, inv_r);
    (d.clr_l, d.cyr, d.clr, d.cmr, d.cnr) = stab5(&spr, &smr, inv_r);

    // Body-axis derivatives (`SB`): w.r.t. u/V, v/V, w/V, pb/2V, qc/2V, rb/2V
    let base = sys.evaluate(st);
    let (sa, ca) = (st.alpha_deg * deg_to_rad).sin_cos();
    let body_vec = |sol: &AvlSolution| [sol.cx, sol.cy, sol.cz, sol.cl_body, sol.cm_body, sol.cn_body];
    let (b0, ba_p, ba_m, bb_p, bb_m) = (body_vec(&base), body_vec(&spa), body_vec(&sma), body_vec(&spb), body_vec(&smb));
    let (bp_p, bp_m, bq_p, bq_m, br_p, br_m) = (body_vec(&spp), body_vec(&smp), body_vec(&spq), body_vec(&smq), body_vec(&spr), body_vec(&smr));
    for row in 0..6 {
        // the state's rates are about stability axes, which turn with alpha:
        // p = p_body cos a + r_body sin a, r = r_body cos a - p_body sin a
        let dp = (bp_p[row] - bp_m[row]) * inv_r;
        let dr = (br_p[row] - br_m[row]) * inv_r;
        let da = (ba_p[row] - ba_m[row]) * inv + st.rb2v * dp - st.pb2v * dr;
        d.body_derivs[row][0] = 2.0 * ca * b0[row] - sa * da;
        d.body_derivs[row][1] = (bb_p[row] - bb_m[row]) * inv;
        d.body_derivs[row][2] = 2.0 * sa * b0[row] + ca * da;
        d.body_derivs[row][3] = ca * dp - sa * dr;
        d.body_derivs[row][4] = (bq_p[row] - bq_m[row]) * inv_r;
        d.body_derivs[row][5] = sa * dp + ca * dr;
    }

    let make_ctrl = |name: &str, sp: &AvlSolution, sm: &AvlSolution| ControlDeriv {
        name: name.to_string(),
        cl: (sp.cl - sm.cl) * inv_c,
        cy: (sp.cy - sm.cy) * inv_c,
        cl_mom: (sp.cl_mom - sm.cl_mom) * inv_c,
        cm_mom: (sp.cm_mom - sm.cm_mom) * inv_c,
        cn_mom: (sp.cn_mom - sm.cn_mom) * inv_c,
        cd_ff: (sp.cd_ff - sm.cd_ff) * inv_c,
        oswald_e: (sp.oswald_e - sm.oswald_e) * inv_c,
    };
    for (k, name) in sys.lat.control_names.iter().enumerate() {
        let (sp, sm) = diff_state(sys, st, |s, h| { if k < s.controls.len() { s.controls[k] += h; } }, ec);
        d.control_derivs.push(make_ctrl(name, &sp, &sm));
    }
    for (k, name) in sys.lat.design_names.iter().enumerate() {
        let (sp, sm) = diff_state(sys, st, |s, h| { if k < s.designs.len() { s.designs[k] += h; } }, ec);
        d.design_derivs.push(make_ctrl(name, &sp, &sm));
    }

    // Neutral point & spiral stability factor
    d.x_np = if d.cla.abs() > 1e-9 {
        sys.lat.ref_xyz.x - sys.lat.cref * (d.cma / d.cla)
    } else {
        sys.lat.ref_xyz.x
    };
    let spiral_den = d.clr * d.cnb;
    d.spiral_param = if spiral_den.abs() > 1e-12 { (d.clb * d.cnr) / spiral_den } else { 0.0 };

    d
}
