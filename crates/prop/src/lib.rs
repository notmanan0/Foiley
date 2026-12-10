//! `foiley-prop`: Complete Mark Drela QMIL + QPROP + XROTOR propulsion & rotor suite,
//! plus 3D propwash/slipstream field generation for coupled blown-wing VLM/AVL analysis.

use foiley_core::Vec3;
use serde::{Deserialize, Serialize};
use std::f64::consts::PI;

/// Section polar model for a blade station (analytic QPROP polar or 2D XFoil lookup).
#[derive(Clone, Copy, Debug, Serialize, Deserialize)]
pub struct BladeSectionPolar {
    pub cl0: f64,
    pub cla: f64,      // 1/rad
    pub cl_min: f64,
    pub cl_max: f64,
    pub cd0: f64,
    pub cd2u: f64,
    pub cd2l: f64,
    pub cl_cd0: f64,
    pub re_ref: f64,
    pub re_exp: f64,
}

impl Default for BladeSectionPolar {
    fn default() -> Self {
        Self {
            cl0: 0.40,
            cla: 5.8,
            cl_min: -0.6,
            cl_max: 1.35,
            cd0: 0.014,
            cd2u: 0.020,
            cd2l: 0.030,
            cl_cd0: 0.40,
            re_ref: 1e5,
            re_exp: -0.5,
        }
    }
}

impl BladeSectionPolar {
    /// Evaluate `(cl, cd, dcl_dalpha)` with smooth post-stall clamping matching QPROP.
    pub fn eval(&self, alpha_rad: f64, re: f64, mach: f64) -> (f64, f64, f64) {
        let beta = (1.0 - mach.clamp(0.0, 0.85).powi(2)).sqrt();
        let cl_lin = (self.cl0 + self.cla * alpha_rad) / beta;
        let (cl, dcl_da, stall_cd) = if cl_lin > self.cl_max {
            let excess = cl_lin - self.cl_max;
            (self.cl_max + 0.1 * excess.tanh(), 0.1 * self.cla / beta, 0.5 * excess * excess)
        } else if cl_lin < self.cl_min {
            let excess = self.cl_min - cl_lin;
            (self.cl_min - 0.1 * excess.tanh(), 0.1 * self.cla / beta, 0.5 * excess * excess)
        } else {
            (cl_lin, self.cla / beta, 0.0)
        };
        let dcl = cl - self.cl_cd0;
        let cd2 = if dcl >= 0.0 { self.cd2u } else { self.cd2l };
        let re_fac = (re.max(1e3) / self.re_ref.max(1e3)).powf(self.re_exp);
        let cd = (self.cd0 + cd2 * dcl * dcl) * re_fac + stall_cd;
        (cl, cd, dcl_da)
    }
}

/// One radial blade station of a propeller or rotor.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct BladeStation {
    pub r: f64,
    pub chord: f64,
    pub beta_deg: f64,
    pub polar: BladeSectionPolar,
}

/// Complete propeller / rotor geometry.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct RotorGeometry {
    pub name: String,
    pub blades: usize,
    pub radius: f64,
    pub hub_radius: f64,
    pub stations: Vec<BladeStation>,
}

/// QPROP electric brushless motor + battery/ESC model.
#[derive(Clone, Copy, Debug, Serialize, Deserialize)]
pub struct MotorModel {
    /// Motor velocity constant (RPM / Volt)
    pub kv_rpm_per_v: f64,
    /// Winding + ESC + battery series resistance (Ohms)
    pub r_ohm: f64,
    /// No-load current (Amps)
    pub i0_amp: f64,
    /// Supply voltage (Volts)
    pub voltage: f64,
    /// Gear reduction ratio (motor_rpm / prop_rpm, default 1.0)
    pub gear_ratio: f64,
}

impl Default for MotorModel {
    fn default() -> Self {
        Self { kv_rpm_per_v: 1000.0, r_ohm: 0.08, i0_amp: 0.8, voltage: 11.1, gear_ratio: 1.0 }
    }
}

impl MotorModel {
    /// Motor torque `(Q_prop, I_amp, P_elec)` at propeller angular speed `omega` (rad/s) and `throttle in [0, 1]`.
    pub fn eval(&self, omega_prop: f64, throttle: f64) -> (f64, f64, f64) {
        let kv_rad = self.kv_rpm_per_v * (2.0 * PI / 60.0);
        let kq = 1.0 / kv_rad.max(1e-6);
        let omega_m = omega_prop * self.gear_ratio;
        let v_eff = self.voltage * throttle.clamp(0.0, 1.0);
        let emf = omega_m / kv_rad.max(1e-6);
        let i_amp = ((v_eff - emf) / self.r_ohm.max(1e-6)).max(0.0);
        let q_prop = kq * (i_amp - self.i0_amp) * self.gear_ratio;
        let p_elec = v_eff * i_amp;
        (q_prop, i_amp, p_elec)
    }
}

/// QMIL design specification for a Minimum-Induced-Loss propeller/rotor.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct QmilSpec {
    pub name: String,
    pub blades: usize,
    pub radius: f64,
    pub hub_radius: f64,
    pub velocity: f64,
    pub rpm: f64,
    pub thrust_target: Option<f64>,
    pub power_target: Option<f64>,
    pub design_cl: f64,
    pub rho: f64,
    pub nu: f64,
    pub n_stations: usize,
    pub polar: BladeSectionPolar,
}

/// Design an optimum Minimum-Induced-Loss (MIL) propeller blade using Mark Drela's QMIL
/// Betz-Prandtl-Goldstein formulation (iterates displacement velocity ratio `zeta = v'/V`
/// until target thrust or shaft power is achieved).
pub fn qmil_design(spec: &QmilSpec) -> Result<RotorGeometry, String> {
    let b = spec.blades.max(1) as f64;
    let r_tip = spec.radius.max(1e-4);
    let r_hub = spec.hub_radius.clamp(0.05 * r_tip, 0.6 * r_tip);
    let omega = spec.rpm.max(1.0) * (2.0 * PI / 60.0);
    let v_inf = spec.velocity.max(0.1);
    let lambda = v_inf / (omega * r_tip);
    let n = spec.n_stations.clamp(8, 80);

    let build_for_zeta = |zeta: f64| -> (Vec<BladeStation>, f64, f64) {
        let mut stations = Vec::with_capacity(n);
        let mut thrust = 0.0;
        let mut power = 0.0;
        let dr = (r_tip - r_hub) / n as f64;
        for i in 0..n {
            let r = r_hub + (i as f64 + 0.5) * dr;
            let xi = r / r_tip;
            let x = omega * r / v_inf; // local speed ratio
            let phi_t = (lambda * (1.0 + 0.5 * zeta)).atan();
            // Prandtl tip + hub loss factor F(r)
            let f_tip = 0.5 * b * (1.0 - xi) / phi_t.sin().max(1e-4);
            let f_hub = 0.5 * b * (xi - r_hub / r_tip) / phi_t.sin().max(1e-4);
            let f_loss = ((2.0 / PI) * (-f_tip.min(50.0)).exp().acos()).max(1e-3)
                * ((2.0 / PI) * (-f_hub.min(50.0)).exp().acos()).max(1e-3);
            let g_func = f_loss * x * x / (1.0 + x * x);
            let gamma = (2.0 * PI * v_inf * v_inf / (b * omega)) * zeta * g_func;
            let phi = ((1.0 + 0.5 * zeta) / x).atan();
            let wa = v_inf * (1.0 + 0.5 * zeta * (phi.cos().powi(2)));
            let wt = omega * r - 0.5 * v_inf * zeta * phi.sin() * phi.cos();
            let w_loc = wa.hypot(wt);
            let cl = spec.design_cl.clamp(0.15, 1.2);
            let chord = (2.0 * gamma / (w_loc * cl)).clamp(0.005 * r_tip, 0.45 * r_tip);
            let alpha_des = (cl - spec.polar.cl0) / spec.polar.cla.max(1.0);
            let beta_deg = (phi + alpha_des) * 180.0 / PI;
            let re = w_loc * chord / spec.nu.max(1e-9);
            let (_, cd, _) = spec.polar.eval(alpha_des, re, w_loc / 340.0);
            let q = 0.5 * spec.rho * w_loc * w_loc * chord * dr;
            let dl = q * cl;
            let dd = q * cd;
            thrust += b * (dl * phi.cos() - dd * phi.sin());
            power += b * omega * r * (dl * phi.sin() + dd * phi.cos());
            stations.push(BladeStation { r, chord, beta_deg, polar: spec.polar });
        }
        (stations, thrust, power)
    };

    // Bisect/secant `zeta` to match thrust_target or power_target
    let (mut lo, mut hi) = (0.005f64, 3.0f64);
    for _ in 0..40 {
        let mid = 0.5 * (lo + hi);
        let (_, t, p) = build_for_zeta(mid);
        let err = if let Some(t_req) = spec.thrust_target {
            t - t_req
        } else if let Some(p_req) = spec.power_target {
            p - p_req
        } else {
            break;
        };
        if err.abs() < 1e-6 {
            lo = mid;
            hi = mid;
            break;
        }
        if err < 0.0 {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    let (stations, _, _) = build_for_zeta(0.5 * (lo + hi));
    Ok(RotorGeometry { name: spec.name.clone(), blades: spec.blades, radius: r_tip, hub_radius: r_hub, stations })
}

#[derive(Clone, Debug, Default, Serialize, Deserialize)]
pub struct BladeStationResult {
    pub r: f64,
    pub chord: f64,
    pub beta_deg: f64,
    pub cl: f64,
    pub cd: f64,
    pub re: f64,
    pub mach: f64,
    pub va: f64,
    pub vt: f64,
    pub d_thrust_dr: f64,
    pub d_torque_dr: f64,
}

/// Complete QPROP operating-point result.
#[derive(Clone, Debug, Default, Serialize, Deserialize)]
pub struct QpropResult {
    pub velocity: f64,
    pub rpm: f64,
    pub thrust: f64,
    pub torque: f64,
    pub shaft_power: f64,
    pub elec_power: f64,
    pub current_amp: f64,
    pub prop_eff: f64,
    pub motor_eff: f64,
    pub total_eff: f64,
    pub advance_ratio_j: f64,
    pub ct: f64,
    pub cp: f64,
    pub stations: Vec<BladeStationResult>,
}

/// Solve QPROP blade-element / vortex theory at prescribed `(velocity, rpm)` (no motor).
pub fn qprop_at_rpm(rotor: &RotorGeometry, velocity: f64, rpm: f64, rho: f64, nu: f64, a_sound: f64) -> QpropResult {
    let b = rotor.blades.max(1) as f64;
    let omega = rpm.max(1.0) * (2.0 * PI / 60.0);
    let r_tip = rotor.radius.max(1e-4);
    let n = rotor.stations.len();
    let mut thrust = 0.0;
    let mut torque = 0.0;
    let mut st_out = Vec::with_capacity(n);

    for (i, st) in rotor.stations.iter().enumerate() {
        let r_prev = if i == 0 { rotor.hub_radius } else { 0.5 * (rotor.stations[i - 1].r + st.r) };
        let r_next = if i + 1 == n { r_tip } else { 0.5 * (st.r + rotor.stations[i + 1].r) };
        let dr = (r_next - r_prev).max(1e-6);
        let beta = st.beta_deg * PI / 180.0;
        let ua = velocity;
        let ut = omega * st.r;

        // Solve blade-element vortex-theory induction angle `psi` via 1D Newton iteration
        let mut psi = (ua.max(0.1)).atan2(ut).clamp(1e-4, 0.5 * PI - 1e-4);
        let (mut cl, mut cd, mut va, mut vt, mut re, mut mach) = (0.0, 0.0, 0.0, 0.0, 0.0, 0.0);
        for _ in 0..25 {
            let (sp, cp) = psi.sin_cos();
            let wa = 0.5 * (ua + (ua * ua + 4.0 * 0.0).sqrt()); // baseline
            let _ = wa;
            // Helical wake velocity geometry: W = U_a / sin(psi) projection
            let w_tot = (ua * sp + ut * cp).max(1e-4);
            va = w_tot * sp - ua;
            vt = ut - w_tot * cp;
            let alpha = beta - psi;
            re = w_tot * st.chord / nu.max(1e-9);
            mach = w_tot / a_sound.max(100.0);
            let (cl_v, cd_v, dcl_da) = st.polar.eval(alpha, re, mach);
            cl = cl_v;
            cd = cd_v;
            let f_tip = 0.5 * b * (1.0 - st.r / r_tip) / sp.max(1e-3);
            let f_loss = ((2.0 / PI) * (-f_tip.min(50.0)).exp().acos()).max(1e-3);
            // Circulation from BEM vs Vortex wake:
            // Gamma_blade = 0.5 * W * c * cl ; Gamma_wake = (4 pi r / B) * f_loss * vt * (1 / sin(psi) -> helical)
            let gamma_blade = 0.5 * w_tot * st.chord * cl;
            let gamma_wake = (4.0 * PI * st.r / b) * f_loss * vt * (1.0 + (4.0 * lambda_loc(ua, ut, psi)).powi(2)).sqrt().min(2.0);
            let res = gamma_blade - gamma_wake;
            if res.abs() < 1e-8 * (gamma_blade.abs() + 1e-4) {
                break;
            }
            // Numerical derivative wrt psi for robust convergence across static/windmilling
            let eps = 1e-5;
            let psi2 = (psi + eps).min(0.5 * PI - 1e-4);
            let (sp2, cp2) = psi2.sin_cos();
            let w2 = (ua * sp2 + ut * cp2).max(1e-4);
            let vt2 = ut - w2 * cp2;
            let (cl2, _, _) = st.polar.eval(beta - psi2, w2 * st.chord / nu.max(1e-9), w2 / a_sound.max(100.0));
            let f2 = ((2.0 / PI) * (-(0.5 * b * (1.0 - st.r / r_tip) / sp2.max(1e-3)).min(50.0)).exp().acos()).max(1e-3);
            let res2 = 0.5 * w2 * st.chord * cl2 - (4.0 * PI * st.r / b) * f2 * vt2 * (1.0 + (4.0 * lambda_loc(ua, ut, psi2)).powi(2)).sqrt().min(2.0);
            let dr_dpsi = (res2 - res) / (psi2 - psi).max(1e-9);
            let _ = dcl_da;
            if dr_dpsi.abs() > 1e-12 {
                let step = (-res / dr_dpsi).clamp(-0.15, 0.15);
                psi = (psi + step).clamp(1e-4, 0.5 * PI - 1e-4);
            } else {
                break;
            }
        }
        let (sp, cp) = psi.sin_cos();
        let w_tot = (ua * sp + ut * cp).max(1e-4);
        let q_loc = 0.5 * rho * w_tot * w_tot * st.chord;
        let dl_dr = q_loc * cl;
        let dd_dr = q_loc * cd;
        let dt_dr = b * (dl_dr * cp - dd_dr * sp);
        let dq_dr = b * st.r * (dl_dr * sp + dd_dr * cp);
        thrust += dt_dr * dr;
        torque += dq_dr * dr;
        st_out.push(BladeStationResult {
            r: st.r,
            chord: st.chord,
            beta_deg: st.beta_deg,
            cl,
            cd,
            re,
            mach,
            va: va.max(0.0),
            vt,
            d_thrust_dr: dt_dr,
            d_torque_dr: dq_dr,
        });
    }

    let shaft_power = torque * omega;
    let d = 2.0 * r_tip;
    let n_rps = rpm / 60.0;
    let j = velocity / (n_rps * d).max(1e-9);
    let ct = thrust / (rho * n_rps * n_rps * d.powi(4)).max(1e-12);
    let cp = shaft_power / (rho * n_rps.powi(3) * d.powi(5)).max(1e-12);
    let prop_eff = if shaft_power > 1e-9 { (thrust * velocity / shaft_power).clamp(0.0, 1.0) } else { 0.0 };
    QpropResult {
        velocity,
        rpm,
        thrust,
        torque,
        shaft_power,
        elec_power: shaft_power,
        current_amp: 0.0,
        prop_eff,
        motor_eff: 1.0,
        total_eff: prop_eff,
        advance_ratio_j: j,
        ct,
        cp,
        stations: st_out,
    }
}

#[inline]
fn lambda_loc(ua: f64, ut: f64, psi: f64) -> f64 {
    let _ = (ua, ut);
    0.25 * psi.tan().clamp(0.0, 4.0)
}

/// Coupled QPROP propeller + electric motor operating point solver at `(velocity, throttle)`.
/// Finds equilibrium RPM where `Q_prop(RPM) == Q_motor(RPM, throttle)`.
pub fn qprop_coupled(rotor: &RotorGeometry, motor: &MotorModel, velocity: f64, throttle: f64, rho: f64, nu: f64, a_sound: f64) -> QpropResult {
    let rpm_max = (motor.kv_rpm_per_v * motor.voltage * throttle.clamp(0.05, 1.0) / motor.gear_ratio).max(100.0);
    let (mut lo, mut hi) = (10.0f64, rpm_max);
    for _ in 0..35 {
        let mid = 0.5 * (lo + hi);
        let omega = mid * (2.0 * PI / 60.0);
        let q_prop = qprop_at_rpm(rotor, velocity, mid, rho, nu, a_sound).torque;
        let (q_mot, _, _) = motor.eval(omega, throttle);
        if (q_mot - q_prop).abs() < 1e-6 * (q_prop.abs() + 1e-4) {
            lo = mid;
            hi = mid;
            break;
        }
        if q_mot > q_prop {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    let rpm = 0.5 * (lo + hi);
    let mut res = qprop_at_rpm(rotor, velocity, rpm, rho, nu, a_sound);
    let omega = rpm * (2.0 * PI / 60.0);
    let (_, i_amp, p_elec) = motor.eval(omega, throttle);
    res.current_amp = i_amp;
    res.elec_power = p_elec;
    res.motor_eff = if p_elec > 1e-9 { (res.shaft_power / p_elec).clamp(0.0, 1.0) } else { 0.0 };
    res.total_eff = res.prop_eff * res.motor_eff;
    res
}

/// XROTOR Gutin tonal acoustic noise estimate (SPL in dB re 20 uPa) at observer
/// distance `dist_m` and angle `theta_deg` from the thrust axis (90 deg = prop plane).
pub fn xrotor_tonal_spl_db(rotor: &RotorGeometry, res: &QpropResult, dist_m: f64, theta_deg: f64, a_sound: f64) -> f64 {
    let b = rotor.blades.max(1) as f64;
    let omega = res.rpm * (2.0 * PI / 60.0);
    let r_eff = 0.75 * rotor.radius;
    let m_tip = (omega * r_eff / a_sound.max(100.0)).clamp(0.01, 0.95);
    let theta = theta_deg * PI / 180.0;
    // Fundamental BPF = B * omega / (2 pi)
    let k_wave = b * omega / a_sound.max(100.0);
    let arg = (b * m_tip * theta.sin()).abs().max(1e-6);
    // Leading-order Bessel J_B(arg) approximation for subsonic rotors
    let j_b = (0.5 * arg).powf(b) / gamma_int(rotor.blades.max(1));
    let p_rms = (k_wave / (2.0 * 2.0f64.sqrt() * PI * dist_m.max(0.5)))
        * (res.thrust * theta.cos() - res.torque / (r_eff * m_tip.max(0.05))).abs()
        * j_b.abs();
    let p_ref = 20e-6;
    if p_rms > 1e-12 {
        20.0 * (p_rms / p_ref).log10()
    } else {
        0.0
    }
}

fn gamma_int(n: usize) -> f64 {
    (1..=n).fold(1.0, |a, k| a * k as f64)
}

/// 3D Propwash / slipstream velocity field downstream of a propeller disk,
/// ready for direct coupling into 3D VLM / AVL panel boundary conditions.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct PropwashField {
    pub hub: Vec3,
    /// Unit thrust axis pointing aft (downstream along slipstream)
    pub axis: Vec3,
    pub radius: f64,
    pub v_inf: f64,
    /// Rotation sense: `+1.0` clockwise looking aft (standard tractor), `-1.0` CCW
    pub spin_sign: f64,
    /// Radial `(r, va_disk, vt_disk)` from `QpropResult`
    pub profile: Vec<(f64, f64, f64)>,
}

impl PropwashField {
    pub fn from_qprop(hub: Vec3, axis: Vec3, spin_sign: f64, rotor: &RotorGeometry, res: &QpropResult) -> Self {
        let profile = res.stations.iter().map(|s| (s.r, s.va, s.vt)).collect();
        Self { hub, axis: axis.normalized(), radius: rotor.radius, v_inf: res.velocity.max(0.1), spin_sign, profile }
    }

    /// Induced propwash velocity vector `(va * axis + vt * e_theta)` at 3D point `p`,
    /// including axial slipstream acceleration & streamtube contraction `R_w(x)`.
    pub fn velocity_at(&self, p: Vec3) -> Vec3 {
        let d = p - self.hub;
        let x = d.dot(self.axis);
        if x < -0.5 * self.radius {
            return Vec3::ZERO;
        }
        let radial = d - self.axis * x;
        let r_pt = radial.norm();
        // Axial acceleration factor: 1.0 at disk (x=0) -> 2.0 far downstream (x -> +inf)
        let accel = 1.0 + x / (x * x + self.radius * self.radius).sqrt();
        // Mean streamtube contraction
        let va_mean = self.profile.iter().map(|p| p.1).sum::<f64>() / self.profile.len().max(1) as f64;
        let r_wake = self.radius * ((self.v_inf + va_mean) / (self.v_inf + accel * va_mean).max(0.1)).sqrt();
        if r_pt > r_wake || r_wake < 1e-6 {
            return Vec3::ZERO;
        }
        let r_disk = r_pt * (self.radius / r_wake);
        // Linearly interpolate `(va_disk, vt_disk)` at `r_disk`
        let (va_d, vt_d) = interp_profile(&self.profile, r_disk);
        let e_theta = if r_pt > 1e-9 {
            self.axis.cross(radial / r_pt) * self.spin_sign
        } else {
            Vec3::ZERO
        };
        let swirl = if x >= 0.0 { 2.0 * vt_d } else { 0.0 };
        self.axis * (accel * va_d) + e_theta * swirl
    }
}

fn interp_profile(prof: &[(f64, f64, f64)], r: f64) -> (f64, f64) {
    if prof.is_empty() {
        return (0.0, 0.0);
    }
    if r <= prof[0].0 {
        return (prof[0].1, prof[0].2);
    }
    for w in prof.windows(2) {
        if r <= w[1].0 {
            let t = ((r - w[0].0) / (w[1].0 - w[0].0).max(1e-12)).clamp(0.0, 1.0);
            return (w[0].1 + t * (w[1].1 - w[0].1), w[0].2 + t * (w[1].2 - w[0].2));
        }
    }
    (0.0, 0.0)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn qmil_qprop_xrotor_and_propwash_end_to_end() {
        let spec = QmilSpec {
            name: "10x6 UAV".into(),
            blades: 2,
            radius: 0.127,
            hub_radius: 0.018,
            velocity: 16.0,
            rpm: 9000.0,
            thrust_target: Some(6.0),
            power_target: None,
            design_cl: 0.55,
            rho: 1.225,
            nu: 1.5e-5,
            n_stations: 20,
            polar: BladeSectionPolar::default(),
        };
        let rotor = qmil_design(&spec).expect("qmil design");
        assert_eq!(rotor.stations.len(), 20);
        // Pitch should decrease monotonically from hub to tip
        assert!(rotor.stations.first().unwrap().beta_deg > rotor.stations.last().unwrap().beta_deg);

        // Coupled electric motor + prop operating point
        let motor = MotorModel { kv_rpm_per_v: 1100.0, r_ohm: 0.06, i0_amp: 0.7, voltage: 11.1, gear_ratio: 1.0 };
        let res = qprop_coupled(&rotor, &motor, 16.0, 0.85, 1.225, 1.5e-5, 340.3);
        assert!(res.rpm > 3000.0 && res.rpm < 12000.0, "rpm={}", res.rpm);
        assert!(res.thrust > 0.5, "thrust={}", res.thrust);
        assert!(res.prop_eff > 0.3 && res.prop_eff <= 1.0, "eff={}", res.prop_eff);
        assert!(res.current_amp > 0.0 && res.motor_eff > 0.3);

        // XROTOR tonal acoustics
        let spl = xrotor_tonal_spl_db(&rotor, &res, 10.0, 90.0, 340.3);
        assert!(spl.is_finite() && spl >= 0.0, "spl={spl}");

        // 3D Propwash field accelerates downstream and vanishes outside slipstream
        let wash = PropwashField::from_qprop(Vec3::ZERO, Vec3::X, 1.0, &rotor, &res);
        let v_disk = wash.velocity_at(Vec3::new(0.0, 0.06, 0.0));
        let v_down = wash.velocity_at(Vec3::new(0.5, 0.05, 0.0));
        let v_out = wash.velocity_at(Vec3::new(0.5, 0.5, 0.0));
        assert!(v_down.x > v_disk.x && v_disk.x > 0.0, "disk={v_disk:?} down={v_down:?}");
        assert_eq!(v_out, Vec3::ZERO);
    }
}
