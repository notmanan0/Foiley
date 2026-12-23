//! Propellers: minimum-induced-loss design and blade-element / vortex analysis
//! after Drela's QMIL and QPROP ("QPROP Formulation", MIT, 2006), a brushless
//! motor model, and a Gutin estimate of the tonal noise.

use serde::{Deserialize, Serialize};
use std::f64::consts::PI;

/// Speed of sound the design uses, m/s.
const A_SOUND: f64 = 340.3;

/// Section polar of a blade station (QPROP's analytic form).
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
    fn prandtl_glauert(mach: f64) -> f64 {
        (1.0 - mach.clamp(0.0, 0.85).powi(2)).sqrt()
    }

    /// `(cl, cd)`: linear lift with a soft limit outside `cl_min..cl_max`,
    /// parabolic drag scaled with Re plus a stall rise.  Far beyond stall both
    /// turn into those of a flat plate, `sin 2 alpha` and `2 sin^2 alpha`.
    pub fn eval(&self, alpha_rad: f64, re: f64, mach: f64) -> (f64, f64) {
        let beta = Self::prandtl_glauert(mach);
        let cl_lin = (self.cl0 + self.cla * alpha_rad) / beta;
        // lift beyond the linear range, and the lift there before the flat plate
        let (excess, cl) = if cl_lin > self.cl_max {
            let excess = cl_lin - self.cl_max;
            (excess, self.cl_max + 0.1 * excess.tanh())
        } else if cl_lin < self.cl_min {
            let excess = self.cl_min - cl_lin;
            (excess, self.cl_min - 0.1 * excess.tanh())
        } else {
            (0.0, cl_lin)
        };
        let separated = excess * excess / (1.0 + excess * excess);
        let stall_cd = (0.5 * excess * excess).min(2.0 * alpha_rad.sin().powi(2));
        let cl = cl + separated * ((2.0 * alpha_rad).sin() - cl);
        let dcl = cl - self.cl_cd0;
        let cd2 = if dcl >= 0.0 { self.cd2u } else { self.cd2l };
        let re_fac = (re.max(1e3) / self.re_ref.max(1e3)).powf(self.re_exp);
        let cd = (self.cd0 + cd2 * dcl * dcl) * re_fac + stall_cd;
        (cl, cd)
    }

    /// Angle of attack (rad) of the linear lift curve at `cl`.
    fn alpha_at(&self, cl: f64, mach: f64) -> f64 {
        (cl * Self::prandtl_glauert(mach) - self.cl0) / self.cla.max(1.0)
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

/// Brushless motor with its battery and speed controller (QPROP's model).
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
    /// `(Q_prop, I_amp, P_elec)` at propeller angular speed `omega` (rad/s) and `throttle in [0, 1]`.
    /// Driven faster than its voltage turns it, the motor brakes and returns
    /// current: `I_amp` and `P_elec` are negative.
    pub fn eval(&self, omega_prop: f64, throttle: f64) -> (f64, f64, f64) {
        let kv_rad = self.kv_rpm_per_v * (2.0 * PI / 60.0);
        let kq = 1.0 / kv_rad.max(1e-6);
        let omega_m = omega_prop * self.gear_ratio;
        let v_eff = self.voltage * throttle.clamp(0.0, 1.0);
        let emf = omega_m / kv_rad.max(1e-6);
        let i_amp = (v_eff - emf) / self.r_ohm.max(1e-6);
        let q_prop = kq * (i_amp - self.i0_amp) * self.gear_ratio;
        let p_elec = v_eff * i_amp;
        (q_prop, i_amp, p_elec)
    }
}

/// Design point of a minimum-induced-loss propeller; give one of the targets.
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

/// Flow at one blade radius, from the angle `phi` of the local velocity W to
/// the rotor plane.  The induced velocity is normal to W.
struct Section {
    w: f64,
    va: f64,
    vt: f64,
    /// circulation per blade that the helical wake allows at this angle
    gamma: f64,
}

impl Section {
    /// `blades` blades of tip radius `r_tip` at radius `r`, onset velocities
    /// `ua` (axial) and `ut` (tangential).
    fn at(phi: f64, blades: f64, r: f64, r_tip: f64, ua: f64, ut: f64) -> Section {
        let (sin, cos) = phi.sin_cos();
        let w = ua * sin + ut * cos;
        let (va, vt) = (w * sin - ua, ut - w * cos);
        // Prandtl tip factor with the wake's advance ratio lambda_w = (r/R) tan(phi)
        let lambda_w = (r / r_tip * phi.tan()).max(1e-9);
        let f = 0.5 * blades * (1.0 - r / r_tip) / lambda_w;
        let tip = 2.0 / PI * (-f).exp().acos();
        let helix = (1.0 + (4.0 * lambda_w * r_tip / (PI * blades * r)).powi(2)).sqrt();
        Section { w, va, vt, gamma: vt * 4.0 * PI * r / blades * tip * helix }
    }
}

/// Radial step of each station: up to halfway to its neighbours, the hub or the tip.
fn station_widths(radii: &[f64], hub: f64, tip: f64) -> Vec<f64> {
    let n = radii.len();
    (0..n)
        .map(|i| {
            let inner = if i == 0 { hub } else { 0.5 * (radii[i - 1] + radii[i]) };
            let outer = if i + 1 == n { tip } else { 0.5 * (radii[i] + radii[i + 1]) };
            (outer - inner).max(1e-6)
        })
        .collect()
}

/// Minimum-induced-loss blade at a design lift coefficient: the induced
/// efficiency tan(phi0) / tan(phi) is the same at every radius, and its value
/// follows from the thrust or power target.  Errors if no loading reaches the
/// target.
pub fn qmil_design(spec: &QmilSpec) -> Result<RotorGeometry, String> {
    let (target, by_thrust) = match (spec.thrust_target, spec.power_target) {
        (Some(t), _) => (t, true),
        (None, Some(p)) => (p, false),
        (None, None) => return Err("propeller design needs a thrust or a power target".into()),
    };
    if spec.blades == 0 {
        return Err("a propeller needs at least one blade".into());
    }
    if !(target > 0.0 && spec.radius > 0.0 && spec.rpm > 0.0 && spec.velocity > 0.0) {
        return Err("propeller design needs a positive target, radius, rpm and airspeed".into());
    }
    let blades = spec.blades as f64;
    let r_tip = spec.radius;
    let r_hub = spec.hub_radius.clamp(0.05 * r_tip, 0.6 * r_tip);
    let omega = spec.rpm * (2.0 * PI / 60.0);
    let n = spec.n_stations.clamp(8, 80);
    let dr = (r_tip - r_hub) / n as f64;
    let design_cl = spec.design_cl.clamp(0.15, 1.2);

    // blade, thrust and shaft power at induced efficiency 1 / (1 + loading)
    let blade = |loading: f64| -> (Vec<BladeStation>, f64, f64) {
        let (mut thrust, mut power) = (0.0, 0.0);
        let stations = (0..n)
            .map(|i| {
                let r = r_hub + (i as f64 + 0.5) * dr;
                let (ua, ut) = (spec.velocity, omega * r);
                let phi = ((1.0 + loading) * ua / ut).atan();
                let s = Section::at(phi, blades, r, r_tip, ua, ut);
                let chord = (2.0 * s.gamma / (s.w * design_cl)).clamp(0.005 * r_tip, 0.45 * r_tip);
                // the design value unless the chord met a limit
                let cl = 2.0 * s.gamma / (s.w * chord);
                let mach = s.w / A_SOUND;
                let alpha = spec.polar.alpha_at(cl, mach);
                let (cl, cd) = spec.polar.eval(alpha, s.w * chord / spec.nu.max(1e-9), mach);
                let q = 0.5 * spec.rho * s.w * s.w * chord * blades * dr;
                let (sin, cos) = phi.sin_cos();
                thrust += q * (cl * cos - cd * sin);
                power += q * (cl * sin + cd * cos) * ut;
                BladeStation { r, chord, beta_deg: (phi + alpha).to_degrees(), polar: spec.polar }
            })
            .collect();
        (stations, thrust, power)
    };
    let excess = |loading: f64| {
        let (_, thrust, power) = blade(loading);
        (if by_thrust { thrust } else { power }) - target
    };
    // first crossing on a geometric scan, then bisection
    let scan: Vec<f64> = (0..90).map(|k| 1e-4 * 1.25f64.powi(k)).collect();
    let Some(k) = scan.iter().position(|&s| excess(s) >= 0.0) else {
        let best = scan.iter().map(|&s| excess(s) + target).fold(f64::MIN, f64::max);
        let (what, unit) = if by_thrust { ("thrust", "N") } else { ("power", "W") };
        return Err(format!("no blade of radius {r_tip} m at {} rpm and {} m/s reaches a {what} of {target} {unit} (at most {best:.3} {unit})", spec.rpm, spec.velocity));
    };
    let (mut lo, mut hi) = (if k == 0 { 0.0 } else { scan[k - 1] }, scan[k]);
    for _ in 0..60 {
        let mid = 0.5 * (lo + hi);
        if excess(mid) < 0.0 {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    Ok(RotorGeometry { name: spec.name.clone(), blades: spec.blades, radius: r_tip, hub_radius: r_hub, stations: blade(hi).0 })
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

/// Angle of the local velocity where the blade's circulation equals the
/// wake's.  Between no induction and an axial flow for a loaded blade; below
/// the no-induction angle for one that extracts power.
fn inflow_angle(imbalance: impl Fn(f64) -> f64, phi0: f64) -> f64 {
    let (mut lo, mut hi) = if imbalance(phi0) >= 0.0 { (phi0, 0.5 * PI - 1e-6) } else { (0.5 * phi0, phi0) };
    for _ in 0..50 {
        let mid = 0.5 * (lo + hi);
        if imbalance(mid) >= 0.0 {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    0.5 * (lo + hi)
}

/// Blade-element / vortex solution at a given airspeed and rpm (no motor).
pub fn qprop_at_rpm(rotor: &RotorGeometry, velocity: f64, rpm: f64, rho: f64, nu: f64, a_sound: f64) -> QpropResult {
    let b = rotor.blades.max(1) as f64;
    let omega = rpm.max(1.0) * (2.0 * PI / 60.0);
    let r_tip = rotor.radius.max(1e-4);
    let ua = velocity.max(0.0);
    let radii: Vec<f64> = rotor.stations.iter().map(|s| s.r).collect();
    let mut thrust = 0.0;
    let mut torque = 0.0;
    let mut st_out = Vec::with_capacity(radii.len());

    for (st, dr) in rotor.stations.iter().zip(station_widths(&radii, rotor.hub_radius, r_tip)) {
        let beta = st.beta_deg.to_radians();
        let ut = omega * st.r;
        let state = |phi: f64| {
            let s = Section::at(phi, b, st.r, r_tip, ua, ut);
            let (re, mach) = (s.w * st.chord / nu.max(1e-9), s.w / a_sound.max(100.0));
            let (cl, cd) = st.polar.eval(beta - phi, re, mach);
            (s, re, mach, cl, cd)
        };
        let imbalance = |phi: f64| {
            let (s, _, _, cl, _) = state(phi);
            0.5 * s.w * st.chord * cl - s.gamma
        };
        let phi = inflow_angle(imbalance, ua.atan2(ut));
        let (s, re, mach, cl, cd) = state(phi);
        let (sin, cos) = phi.sin_cos();
        let q_loc = 0.5 * rho * s.w * s.w * st.chord;
        let dt_dr = b * q_loc * (cl * cos - cd * sin);
        let dq_dr = b * q_loc * (cl * sin + cd * cos) * st.r;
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
            va: s.va,
            vt: s.vt,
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

/// Propeller and motor together: the rpm where their torques balance at a
/// given airspeed and throttle.  A windmilling propeller turns the motor faster
/// than its no-load speed; one that cannot overcome the motor's friction stands
/// (10 rpm, the lowest speed considered).
pub fn qprop_coupled(rotor: &RotorGeometry, motor: &MotorModel, velocity: f64, throttle: f64, rho: f64, nu: f64, a_sound: f64) -> QpropResult {
    let rpm_max = (motor.kv_rpm_per_v * motor.voltage * throttle.clamp(0.05, 1.0) / motor.gear_ratio).max(100.0);
    let torques = |rpm: f64| {
        let q_prop = qprop_at_rpm(rotor, velocity, rpm, rho, nu, a_sound).torque;
        (motor.eval(rpm * (2.0 * PI / 60.0), throttle).0, q_prop)
    };
    let (mut lo, mut hi) = (10.0f64, rpm_max);
    for _ in 0..20 {
        let (q_mot, q_prop) = torques(hi);
        if q_mot <= q_prop {
            break;
        }
        (lo, hi) = (hi, 1.5 * hi);
    }
    for _ in 0..40 {
        let mid = 0.5 * (lo + hi);
        let (q_mot, q_prop) = torques(mid);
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

/// Gutin's estimate of the blade-passing tone: SPL in dB re 20 uPa at
/// `dist_m`, `theta_deg` from the thrust axis (90 = in the propeller plane).
pub fn xrotor_tonal_spl_db(rotor: &RotorGeometry, res: &QpropResult, dist_m: f64, theta_deg: f64, a_sound: f64) -> f64 {
    let blades = rotor.blades.max(1);
    let a = a_sound.max(100.0);
    let omega = res.rpm * (2.0 * PI / 60.0);
    // the loads act at an effective radius
    let r_eff = 0.75 * rotor.radius;
    let mach = (omega * r_eff / a).max(1e-6);
    let (sin, cos) = theta_deg.to_radians().sin_cos();
    let wave_number = blades as f64 * omega / a;
    let p_rms = wave_number / (2.0 * 2f64.sqrt() * PI * dist_m.max(0.5))
        * (res.thrust * cos - res.torque / (r_eff * mach)).abs()
        * bessel_j(blades, blades as f64 * mach * sin.abs()).abs();
    if p_rms > 1e-12 {
        20.0 * (p_rms / 20e-6).log10()
    } else {
        0.0
    }
}

/// Bessel function J_n(x) by its power series (x up to about 10).
fn bessel_j(n: usize, x: f64) -> f64 {
    let h = 0.5 * x;
    let mut term = (1..=n).fold(1.0, |t, k| t * h / k as f64);
    let mut sum = term;
    for k in 1..60 {
        term *= -h * h / (k * (n + k)) as f64;
        sum += term;
    }
    sum
}

#[cfg(test)]
mod tests {
    use super::*;

    fn spec(blades: usize, velocity: f64, thrust: f64) -> QmilSpec {
        QmilSpec {
            name: "10 in".into(),
            blades,
            radius: 0.127,
            hub_radius: 0.018,
            velocity,
            rpm: 9000.0,
            thrust_target: Some(thrust),
            power_target: None,
            design_cl: 0.55,
            rho: 1.225,
            nu: 1.5e-5,
            n_stations: 20,
            polar: BladeSectionPolar::default(),
        }
    }

    /// Design and analysis share one vortex model: analysing a design at its
    /// design point returns the target thrust at the design lift coefficient.
    #[test]
    fn analysis_reproduces_the_design_point() {
        for (blades, v, thrust) in [(2, 16.0, 6.0), (3, 16.0, 6.0), (2, 30.0, 4.0)] {
            let rotor = qmil_design(&spec(blades, v, thrust)).unwrap();
            let res = qprop_at_rpm(&rotor, v, 9000.0, 1.225, 1.5e-5, A_SOUND);
            assert!((res.thrust / thrust - 1.0).abs() < 1e-6, "{blades} blades at {v} m/s: {} N for {thrust} N", res.thrust);
            for s in res.stations.iter().filter(|s| s.chord > 0.0051 * rotor.radius) {
                assert!((s.cl - 0.55).abs() < 1e-6, "cl {} at r {}", s.cl, s.r);
            }
        }
    }

    #[test]
    fn unreachable_target_is_an_error() {
        let e = qmil_design(&spec(2, 16.0, 500.0)).unwrap_err();
        assert!(e.contains("at most"), "{e}");
    }

    #[test]
    fn a_propeller_without_blades_is_an_error() {
        assert!(qmil_design(&spec(0, 16.0, 6.0)).unwrap_err().contains("blade"));
    }

    /// Deep in stall a section is a flat plate, and the change to it is smooth.
    #[test]
    fn stalled_sections_behave_like_a_flat_plate() {
        let polar = BladeSectionPolar::default();
        let at = |deg: f64| polar.eval(deg.to_radians(), 1e5, 0.0);
        let (cl, cd) = at(90.0);
        assert!(cl.abs() < 0.05 && (1.9..2.2).contains(&cd), "cl {cl} cd {cd}");
        for deg in -90..90 {
            let (a, b) = (at(deg as f64), at(deg as f64 + 0.01));
            assert!((a.0 - b.0).abs() < 0.01 && (a.1 - b.1).abs() < 0.01, "{deg} deg: {a:?} {b:?}");
        }
    }

    /// The motor and the propeller turn with the same torque at any throttle,
    /// also when the airstream drives them.
    #[test]
    fn motor_and_propeller_torques_balance() {
        let rotor = qmil_design(&spec(2, 16.0, 6.0)).unwrap();
        let motor = MotorModel { kv_rpm_per_v: 1100.0, ..Default::default() };
        for throttle in [0.3, 0.5, 0.85] {
            let res = qprop_coupled(&rotor, &motor, 16.0, throttle, 1.225, 1.5e-5, A_SOUND);
            let (q, i, _) = motor.eval(res.rpm * (2.0 * PI / 60.0), throttle);
            assert!((q - res.torque).abs() < 1e-4, "throttle {throttle}: motor {q} propeller {} at {} rpm", res.torque, res.rpm);
            assert_eq!(i, res.current_amp);
            assert!(throttle > 0.3 || i < 0.0, "a windmilling propeller drives the motor: {i} A");
        }
    }

    /// Far above its design advance ratio a propeller brakes and drives the shaft.
    #[test]
    fn windmilling_gives_negative_thrust_and_torque() {
        let rotor = qmil_design(&spec(2, 16.0, 6.0)).unwrap();
        let res = qprop_at_rpm(&rotor, 25.0, 6500.0, 1.225, 1.5e-5, A_SOUND);
        assert!(res.thrust < 0.0 && res.torque < 0.0, "T {} Q {}", res.thrust, res.torque);
    }

    #[test]
    fn bessel_series() {
        // Abramowitz & Stegun, table 9.1
        for (n, x, j) in [(2, 1.0, 0.1149034849), (2, 5.0, 0.0465651163), (3, 2.0, 0.1289432495)] {
            assert!((bessel_j(n, x) - j).abs() < 1e-9, "J{n}({x}) = {}", bessel_j(n, x));
        }
    }

    #[test]
    fn design_motor_and_noise_end_to_end() {
        let spec = spec(2, 16.0, 6.0);
        let rotor = qmil_design(&spec).expect("qmil design");
        // Pitch should decrease monotonically from hub to tip
        assert!(rotor.stations.windows(2).all(|w| w[0].beta_deg > w[1].beta_deg));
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
    }
}
