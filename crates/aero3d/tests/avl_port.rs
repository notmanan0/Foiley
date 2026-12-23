//! The AVL port against properties that any vortex lattice and rigid body have,
//! and against how AVL reads its files and commands.
use foiley_aero3d::avl::{self, build_dynamics, compute_derivatives, solve_run_case, AvlLattice, AvlSession, AvlSolution, AvlState, AvlSystem, RunCase, TrimConstraint, TrimVar};
use foiley_core::{Progress, Vec3};

fn system(text: &str) -> AvlSystem {
    AvlSystem::build(AvlLattice::build(&avl::parse_avl(text, None).unwrap(), None).unwrap(), &Progress::none()).unwrap()
}

fn at(sys: &AvlSystem, alpha_deg: f64) -> AvlSolution {
    sys.evaluate(&AvlState { alpha_deg, ..Default::default() })
}

fn close(a: f64, b: f64, tol: f64, what: &str) {
    assert!((a - b).abs() <= tol * b.abs().max(1e-3), "{what}: {a} vs {b}");
}

/// A rectangular wing of span 8 and chord 1; `surface` holds extra keyword
/// lines, `section` those of both sections.
fn wing(header: &str, spacing: &str, surface: &str, section: &str) -> String {
    format!("wing\n0\n{header}\n8 1 8\n0.25 0 0\nSURFACE\nw\n{spacing}\n{surface}SECTION\n0 0 0 1 0\n{section}SECTION\n0 4 0 1 0\n{section}")
}

const DUP: &str = "YDUPLICATE\n0\n";

fn plain(surface: &str, section: &str) -> String {
    wing("0 0 0", "8 1 12 1", &format!("{DUP}{surface}"), section)
}

/// A wing with a tail and a fin; lengths are multiplied by `l`.
fn glider(l: f64) -> String {
    let n = |v: &[f64]| v.iter().map(|x| format!("{}", x * l)).collect::<Vec<_>>().join(" ");
    let section = |v: &[f64], incidence: f64, extra: &str| format!("SECTION\n{} {incidence}\n{extra}", n(v));
    let mut t = format!("glider\n0\n0 0 0\n{} {}\n{}\n0.015\n", 0.8 * l * l, n(&[0.2, 4.0]), n(&[0.06, 0.0, 0.0]));
    t += "SURFACE\nwing\n6 1 12 1\nYDUPLICATE\n0\n";
    t += &section(&[0.0, 0.0, 0.0, 0.22], 2.0, "");
    t += &section(&[0.02, 2.0, 0.25, 0.16], 1.0, "");
    t += "SURFACE\ntail\n4 1 6 1\nYDUPLICATE\n0\n";
    t += &section(&[1.0, 0.0, 0.05, 0.14], 0.0, "CONTROL\nelevator 1 0 0 1 0 1\n");
    t += &section(&[1.02, 0.35, 0.05, 0.1], 0.0, "CONTROL\nelevator 1 0 0 1 0 1\n");
    t += "SURFACE\nfin\n4 1 6 1\n";
    t += &section(&[1.0, 0.0, -0.1, 0.16], 0.0, "CONTROL\nrudder 1 0.5 0 0 1 1\n");
    t += &section(&[1.05, 0.0, 0.3, 0.1], 0.0, "CONTROL\nrudder 1 0.5 0 0 1 1\n");
    t
}

fn glider_mass(l: f64) -> String {
    // the same bodies measured in units of 1 / l metres and grams
    format!("Lunit = {} m\nMunit = 0.001 kg\ng = 9.81\nrho = 1.225\n900 {} 0 {} {} {} {} 0 {} 0 ! all\n", 1.0 / l, 0.07 * l, 0.02 * l, 210.0 * l * l, 60.0 * l * l, 260.0 * l * l, 4.0 * l * l)
}

fn session(l: f64) -> AvlSession {
    let mut s = AvlSession::default();
    s.set_aircraft(avl::parse_avl(&glider(l), None).unwrap());
    s.mass = Some(avl::parse_mass(&glider_mass(l)).unwrap());
    s.apply_mass_to_cases();
    let c = &mut s.cases[0];
    c.velocity = 7.0;
    c.constraints = vec![(TrimVar::Alpha, TrimConstraint::Cl(0.4)), (TrimVar::Control("elevator".into()), TrimConstraint::Cm(0.0))];
    s
}

/// An aircraft drawn in inches with a mass file that says so flies like the
/// same one in metres.
#[test]
fn length_units_of_the_mass_file_apply_to_the_geometry() {
    let modes = |l: f64| {
        let mut s = session(l);
        s.ensure_dynamics().unwrap();
        let st = s.last_state.clone().unwrap();
        (st.alpha_deg, st.controls[0], s.last_dyn.unwrap().modes.iter().map(|m| (m.re, m.im)).collect::<Vec<_>>())
    };
    let (metres, inches) = (modes(1.0), modes(1.0 / 0.0254));
    close(inches.0, metres.0, 1e-6, "alpha");
    close(inches.1, metres.1, 1e-6, "elevator");
    for (a, b) in inches.2.iter().zip(&metres.2) {
        assert!((a.0 - b.0).abs() < 1e-5 && (a.1 - b.1).abs() < 1e-5, "{a:?} vs {b:?}");
    }
}

/// `NOWAKE`: no circulation leaves the surface, so it carries a moment and no lift.
#[test]
fn a_surface_without_a_wake_carries_no_net_lift() {
    let (with, without) = (at(&system(&plain("", "")), 5.0), at(&system(&plain("NOWAKE\n", "")), 5.0));
    assert!(with.cl > 0.35);
    assert!(without.cl.abs() < 0.01 * with.cl, "CL {}", without.cl);
    assert!(without.strips.iter().all(|s| s.gamma.abs() < 1e-10));
    assert!(without.cm_mom.abs() > 0.05, "Cm {}", without.cm_mom);
}

/// Between two sections the surface is a straight loft, so writing down the
/// section halfway changes nothing but the last digits: the chord of the loft
/// is 0.2499 there, and AVL's planform is linear in the chords given.
#[test]
fn twist_and_taper_make_a_straight_loft() {
    let text = |halfway: bool| {
        let n = if halfway { "4 0" } else { "8 0" };
        let (c0, c1, twist) = (0.4, 0.1, -6f64.to_radians());
        let (sin, cos) = (0.5 * c1 * twist.sin(), 0.5 * (c0 + c1 * twist.cos()));
        let middle = format!("SECTION\n0 1 0 0.25 {} {n}\n", sin.atan2(cos).to_degrees());
        format!("t\n0\n0 0 0\n1 0.25 4\n0 0 0\nSURFACE\nw\n6 1\n{DUP}SECTION\n0 0 0 {c0} 0 {n}\n{}SECTION\n0 2 0 {c1} -6 1 0\n", if halfway { middle.as_str() } else { "" })
    };
    let (two, three) = (system(&text(false)), system(&text(true)));
    for alpha in [0.0, 5.0] {
        close(at(&two, alpha).cl, at(&three, alpha).cl, 3e-4, "CL");
    }
    // most of the chord is at the root, so the twist acts less than a linear one
    let tip = two.lat.strips.iter().map(|s| s.ainc_rad.to_degrees()).nth(4).unwrap();
    assert!(tip > -2.6, "{tip}");
}

/// AVL's own files: names, signs of the inertia tensor, `CDo`, and values
/// that the case leaves to the geometry file.
#[test]
fn run_files_written_by_avl_are_understood() {
    let base = RunCase { mach: 0.1, cdp: 0.02, cog: Vec3::new(3.0, 0.0, 0.0), ..Default::default() };
    let text = " Run case  1:  bank\n\n alpha ->  CL          =  0.7\n rudder       ->  Cn yaw  mom =   0.00000\n CDo       =  0.017\n turn_rad. =   0.0 m\n Izx = -0.0017 kg-m^2\n visc CL_u = 0.2\n nonsense = 4\n\n Run case 2: rest\n elevation = 3 deg\n";
    let (cases, notes) = avl::parse_run_from(text, &base);
    assert_eq!(cases.len(), 2);
    assert_eq!((cases[0].cdp, cases[0].mach, cases[0].cog.x), (0.017, 0.1, 3.0));
    assert_eq!(cases[0].constraints, vec![(TrimVar::Alpha, TrimConstraint::Cl(0.7)), (TrimVar::Control("rudder".into()), TrimConstraint::Cn(0.0))]);
    assert_eq!(cases[0].inertia.unwrap().ixz, 0.0017);
    assert_eq!(cases[0].visc, [0.0, 0.2, 0.0, 0.0]);
    assert_eq!((cases[0].elevation_deg, cases[1].elevation_deg, cases[1].cdp), (None, Some(3.0), 0.02));
    assert!(notes.len() == 1 && notes[0].contains("nonsense"), "{notes:?}");
}

/// Factors and offsets of a mass file act on the rows below them.
#[test]
fn mass_files_apply_factors_and_offsets() {
    let m = avl::parse_mass("Lunit = 0.5 m\n2 1 0 0\n* 1.25\n+ 0 3.4 0 0\n2 1 0 0 ! pod\nnot a row\n").unwrap();
    assert_eq!((m.items[0].mass, m.items[0].xyz.x), (2.0, 1.0));
    assert_eq!((m.items[1].mass, m.items[1].xyz.x, m.items[1].name.as_str()), (2.5, 4.4, "pod"));
    assert_eq!(m.warnings.len(), 1);
}

fn script(s: &mut AvlSession, text: &str) -> String {
    let mut out = Vec::new();
    s.run_stream(text.as_bytes(), &mut out).unwrap();
    String::from_utf8(out).unwrap()
}

/// A number in OPER selects the run case, and nothing old is shown after a change.
#[test]
fn oper_selects_cases_and_forgets_old_results() {
    let mut s = session(1.0);
    let mut second = s.cases[0].clone();
    second.name = "sideslip".into();
    second.constraints.push((TrimVar::Beta, TrimConstraint::BetaDeg(5.0)));
    s.cases.push(second);
    let out = script(&mut s, "OPER\n2\nX\n9\n\n");
    assert!(out.contains("sideslip") && out.contains("run case 9 does not exist"), "{out}");
    assert_eq!(s.last_state.as_ref().unwrap().beta_deg, 5.0);
    // the modes follow the airspeed and the mass of the M menu
    let roll = |s: &AvlSession| s.last_dyn.as_ref().unwrap().modes[0].re;
    script(&mut s, "OPER\n1\n\nMODE\nN\n\n");
    let first = roll(&s);
    script(&mut s, "OPER\nM\nV 14\n\n\nMODE\nN\n\n");
    close(roll(&s), 2.0 * first, 0.02, "roll root at twice the speed");
    script(&mut s, "OPER\nM\nIXX 0.42\nIZZ 0.52\n\n\nMODE\nN\n\n");
    assert!(roll(&s) > 0.8 * 2.0 * first, "a larger Ixx slows the roll mode: {} vs {}", roll(&s), 2.0 * first);
    let out = script(&mut s, "OPER\nM\nXYZ 3\nV -4\n\nD7 D7 3\nD1 D2 3\n\n");
    for part in ["XYZ 3: unknown parameter", "V -4: must be positive", "there is no control 7", "its own deflection"] {
        assert!(out.contains(part), "{part}: {out}");
    }
}

/// AVL's scripts name the file on the line after the command.
#[test]
fn output_files_may_be_named_on_the_next_line() {
    let dir = std::env::temp_dir().join(format!("foiley avl {}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let path = |name: &str| dir.join(name).display().to_string();
    let mut s = session(1.0);
    let out = script(&mut s, &format!("OPER\nX\nST {}\nST\n{}\nFT\nHM\n\nMODE\nS\n{}\n\n", path("a.st"), path("b.st"), path("b.sys")));
    let read = |name: &str| std::fs::read_to_string(dir.join(name)).unwrap();
    let (a, b, sys) = (read("a.st"), read("b.st"), read("b.sys"));
    std::fs::remove_dir_all(&dir).unwrap();
    assert_eq!(a, b);
    assert!(sys.contains("Control Matrix B") && !out.contains("not recognized"), "{out}");
}

/// The airspeed has no default: AVL refuses to guess it, too.
#[test]
fn modes_need_an_airspeed() {
    let mut s = session(1.0);
    s.cases[0].velocity = 0.0;
    assert!(s.ensure_dynamics().unwrap_err().contains("velocity"));
}

/// Half a wing with its image in the symmetry plane is the whole wing, in
/// ground effect as well.
#[test]
fn half_models_in_ground_effect() {
    let full = at(&system(&wing("0 1 -1", "8 1 12 1", DUP, "")), 4.0);
    let half = at(&system(&wing("1 1 -1", "8 1 12 1", "", "")), 4.0);
    for (h, f, what) in [(half.cl, full.cl, "CL"), (half.cl_ff, full.cl_ff, "CLff"), (half.cd_ff, full.cd_ff, "CDff"), (half.oswald_e, full.oswald_e, "e")] {
        close(h, f, 1e-9, what);
    }
}

/// Keywords as AVL reads them, and a message for what is ignored.
#[test]
fn geometry_keywords() {
    let cl = |text: &str| at(&system(text), 0.0).cl;
    let turned = cl(&plain("ANGLE\n5\n", ""));
    assert!(turned > 0.35);
    assert_eq!(cl(&plain("AINC\n5\n", "")), turned);
    let typo = avl::parse_avl(&plain("ANGEL\n5\n", ""), None).unwrap();
    assert!(typo.warnings.iter().any(|w| w.contains("ANGEL") && w.contains("line 11")), "{:?}", typo.warnings);
    // no strips on the surface line: the sections have them
    let own = |spacing: &str| wing("0 0 0", spacing, DUP, "").replace("0 0 0 1 0\n", "0 0 0 1 0 12 1\n");
    assert_eq!(cl(&own("8 1 0 0").replace(DUP, "YDUPLICATE\n0\nANGLE\n5\n")), cl(&own("8 1").replace(DUP, "YDUPLICATE\n0\nANGLE\n5\n")));
    // commas separate numbers
    let ac = avl::parse_avl(&wing("0, 0, 0", "6 1.0, 12, -2.0", DUP, ""), None).unwrap();
    assert_eq!((ac.surfaces[0].nspan, ac.surfaces[0].sspace), (Some(12), Some(-2.0)));
    // the scale applies before the shift, and the last of each counts
    let sys = system(&plain("TRANSLATE\n10 0 0\nSCALE\n3 1 1\nSCALE\n2 1 1\n", ""));
    assert_eq!((sys.lat.strips[0].le_a.x, sys.lat.strips[0].chord), (10.0, 2.0));
    let ac = avl::parse_avl(&plain("", "CLAF\n2.5\n"), None).unwrap();
    assert!(ac.surfaces[0].sections[0].claf == 1.0 && ac.warnings[0].contains("CLAF"));
}

/// Numbers in the title of a foil file are not coordinates, and a body file
/// may have a curved centreline and different stations above and below.
#[test]
fn coordinate_files_of_foils_and_bodies() {
    let dir = std::env::temp_dir().join(format!("foiley avl files {}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let foil = foiley_foil2d::Foil::naca("4412").unwrap();
    let lines: String = foil.x.iter().zip(&foil.y).map(|(x, y)| format!("{x:.6} {y:.6}\n")).collect();
    let cl = |title: &str| {
        std::fs::write(dir.join("af.dat"), format!("{title}\n{lines}")).unwrap();
        let ac = avl::parse_avl(&plain("", "AFILE\naf.dat\n"), Some(&dir)).unwrap();
        at(&AvlSystem::build(AvlLattice::build(&ac, None).unwrap(), &Progress::none()).unwrap(), 0.0).cl
    };
    let named = cl("NACA 4412");
    assert!(named > 0.3);
    for title in ["NACA 44 12", "RG 15 8.9", "NACA 4412\n-2.0 3.0 -2.5 3.5"] {
        assert_eq!(cl(title), named, "{title}");
    }
    // radius 0.1 sin(pi x / 4) about a line rising by 0.05 per unit length
    let r = |x: f64| 0.1 * (std::f64::consts::PI * x / 4.0).sin();
    let upper = (0..=20).rev().map(|k| 0.2 * k as f64).map(|x| (x, 0.05 * x + r(x)));
    let lower = (1..=16).map(|k| 0.25 * k as f64).map(|x| (x, 0.05 * x - r(x)));
    let body: String = upper.chain(lower).map(|(x, z)| format!("{x} {z}\n")).collect();
    std::fs::write(dir.join("body.dat"), format!("body 7 of 9\n{body}")).unwrap();
    let ac = avl::parse_avl(&(plain("", "") + "BODY\nb\n12 1\nBFILE\nbody.dat\n"), Some(&dir)).unwrap();
    let b = &ac.bodies[0];
    for ((x, radius), z) in b.profile.iter().zip(&b.camber) {
        assert!((radius - r(*x)).abs() < 2e-3 && (z - 0.05 * x).abs() < 2e-3, "x {x}: radius {radius} height {z}");
    }
    std::fs::remove_dir_all(&dir).unwrap();
}

/// The hinge moment counts the part of a panel behind the hinge, and works
/// through the gain.
#[test]
fn hinge_moments_follow_the_flap() {
    let moment = |panels: usize, gain: f64| {
        let text = wing("0 0 0", &format!("{panels} 0 8 1"), DUP, &format!("CONTROL\nflap {gain} 0.7 0 0 0 1\n"));
        system(&text).evaluate(&AvlState { controls: vec![5.0], ..Default::default() }).hinge_moments[0].c_hinge
    };
    let edge = moment(10, 1.0);
    assert!(edge < -0.004, "{edge}");
    close(moment(7, 1.0), edge, 0.15, "a hinge inside a panel");
    // twice the flap angle, and twice the lever of the control
    close(moment(10, 2.0), 4.0 * edge, 0.01, "gain 2");
}

/// Turning a whole surface with a control is the same as turning its sections.
#[test]
fn controls_act_in_the_actual_stream() {
    let lift = |incidence: f64, control: f64, alpha: f64| {
        let text = plain(&format!("ANGLE\n{incidence}\n"), "CONTROL\nall 1 0 0 1 0 1\n");
        system(&text).evaluate(&AvlState { alpha_deg: alpha, controls: vec![control], ..Default::default() }).cl
    };
    for alpha in [0.0, 20.0] {
        let step = 0.02;
        let by_control = lift(0.0, step, alpha) - lift(0.0, -step, alpha);
        let by_incidence = lift(step, 0.0, alpha) - lift(-step, 0.0, alpha);
        close(by_control, by_incidence, 1e-4, "lift of the control");
    }
}

/// `NOALBE` hides the freestream and the rotation of the aircraft from a surface.
#[test]
fn noalbe_surfaces_feel_no_rotation() {
    let sys = system(&plain("NOALBE\n", ""));
    let s = sys.evaluate(&AvlState { alpha_deg: 5.0, pb2v: 0.1, qc2v: 0.05, ..Default::default() });
    assert!(s.gamma.iter().all(|g| *g == 0.0) && s.cl == 0.0 && s.cl_mom == 0.0);
}

/// Section drag follows the strip's own lift, in any order of the points, and
/// acts on the forces along the axes.
#[test]
fn section_drag() {
    let v_tail = |points: &str| format!("v\n0\n0 0 0\n4 1 4\n0 0 0\n0.02\nSURFACE\nv\n6 1 10 1\n{DUP}CDCL\n{points}\nSECTION\n0 0 0 1 0\nSECTION\n0 2 2 1 0\n");
    let sys = system(&v_tail("-1 0.02 0 0.01 1 0.02"));
    let s = at(&sys, 5.0);
    let strip = &s.strips[4];
    // the force on a strip is normal to it, so its lift is more than the part upwards
    let normal: f64 = s.elements[strip_range(&sys, 4)].iter().zip(&sys.lat.vortices[strip_range(&sys, 4)]).map(|(e, v)| e.dcp * v.area).sum::<f64>() / strip.area;
    close(strip.cl, normal, 0.03, "strip cl");
    close(strip.cdv, 0.01 + 0.01 * strip.cl * strip.cl, 1e-6, "strip cdv");
    let shuffled = at(&system(&v_tail("1 0.02 0 0.01 -1 0.02")), 5.0);
    assert_eq!(shuffled.cdv, s.cdv);
    let level = at(&sys, 0.0);
    close(-level.cx, level.cdv, 1e-6, "axial force of the drag");
}

fn strip_range(sys: &AvlSystem, k: usize) -> std::ops::Range<usize> {
    sys.lat.strips[k].vortices.clone()
}

/// A wing of an inner and an outer surface that form one component is the
/// same on both sides.
#[test]
fn mirrored_copies_belong_to_their_component() {
    let half = |name: &str, y0: f64, y1: f64| format!("SURFACE\n{name}\n6 1 10 1\nCOMPONENT\n1\n{DUP}SECTION\n0 {y0} {} 1 2\nSECTION\n0 {y1} {} 1 2\n", 0.1 * y0, 0.1 * y1);
    let text = format!("w\n0\n0 0 0\n8 1 8\n0 0 0\n{}{}", half("inner", 0.0, 2.0), half("outer", 2.0, 4.0));
    let s = at(&system(&text), 3.0);
    assert!(s.cl > 0.3 && s.cl_body.abs() < 1e-9 && s.cy.abs() < 1e-9 && s.cn_body.abs() < 1e-9, "Cl {} CY {}", s.cl_body, s.cy);
}

/// Derivatives in body axes are with respect to rates about the body axes.
#[test]
fn body_axis_rate_derivatives() {
    let sys = system(&glider(1.0));
    let st = AvlState { alpha_deg: 10.0, ..Default::default() };
    let d = compute_derivatives(&sys, &st);
    let (sa, ca) = st.alpha_deg.to_radians().sin_cos();
    let h = 1e-4;
    // a rate about a body axis has parts about both stability axes
    for (col, (p, r)) in [(3, (ca, -sa)), (5, (sa, ca))] {
        let roll = |k: f64| {
            let s = sys.evaluate(&AvlState { pb2v: k * p, rb2v: k * r, ..st.clone() });
            [s.cy, s.cl_body, s.cn_body]
        };
        let (a, b) = (roll(h), roll(-h));
        for (k, row) in [1, 3, 5].into_iter().enumerate() {
            close(d.body_derivs[row][col], (a[k] - b[k]) / (2.0 * h), 1e-4, "body rate derivative");
        }
    }
}

/// Without a pitch angle the flight is level; with one it is the pitch of the
/// body, so level flight is at the angle of attack.
#[test]
fn elevation_is_the_pitch_of_the_body() {
    let mut s = session(1.0);
    s.ensure_dynamics().unwrap();
    let level = s.last_dyn.clone().unwrap();
    assert!(level.theta0_rad.abs() < 1e-12);
    s.cases[0].elevation_deg = Some(s.last_state.as_ref().unwrap().alpha_deg);
    s.last_dyn = None;
    s.ensure_dynamics().unwrap();
    for (a, b) in s.last_dyn.unwrap().modes.iter().zip(&level.modes) {
        assert!((a.re - b.re).abs() < 1e-9 && (a.im - b.im).abs() < 1e-9);
    }
}

fn q_s(case: &RunCase, sys: &AvlSystem) -> f64 {
    0.5 * case.density * case.velocity * case.velocity * sys.lat.sref
}

/// Longitudinal and lateral motion are independent in level flight; in a
/// banked turn the turn rate couples them.
#[test]
fn dynamics_in_a_steady_turn() {
    let s = session(1.0);
    let sys = {
        let mut lat = AvlLattice::build(s.aircraft.as_ref().unwrap(), None).unwrap();
        lat.ref_xyz = s.cases[0].cog;
        AvlSystem::build(lat, &Progress::none()).unwrap()
    };
    let turn = |bank: f64| {
        let mut case = s.cases[0].clone();
        case.bank_deg = bank;
        let phi = bank.to_radians();
        // lift carries the weight, the turn rate follows from the bank
        let q = 0.5 * case.density * sys.lat.sref * 0.4;
        case.velocity = (case.mass * case.gravity / (q * phi.cos())).sqrt();
        let rate = case.gravity * phi.tan() / case.velocity;
        case.qc2v = rate * phi.sin() * sys.lat.cref / (2.0 * case.velocity);
        case.rb2v = rate * phi.cos() * sys.lat.bref / (2.0 * case.velocity);
        for (v, c) in [(TrimVar::Beta, TrimConstraint::Crm(0.0)), (TrimVar::Control("rudder".into()), TrimConstraint::Cn(0.0))] {
            case.constraints.push((v, c));
        }
        let (st, _) = solve_run_case(&sys, &case).unwrap();
        // the drag changes with sideslip in the unsymmetric flow of a turn
        let drag = |d: f64| sys.evaluate(&AvlState { beta_deg: st.beta_deg + d.to_degrees(), ..st.clone() }).cd;
        let x_v = -(drag(1e-4) - drag(-1e-4)) / 2e-4 * q_s(&case, &sys) / (case.mass * case.velocity);
        (build_dynamics(&sys, &case, case.inertia.unwrap(), &st).unwrap(), rate, x_v)
    };
    let (level, ..) = turn(0.0);
    // longitudinal and lateral motion are independent without a bank
    for r in [0, 1, 2] {
        for c in [4, 5, 6] {
            assert!(level.a_12[r][c].abs() < 1e-6 && level.a_12[c][r].abs() < 1e-6, "A[{r}][{c}]");
        }
    }
    let (banked, rate, x_v) = turn(45.0);
    assert!(banked.modes.iter().all(|m| m.re.is_finite()));
    // gyroscopic terms: the velocity turns with the aircraft
    let phi = 45f64.to_radians();
    close(banked.a_12[0][4], rate * phi.cos() + x_v, 0.02, "u due to v");
    close(banked.a_12[3][7], -rate, 0.05, "pitch rate due to bank");
}

/// Totals printed by AVL 3.52 itself for the same input files.
#[test]
fn totals_printed_by_avl() {
    let rect = |section: &str| wing("0 0 0", "8 1 20 1", DUP, section);
    let taper = rect("").replace("0 4 0 1 0", "0.3 4 0.2 0.4 -2");
    let flap = "CONTROL\nflap 1 0.7 0 0 0 1\n";
    // geometry, alpha, beta, flap; CLtot, CDind, CDff, Cmtot
    let cases = [
        ("rectangle", rect(""), 5.0, 0.0, 0.0, [0.39912, 0.0065150, 0.0065391, 0.00318]),
        ("taper, sweep, twist", taper.clone(), 5.0, 0.0, 0.0, [0.27901, 0.0032437, 0.0031693, -0.01784]),
        ("the same in sideslip", taper, 5.0, 4.0, 0.0, [0.27768, 0.0032068, 0.0031624, -0.01775]),
        ("camber", rect("NACA\n2412\n"), 0.0, 0.0, 0.0, [0.17093, 0.0012231, 0.0012233, -0.05020]),
        ("part of a camber line", rect("NACA 0.1 0.8\n2412\n"), 5.0, 0.0, 0.0, [0.50657, 0.0105514, 0.0105917, -0.03271]),
        ("lift-slope factor", rect("CLAF\n1.1\n"), 5.0, 0.0, 0.0, [0.42712, 0.0074261, 0.0074536, 0.01367]),
        ("flap", rect(flap), 2.0, 0.0, 10.0, [0.66331, 0.0182686, 0.0182803, -0.10403]),
    ];
    for (name, text, alpha_deg, beta_deg, flap, avl) in cases {
        let sys = system(&text);
        let controls = vec![flap; sys.lat.control_names.len()];
        let s = sys.evaluate(&AvlState { alpha_deg, beta_deg, controls, ..Default::default() });
        for (k, (ours, theirs)) in [s.cl, s.cdi, s.cd_ff, s.cm_mom].into_iter().zip(avl).enumerate() {
            let digit = if k == 1 || k == 2 { 1e-6 } else { 2e-5 };
            assert!((ours - theirs).abs() < digit, "{name}, column {k}: {ours} against {theirs}");
        }
    }
}

/// Modes printed by AVL 3.52 for the same glider, moved so that its centre of
/// gravity is the origin of the drawing.  AVL takes the inertia of the air
/// about that origin, so its modes depend on where the drawing starts.
#[test]
fn modes_printed_by_avl() {
    let mut s = session(1.0);
    s.ensure_dynamics().unwrap();
    close(s.last_state.as_ref().unwrap().alpha_deg, 2.71673, 1e-5, "alpha");
    let modes = s.last_dyn.unwrap().modes;
    for (re, im) in [(-50.7206, 0.0), (-19.7036, 5.92059), (-2.17345, 3.90477), (-0.120676, 0.835878), (0.0245431, 0.0)] {
        let near = modes.iter().map(|m| (m.re - re).hypot(m.im - im)).fold(f64::MAX, f64::min);
        assert!(near < 2e-4 * f64::hypot(re, im).max(0.5), "{re} {im}: {near} away, {modes:?}");
    }
}

/// A design variable without a weight has the weight 1. The part of the chord
/// to use stands on the keyword line; what follows a quoted file name is left out.
#[test]
fn optional_numbers_of_section_keywords() {
    let ac = avl::parse_avl(&plain("", "DESIGN\ntwist\n"), None).unwrap();
    assert_eq!(ac.surfaces[0].sections[0].designs[0].weight, 1.0);
    let ac = avl::parse_avl(&plain("", "AFILE 0.1 0.8\n\"my foil.dat\" 7 8\n"), None).unwrap();
    match &ac.surfaces[0].sections[0].foil {
        avl::SectionFoil::File { path, x1, x2 } => assert_eq!((path.as_str(), *x1, *x2), ("my foil.dat", 0.1, 0.8)),
        other => panic!("{other:?}"),
    }
}
