//! AVL-compatible vortex lattice (after Drela & Youngren's AVL 3.52): geometry,
//! mass and run files, slender bodies, trim, derivatives, flight dynamics and
//! the interactive menus of `foiley avl`.

pub mod body;
pub mod bridge;
pub mod cli;
pub mod dynamics;
pub mod lattice;
pub mod model;
pub mod oper;
pub mod output;
pub mod parse;
pub mod solver;

pub use bridge::{plane_to_avl, plane_to_mass};
pub use cli::AvlSession;
pub use dynamics::{build_dynamics, simulate_12state, AvlDynamics, AvlMode};
pub use lattice::{avl_spacing, AvlLattice};
pub use model::*;
pub use oper::{compute_derivatives, solve_run_case, AvlDerivatives, ControlDeriv};
pub use parse::{parse_avl, parse_bfile, parse_mass, parse_run, parse_run_from};
pub use solver::{AvlSolution, AvlState, AvlSystem};

#[cfg(test)]
mod tests {
    use super::*;
    use foiley_core::{Progress, Vec3};

    const RECT_WING_AVL: &str = r#"
Test Glider
0.0
0 0 0.0
2.0 0.5 4.0
0.15 0.0 0.0
0.015

SURFACE
Main Wing
6 1.0 10 1.0
YDUPLICATE
0.0
COMPONENT
1
CDCL
-0.5 0.020 0.2 0.008 1.2 0.030

SECTION
0.0 0.0 0.0 0.5 0.0
NACA
2412
CLAF
1.05
CONTROL
aileron 1.0 0.75 0.0 0.0 0.0 -1.0
DESIGN
twist 1.0

SECTION
0.0 2.0 0.1 0.5 -2.0
NACA
2412
CLAF
1.05
CONTROL
aileron 1.0 0.75 0.0 0.0 0.0 -1.0
DESIGN
twist 1.0

SURFACE
Horizontal Tail
4 1.0 6 1.0
YDUPLICATE
0.0
TRANSLATE
1.8 0.0 0.1
COMPONENT
2

SECTION
0.0 0.0 0.0 0.25 -1.0
NACA
0009
CONTROL
elevator 1.0 0.65 0.0 0.0 0.0 1.0

SECTION
0.0 0.6 0.0 0.25 -1.0
NACA
0009
CONTROL
elevator 1.0 0.65 0.0 0.0 0.0 1.0

SURFACE
Vertical Fin
4 1.0 5 1.0
TRANSLATE
1.8 0.0 0.1
COMPONENT
3

SECTION
0.0 0.0 0.0 0.25 0.0
NACA
0009
CONTROL
rudder 1.0 0.65 0.0 0.0 0.0 1.0

SECTION
0.0 0.0 0.45 0.18 0.0
NACA
0009
CONTROL
rudder 1.0 0.65 0.0 0.0 0.0 1.0
"#;

    #[test]
    fn avl_parses_trims_controls_hinges_vm_and_12state_dynamics() {
        let ac = parse_avl(RECT_WING_AVL, None).expect("parse avl");
        assert_eq!(ac.surfaces.len(), 3);
        let lat = AvlLattice::build(&ac, None).expect("build lattice");
        assert_eq!(lat.control_names.len(), 3);
        assert_eq!(lat.design_names.len(), 1);

        let sys = AvlSystem::build(lat, &Progress::none()).expect("build system");

        // Coupled trim: CL = 0.5 via alpha, Cm = 0 via elevator
        let mut case = RunCase {
            velocity: 15.0,
            mass: 2.5,
            cog: Vec3::new(0.15, 0.0, 0.0),
            constraints: vec![
                (TrimVar::Alpha, TrimConstraint::Cl(0.5)),
                (TrimVar::Control("elevator".into()), TrimConstraint::Cm(0.0)),
            ],
            inertia: Some(LumpedMass {
                mass: 2.5,
                cog: Vec3::new(0.15, 0.0, 0.0),
                ixx: 0.35,
                iyy: 0.25,
                izz: 0.55,
                ..Default::default()
            }),
            ..Default::default()
        };
        let (st, sol) = solve_run_case(&sys, &case).expect("solve coupled trim");
        assert!((sol.cl - 0.5).abs() < 1e-6, "CL={}", sol.cl);
        assert!(sol.cm_mom.abs() < 1e-6, "Cm={}", sol.cm_mom);
        assert!(sol.cd_ff > 0.0 && sol.oswald_e > 0.5 && sol.oswald_e < 1.2, "CDff={} e={}", sol.cd_ff, sol.oswald_e);
        assert_eq!(sol.hinge_moments.len(), 3);
        assert!(sol.strips.iter().any(|s| s.bend_x.abs() > 0.0 && s.shear_z.abs() > 0.0));

        // Derivatives: statically stable, negative roll/pitch/yaw damping
        let derivs = compute_derivatives(&sys, &st);
        assert!(derivs.cla > 3.5 && derivs.cla < 6.0, "CLa={}", derivs.cla);
        assert!(derivs.cma < 0.0, "Cma={}", derivs.cma);
        assert!(derivs.clp < 0.0, "Clp={}", derivs.clp);
        assert!(derivs.cmq < 0.0, "Cmq={}", derivs.cmq);
        assert!(derivs.cnr < 0.0, "Cnr={}", derivs.cnr);
        assert_eq!(derivs.control_derivs.len(), 3);
        assert_eq!(derivs.design_derivs.len(), 1);

        // 12-state flight dynamics & RK4 simulation
        let dyn_sys = build_dynamics(&sys, &case, case.inertia.unwrap(), &st).expect("dynamics");
        assert_eq!(dyn_sys.modes.len(), 8);
        let hist = simulate_12state(&dyn_sys, [0.0, 0.0, 0.0, 0.05, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0], 2.0, 0.02, |_, u| u.fill(0.0));
        assert!(hist.len() > 50);
        assert!(hist.last().unwrap().1.iter().all(|v| v.is_finite()));

        // Prandtl-Glauert Mach compressibility increases lift slope (~1/beta)
        let lat_m = AvlLattice::build(&ac, Some(0.6)).expect("mach lattice");
        let sys_m = AvlSystem::build(lat_m, &Progress::none()).expect("mach system");
        let derivs_m = compute_derivatives(&sys_m, &st);
        assert!(derivs_m.cla > derivs.cla * 1.15, "Mach 0.6 CLa={} should exceed M=0 CLa={}", derivs_m.cla, derivs.cla);

        // Adjoint transpose solve
        let adj = sys.solve_adjoint(&vec![1.0; sys.lat.vortices.len()]);
        assert_eq!(adj.len(), sys.lat.vortices.len());
        assert!(adj.iter().all(|v| v.is_finite()));

        // Formatted outputs all non-empty
        assert!(output::format_ft(&sys, &sol).contains("CLtot"));
        assert!(output::format_st(&derivs).contains("Neutral point"));
        assert!(output::format_hm(&sol).contains("elevator"));
        assert!(output::format_vm(&sol).contains("Vz/(q*S)"));
        assert!(output::format_eig(&dyn_sys).contains("Eigenvalues"));
        assert!(output::format_sys(&dyn_sys).contains("12x12"));

        // Interactive script session
        case.controls.clear();
        let mut sess = AvlSession::default();
        sess.set_aircraft(ac);
        sess.mass = Some(MassModel { items: vec![MassItem { name: "glider".into(), mass: 2.5, xyz: Vec3::new(0.15, 0.0, 0.0), ixx: 0.35, iyy: 0.25, izz: 0.55, ixy: 0.0, ixz: 0.0, iyz: 0.0 }], ..Default::default() });
        sess.apply_mass_to_cases();
        let script = "OPER\nA C 0.5\nD2 PM 0.0\nX\nST\nHM\nVM\n\nOPER\nM\nV 15\n\n\nMODE\nN\n\nQUIT\n";
        let mut buf = Vec::new();
        sess.run_stream(script.as_bytes(), &mut buf).expect("script");
        let out = String::from_utf8(buf).unwrap();
        assert!(out.contains("CLtot"));
        assert!(out.contains("Neutral point"));
        assert!(out.contains("Control Hinge Moments"));
        assert!(out.contains("Eigenvalues"));
    }

    #[test]
    fn avl_slender_body_produces_interference_and_body_forces() {
        let mut ac = parse_avl(RECT_WING_AVL, None).unwrap();
        ac.bodies.push(AvlBody {
            name: "Fuselage".into(),
            nbody: 12,
            bspace: 1.0,
            y_duplicate: None,
            transforms: Vec::new(),
            bfile: String::new(),
            profile: vec![(-0.4, 0.0), (0.0, 0.08), (0.8, 0.08), (1.8, 0.03), (2.1, 0.0)],
            camber: Vec::new(),
        });
        let lat = AvlLattice::build(&ac, None).unwrap();
        assert_eq!(lat.body_segs.len(), 12);
        let sys = AvlSystem::build(lat, &Progress::none()).unwrap();
        let sol = sys.evaluate(&AvlState { alpha_deg: 5.0, ..Default::default() });
        assert_eq!(sol.bodies.len(), 1);
        assert!(sol.bodies[0].volume > 0.0);
        assert!(sol.bodies[0].cm.is_finite());
    }
}
