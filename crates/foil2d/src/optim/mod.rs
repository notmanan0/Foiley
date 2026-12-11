//! Airfoil shape optimisation (xflr5 Optim2d single-point and Xoptfoil2-style
//! multi-point operating-point table with structural spar thickness constraint).
//!
//! The design variables change the shape of the base foil.  As in 1.1 the
//! foil is first moved and scaled to unit chord with its leading edge at the
//! origin (the flap hinge and the analysis work in x/c), but it is not
//! rotated, so the design angle of attack is the one the base foil is
//! analysed at:
//! either the amplitudes of Hicks-Henne bump functions added along the local
//! surface normal, or changes of the weights of a CST (class-shape
//! transformation) representation added to each surface, which move the
//! thickness, camber and leading-edge radius globally without waviness.
//! A trailing-edge flap angle can be added as a further variable.
//!
//! Two evaluation modes are supported:
//! * **Single-point mode** (`operating_points` empty): each candidate is
//!   analysed at one angle of attack and Reynolds number, and one or more
//!   objectives (`Cl`, `Cd`, `Cl/Cd`, `Cpmin`, `Cm`) are minimised, maximised
//!   or driven to a target value.
//! * **Multi-point operating-point table** (`operating_points` non-empty):
//!   each candidate is analysed across every enabled `(Re, target CL)` row in
//!   XFoil CL-specified mode and scored against each row's [`DragGoal`]
//!   (`Minimise`, `AtMostOriginal`, `AtMost`, `Target`).  Optional
//!   [`SparConstraint`] enforces a minimum `t/c` at a chordwise spar station
//!   before calling XFoil.
//!
//! Two search algorithms are available, following xflr5:
//! * [`Algorithm::Mopso`]: multi-objective particle swarm with a Pareto
//!   archive of non-dominated designs (plain PSO with a single objective);
//! * [`Algorithm::Genetic`]: roulette selection, blend crossover and
//!   Gaussian mutation, with elitism, on a scalarised fitness.
//!
//! Candidates of a generation are analysed in parallel (rayon); the random
//! numbers are drawn only in the serial parts, so a run is reproducible for
//! a given `seed`.

mod config;
mod eval;
mod search;
mod shape;

pub use config::*;
pub use shape::*;
pub use eval::*;
pub use search::*;

use crate::analysis::{analyze_point, analyze_points, AnalysisSettings};
use crate::foil::Foil;
use crate::FoilError;
use foiley_core::Progress;
use rayon::prelude::*;
use serde::{Deserialize, Serialize};
use std::sync::atomic::{AtomicUsize, Ordering};

/// Score assigned to unconverged / invalid candidates.
const LARGE: f64 = 1.0e10;

#[cfg(test)]
mod tests {
    use super::*;
    use std::time::{Duration, Instant};

    fn ld_settings() -> OptimSettings {
        let mut s = OptimSettings { population: 8, iterations: 4, alpha: 4.0, seed: 7, ..Default::default() };
        s.analysis.re = 5.0e5;
        s.objectives = vec![ObjectiveSpec { objective: Objective::ClCd, enabled: true, goal: Goal::Maximise }];
        s
    }

    #[test]
    fn optim_zero_genes_is_base() {
        let base = Foil::naca("0012").unwrap();
        let s = OptimSettings { flap: Some((-5.0, 10.0)), ..Default::default() };
        let f = apply_genes(&base, &s, &s.neutral_genes()).unwrap();
        assert_eq!(f.n(), base.n());
        for i in 0..f.n() {
            assert!((f.x[i] - base.x[i]).abs() < 1e-9 && (f.y[i] - base.y[i]).abs() < 1e-9, "point {i}");
        }
        // a positive upper bump thickens, TE unchanged
        let mut g = s.neutral_genes();
        g[1] = 0.01;
        let f = apply_genes(&base, &s, &g).unwrap();
        assert!(f.props().thickness > base.props().thickness);
        assert!((f.y[0] - base.y[0]).abs() < 1e-12);
        // huge negative bumps on both sides cross over: rejected
        let s2 = OptimSettings { max_amplitude: 0.2, ..Default::default() };
        assert!(apply_genes(&base, &s2, &[-0.2; 6]).is_err());
    }

    #[test]
    fn cst_genes_change_the_shape_smoothly() {
        let base = Foil::naca("2412").unwrap();
        let s = OptimSettings { parameterization: Parameterization::Cst, cst_order: 4, flap: Some((-5.0, 5.0)), ..Default::default() };
        assert_eq!(s.dimension(), 11);
        let f = apply_genes(&base, &s, &s.neutral_genes()).unwrap();
        for i in 0..f.n() {
            assert_eq!((f.x[i], f.y[i]), (base.x[i], base.y[i]), "point {i}");
        }
        let b = base.normalized();
        // raising A0 of the upper surface enlarges the nose radius and thickens
        let mut g = s.neutral_genes();
        g[0] = 0.04;
        let f = apply_genes(&base, &s, &g).unwrap();
        let (p, q) = (b.props(), f.props());
        assert!(q.le_radius > p.le_radius && q.thickness > p.thickness, "{p:?} {q:?}");
        assert_eq!((f.y[0], f.y[f.n() - 1]), (b.y[0], b.y[b.n() - 1]));
        assert!(f.note.contains("CST"));
        // absurd orders and non-finite ranges are input errors, not panics
        let base0 = Foil::naca("0012").unwrap();
        for order in [usize::MAX, usize::MAX / 2, 31] {
            let bad = OptimSettings { parameterization: Parameterization::Cst, cst_order: order, ..Default::default() };
            assert!(matches!(optimise(&base0, &bad, &Progress::none(), &|_, _| {}), Err(FoilError::Geometry(_))));
            assert!(apply_genes(&base0, &bad, &[]).is_err());
            assert!(bad.bounds().is_empty() && bad.neutral_genes().is_empty());
        }
        // a NaN range is rejected even with a correctly sized gene vector
        let nan = OptimSettings { parameterization: Parameterization::Cst, cst_order: 2, cst_max_delta: f64::NAN, ..Default::default() };
        assert!(matches!(optimise(&base0, &nan, &Progress::none(), &|_, _| {}), Err(FoilError::Geometry(_))));
        assert!(apply_genes(&base0, &nan, &[0.0; 6]).is_err());
        // zero genes keep a cambered generated foil's angle (its LE is not
        // its leftmost point), and any base is brought to unit chord with
        // the LE at the origin, as in 1.1: shifted or dimensional
        // coordinates give the same candidate
        let tilted = Foil::naca("23112").unwrap();
        let z = OptimSettings { parameterization: Parameterization::Cst, cst_order: 3, ..Default::default() };
        let g = apply_genes(&tilted, &z, &z.neutral_genes()).unwrap();
        let chord_angle = |f: &Foil| {
            let (i, n) = (f.le_index(), f.n());
            (0.5 * (f.y[0] + f.y[n - 1]) - f.y[i]).atan2(0.5 * (f.x[0] + f.x[n - 1]) - f.x[i])
        };
        assert!((chord_angle(&g) - chord_angle(&tilted)).abs() < 1e-14);
        let (gn, tn) = (g.normalized(), tilted.normalized());
        assert!(gn.x.iter().zip(&tn.x).chain(gn.y.iter().zip(&tn.y)).all(|(a, b)| (a - b).abs() < 1e-12), "same shape");
        let mut moved = tilted.clone();
        for v in moved.x.iter_mut() {
            *v = 100.0 * *v + 300.0;
        }
        for v in moved.y.iter_mut() {
            *v *= 100.0;
        }
        let mut genes = z.neutral_genes();
        genes[1] = 0.02;
        let (a, b) = (apply_genes(&tilted, &z, &genes).unwrap(), apply_genes(&moved, &z, &genes).unwrap());
        assert!(a.x.iter().zip(&b.x).chain(a.y.iter().zip(&b.y)).all(|(p, q)| (p - q).abs() < 1e-12));
        let flapped = OptimSettings { flap: Some((-5.0, 10.0)), ..z.clone() };
        let mut fg = flapped.neutral_genes();
        fg[z.dimension()] = 8.0;
        apply_genes(&moved, &flapped, &fg).unwrap();
        // 1.1 accepted more than 50 bumps; huge workloads are refused
        assert!(OptimSettings { bumps_per_side: 51, ..Default::default() }.validate().is_ok());
        assert!(OptimSettings { iterations: usize::MAX, ..Default::default() }.validate().is_err());
        // settings written before CST existed still load as Hicks-Henne
        let old: OptimSettings = serde_json::from_str(r#"{"bumps_per_side": 4}"#).unwrap();
        assert_eq!((old.parameterization, old.bumps_per_side, old.dimension()), (Parameterization::HicksHenne, 4, 8));
    }

    #[test]
    fn optim_mopso_improves_ld() {
        let base = Foil::naca("0012").unwrap();
        let s = ld_settings();
        let calls = AtomicUsize::new(0);
        let prog = Progress::new();
        let r = optimise(&base, &s, &prog, &|_, _| {
            calls.fetch_add(1, Ordering::Relaxed);
        })
        .unwrap();
        let st = AnalysisSettings { re: 5.0e5, ..Default::default() };
        let p0 = analyze_point(&base, &st, 4.0, true, &Progress::none()).unwrap().unwrap().point;
        let best = r.best.expect("a best design");
        eprintln!("base L/D {:.2}, best {:.2}, evals {}, history {:?}", p0.ld(), best.objectives[0], r.evaluations, r.history);
        assert!(best.objectives[0] >= p0.ld() - 1e-6);
        assert_eq!(r.evaluations, 8 * 5);
        assert_eq!(calls.load(Ordering::Relaxed), 5);
        assert!((prog.fraction() - 1.0).abs() < 1e-9);
        assert!(r.history.windows(2).all(|w| w[1].1 >= w[0].1 - 1e-9));
    }

    #[test]
    fn optim_cancel_is_prompt() {
        let base = Foil::naca("0012").unwrap();
        let s = OptimSettings { iterations: 100, ..ld_settings() };
        let prog = Progress::new();
        prog.cancel();
        let t = Instant::now();
        assert_eq!(optimise(&base, &s, &prog, &|_, _| {}), Err(FoilError::Cancelled));
        assert!(t.elapsed() < Duration::from_secs(2));
        // cancelled from the callback after the first generation
        let prog = Progress::new();
        let p2 = prog.clone();
        let r = optimise(&base, &s, &prog, &move |_, _| p2.cancel());
        assert_eq!(r, Err(FoilError::Cancelled));
    }

    #[test]
    fn optim_genetic_runs() {
        let base = Foil::naca("0012").unwrap();
        let mut s = ld_settings();
        s.algorithm = Algorithm::Genetic;
        s.objectives = vec![
            ObjectiveSpec { objective: Objective::Cl, enabled: true, goal: Goal::Target { value: 0.5, tolerance: 0.005 } },
            ObjectiveSpec { objective: Objective::Cd, enabled: true, goal: Goal::Minimise },
        ];
        let r = optimise(&base, &s, &Progress::none(), &|_, _| {}).unwrap();
        let best = r.best.expect("a best design");
        assert!(best.feasible && !r.pareto.is_empty());
        assert!(r.pareto.iter().all(|c| c.objectives.len() == 2));
        eprintln!("GA best Cl {:.4} Cd {:.5}, pareto {}", best.cl, best.cd, r.pareto.len());
    }

    #[test]
    fn multipoint_glider_section_reduces_drag_keeps_slow_and_spar() {
        let base = Foil::naca("2412").unwrap();
        let s = OptimSettings {
            algorithm: Algorithm::Mopso,
            parameterization: Parameterization::Cst,
            cst_order: 4,
            cst_max_delta: 0.04,
            operating_points: vec![
                OperatingPoint { label: "Slow flight".into(), enabled: true, re: 1.15e5, cl: 0.90, goal: DragGoal::AtMostOriginal, weight: 1.0 },
                OperatingPoint { label: "Cruise".into(), enabled: true, re: 1.75e5, cl: 0.50, goal: DragGoal::Minimise, weight: 1.0 },
                OperatingPoint { label: "Fast glide".into(), enabled: true, re: 2.70e5, cl: 0.20, goal: DragGoal::Minimise, weight: 1.0 },
            ],
            spar: Some(SparConstraint { x: 0.30, min_thickness: 0.115 }),
            population: 10,
            iterations: 8,
            archive_size: 2, // also checks crowding trim never worsens MOPSO history
            seed: 42,
            ..Default::default()
        };
        let r = optimise(&base, &s, &Progress::none(), &|_, _| {}).unwrap();
        let base_eval = r.baseline.as_ref().expect("baseline evaluation");
        assert_eq!(base_eval.op_points.len(), 3);
        assert!(base_eval.op_points.iter().all(|p| p.converged));
        let base_spar = base_eval.spar_thickness.expect("baseline spar thickness");
        assert!((base_spar - 0.12).abs() < 2e-3, "base spar t/c = {base_spar}");

        let best = r.best.as_ref().expect("best candidate");
        assert!(best.constraints_met(), "violation {}", best.violation);
        assert_eq!(best.op_points.len(), 3);
        let best_spar = best.spar_thickness.expect("best spar thickness");
        assert!(best_spar + 1e-6 >= 0.115, "spar violated: {best_spar}");
        // Slow flight drag must stay at or below original
        assert!(
            best.op_points[0].cd <= base_eval.op_points[0].cd + 1e-7,
            "slow cd {} > orig {}",
            best.op_points[0].cd,
            base_eval.op_points[0].cd
        );
        // Weighted cruise + fast drag ratio must strictly improve and never worsen across iterations
        assert_eq!(r.history.len(), 9);
        assert!(r.history.last().unwrap().1 < 0.99, "expected >1% weighted drag reduction, got {:?}", r.history);
        assert!(r.history.windows(2).all(|w| w[1].1 <= w[0].1 + 1e-12), "history regressed: {:?}", r.history);
        assert!(
            best.op_points[1].cd < base_eval.op_points[1].cd || best.op_points[2].cd < base_eval.op_points[2].cd,
            "expected drag reduction in cruise or fast glide"
        );
        eprintln!(
            "multi-point best: slow {:.5} (orig {:.5}), cruise {:.5} (orig {:.5}), fast {:.5} (orig {:.5}), spar {:.2}%, ratio {:.4}",
            best.op_points[0].cd,
            base_eval.op_points[0].cd,
            best.op_points[1].cd,
            base_eval.op_points[1].cd,
            best.op_points[2].cd,
            base_eval.op_points[2].cd,
            best_spar * 100.0,
            r.history.last().unwrap().1
        );
    }

    #[test]
    fn scaled_base_foil_matches_unit_chord_baseline() {
        let unit = Foil::naca("2412").unwrap();
        let mut scaled = unit.clone();
        for x in &mut scaled.x {
            *x = 2.5 * *x + 12.0;
        }
        for y in &mut scaled.y {
            *y = 2.5 * *y - 4.0;
        }
        let s = OptimSettings {
            algorithm: Algorithm::Mopso,
            parameterization: Parameterization::Cst,
            cst_order: 3,
            cst_max_delta: 0.02,
            operating_points: vec![
                OperatingPoint { label: "Slow".into(), enabled: true, re: 1.15e5, cl: 0.90, goal: DragGoal::AtMostOriginal, weight: 1.0 },
                OperatingPoint { label: "Cruise".into(), enabled: true, re: 1.75e5, cl: 0.50, goal: DragGoal::Minimise, weight: 1.0 },
            ],
            population: 3,
            iterations: 0,
            seed: 5,
            ..Default::default()
        };
        let ru = optimise(&unit, &s, &Progress::none(), &|_, _| {}).unwrap();
        let rs = optimise(&scaled, &s, &Progress::none(), &|_, _| {}).unwrap();
        let bu = ru.baseline.as_ref().unwrap();
        let bs = rs.baseline.as_ref().unwrap();
        for (a, b) in bu.op_points.iter().zip(&bs.op_points) {
            assert!((a.cd - b.cd).abs() < 1e-7, "scaled baseline CD {} != unit {}", b.cd, a.cd);
        }
        // Re-evaluating the returned zero-gene foil must match the cached baseline CD.
        let best_s = rs.best.as_ref().unwrap();
        let check = analyze_points(&best_s.foil, &s.analysis, &[(1.15e5, 0.90, false)], &Progress::none()).unwrap();
        assert!((check[0].unwrap().cd - best_s.op_points[0].cd).abs() < 1e-7);
    }

    #[test]
    fn impossible_drag_cap_and_tiny_weight_deliver_no_best() {
        let base = Foil::naca("2412").unwrap();
        for algo in [Algorithm::Mopso, Algorithm::Genetic] {
            let s = OptimSettings {
                algorithm: algo,
                parameterization: Parameterization::Cst,
                cst_order: 2,
                cst_max_delta: 0.02,
                operating_points: vec![
                    OperatingPoint { label: "Impossible".into(), enabled: true, re: 1.5e5, cl: 0.50, goal: DragGoal::AtMost { cd: 1.0e-7 }, weight: 1.0e-300 },
                    OperatingPoint { label: "Cruise".into(), enabled: true, re: 2.0e5, cl: 0.40, goal: DragGoal::Minimise, weight: 1.0 },
                ],
                population: 4,
                iterations: 2,
                seed: 1,
                ..Default::default()
            };
            let r = optimise(&base, &s, &Progress::none(), &|_, _| {}).unwrap();
            assert!(r.best.is_none(), "{algo:?} must not return a cap-violating best design");
            assert!(r.pareto.is_empty(), "{algo:?} must not return cap-violating Pareto designs");
            assert!(r.baseline.is_some());
        }
    }

    #[test]
    fn multipoint_validation_and_ga_respect_spar_and_caps() {
        let base = Foil::naca("2412").unwrap();
        // Validation rejects empty enabled operating points, bad spar, bad weight, inviscid
        let mut bad = OptimSettings {
            operating_points: vec![OperatingPoint { enabled: false, ..Default::default() }],
            ..Default::default()
        };
        assert!(matches!(optimise(&base, &bad, &Progress::none(), &|_, _| {}), Err(FoilError::Geometry(_))));
        bad.operating_points[0].enabled = true;
        bad.analysis.viscous = false;
        assert!(matches!(optimise(&base, &bad, &Progress::none(), &|_, _| {}), Err(FoilError::Geometry(_))));
        bad.analysis.viscous = true;
        bad.spar = Some(SparConstraint { x: 1.5, min_thickness: 0.12 });
        assert!(bad.validate().is_err());
        bad.spar = Some(SparConstraint { x: 0.30, min_thickness: 0.115 });
        bad.operating_points[0].weight = 0.0;
        assert!(bad.validate().is_err());

        // GA multi-point respects spar thickness and drag cap
        let ga = OptimSettings {
            algorithm: Algorithm::Genetic,
            parameterization: Parameterization::Cst,
            cst_order: 3,
            cst_max_delta: 0.03,
            operating_points: vec![
                OperatingPoint { label: "Slow".into(), enabled: true, re: 1.3e5, cl: 0.85, goal: DragGoal::AtMostOriginal, weight: 1.0 },
                OperatingPoint { label: "Cruise".into(), enabled: true, re: 2.0e5, cl: 0.45, goal: DragGoal::Minimise, weight: 1.0 },
            ],
            spar: Some(SparConstraint { x: 0.30, min_thickness: 0.118 }),
            population: 6,
            iterations: 2,
            seed: 3,
            ..Default::default()
        };
        let r = optimise(&base, &ga, &Progress::none(), &|_, _| {}).unwrap();
        let best = r.best.as_ref().expect("GA best");
        let base_eval = r.baseline.as_ref().unwrap();
        assert!(best.constraints_met());
        assert!(best.spar_thickness.unwrap() + 1e-6 >= 0.118);
        assert!(best.op_points[0].cd <= base_eval.op_points[0].cd + 1e-7);
        assert!(best.op_points[1].cd <= base_eval.op_points[1].cd + 1e-7);

        // JSON roundtrip preserves operating_points and spar
        let json = serde_json::to_string(&ga).unwrap();
        let back: OptimSettings = serde_json::from_str(&json).unwrap();
        assert_eq!(back.operating_points, ga.operating_points);
        assert_eq!(back.spar, ga.spar);
    }
}
