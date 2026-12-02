//! Resolve the change in Ultra Stick VLM1 damping by matrix block and receiving surface.
use foiley_app::Project;
use foiley_core::linalg::{DenseMatrix, Lu};
use foiley_core::{Progress, Vec3};
use foiley_plane::{geom::WingKind, mesh, stability, vlm::VlmSystem};
use serde_json::json;
use std::path::Path;

fn main() {
    let path = std::env::args()
        .nth(1)
        .expect("matched Ultra Stick Foiley project");
    let project = Project::load(Path::new(&path)).unwrap();
    let experiment = std::env::args().nth(2);
    let mut plane = project.planes[0].clone();
    let ground = match experiment.as_deref() {
        None | Some("aircraft-parallel") => None,
        Some("junction-trial") => {
            let offset_mm: f64 = std::env::args()
                .nth(3)
                .unwrap_or_else(|| "0".into())
                .parse()
                .unwrap();
            for wing in &mut plane.wings {
                if wing.kind == WingKind::Fin {
                    wing.position.z += 0.001 * offset_mm;
                }
            }
            match std::env::args().nth(4).as_deref() {
                Some("wing") => plane.wings.retain(|w| w.kind == WingKind::Main),
                Some("fin") => plane.wings.retain(|w| w.kind == WingKind::Fin),
                Some("tail_pair") => plane.wings.retain(|w| w.kind != WingKind::Main),
                None | Some("aircraft") => (),
                _ => panic!("unknown surface selection"),
            };
            None
        }
        Some("fin-free") | Some("fin-wall") => {
            plane.wings.retain(|w| w.kind == WingKind::Fin);
            assert_eq!(plane.wings.len(), 1);
            if experiment.as_deref() == Some("fin-wall") {
                Some(-plane.wings[0].position.z)
            } else {
                None
            }
        }
        _ => panic!("optional experiment must be fin-free, fin-wall or aircraft-parallel"),
    };
    let polar = project.plane_polars.last().unwrap();
    let def = polar.def.as_ref().unwrap();
    let inertia = def.inertia.unwrap();
    let cg = inertia.cog;
    let trim = polar.points[0].stability.as_ref().unwrap();
    // The ideal slip-wall control requires an undisturbed stream parallel
    // to the wall. Use the same parallel stream for its isolated-fin control.
    let alpha = if matches!(
        experiment.as_deref(),
        Some("aircraft-parallel" | "fin-free" | "fin-wall")
    ) {
        0.0
    } else {
        trim.alpha
    };
    let inflow = -stability::axes(alpha, 0.0).0 * trim.u0;
    let (roll, side, yaw) = stability::axes(0.0, 0.0);
    let mesh = mesh::build(&plane, &project.foil_db(), &mesh::MeshOptions::default()).unwrap();
    let system = VlmSystem::build(&mesh, false, cg, ground, &Progress::none()).unwrap();
    let n = mesh.panels.len();
    // Three independent switches: H-tail -> fin, fin -> H-tail, and all
    // remaining cross-wing interactions. Within-wing influences stay fixed.
    for (mask, factor, part) in (0..8).map(|m| (m, 2.0, "both")).chain([
        (7, 0.25, "both"),
        (7, 0.5, "both"),
        (7, 1.0, "both"),
        (7, 4.0, "both"),
        (7, 2.0, "legs"),
        (7, 2.0, "bound"),
        (7, 0.0, "receiver-average"),
    ]) {
        if experiment.as_deref() == Some("junction-trial") {
            if !((part == "both" && factor == 2.0 && (mask == 0 || mask == 7))
                || part == "receiver-average")
            {
                continue;
            }
        } else if part == "receiver-average" {
            continue;
        }
        let mut matrix = DenseMatrix::zeros(n, n);
        matrix.fill_columns_par(|j, column| {
            let source = &mesh.panels[j];
            let span = source.vb - source.va;
            let mut regularized = system.lat.clone();
            regularized.rc = regularized.rc.max(factor * span.y.hypot(span.z));
            for (i, target) in mesh.panels.iter().enumerate() {
                let block = match (plane.wings[source.wing].kind, plane.wings[target.wing].kind) {
                    (WingKind::Elevator, WingKind::Fin) => 1,
                    (WingKind::Fin, WingKind::Elevator) => 2,
                    _ => 4,
                };
                let p = target.ctrl;
                let velocity = if source.wing == target.wing || mask & block == 0 {
                    system.lat.element_velocity(j, p, false)
                } else if part == "receiver-average" {
                    // Average incident normal flow along the receiving panel's
                    // three-quarter-chord line. Four-point Gauss-Legendre
                    // quadrature on the actual span needs no vortex-core fit.
                    let [la, ta, tb, lb] = target.nodes;
                    let half = (lb.lerp(tb, 0.75) - la.lerp(ta, 0.75)) * 0.5;
                    let mut sum = Vec3::ZERO;
                    for (node, weight) in [
                        (0.3399810435848563, 0.6521451548625461),
                        (0.8611363115940526, 0.3478548451374538),
                    ] {
                        sum += (system.lat.element_velocity(j, p + half * node, false)
                            + system.lat.element_velocity(j, p - half * node, false))
                            * (weight * 0.5);
                    }
                    sum
                } else if part == "both" {
                    regularized.element_velocity(j, p, false)
                } else {
                    let old = system.lat.element_velocity(j, p, false);
                    let new = regularized.element_velocity(j, p, false);
                    let legs = regularized.element_velocity(j, p, true)
                        - system.lat.element_velocity(j, p, true);
                    if part == "legs" {
                        old + legs
                    } else {
                        new - legs
                    }
                };
                column[i] = velocity.dot(target.normal);
            }
        });
        let lu = Lu::factor(matrix).unwrap();
        let loads = |velocity: Vec3, omega: Vec3| {
            let mut gamma: Vec<_> = mesh
                .panels
                .iter()
                .map(|p| -(velocity - omega.cross(p.ctrl - cg)).dot(p.normal))
                .collect();
            lu.solve(&mut gamma);
            let raw = system.loads(&gamma, velocity, omega);
            let mut moments = vec![Vec3::ZERO; plane.wings.len()];
            let mut fin_quarters = [0.0; 4];
            for (p, f) in mesh.panels.iter().zip(&raw.panel_force) {
                let moment = ((p.va + p.vb) * 0.5 - cg).cross(*f) * def.fluid.rho;
                moments[p.wing] += moment;
                let wing = &plane.wings[p.wing];
                if wing.kind == WingKind::Fin {
                    let height = wing.sections.last().unwrap().y;
                    let fraction = mesh.strips[p.strip.unwrap()].span_pos.abs() / height;
                    fin_quarters[((4.0 * fraction) as usize).min(3)] += moment.dot(yaw);
                }
            }
            (
                (raw.force + raw.induced_force) * def.fluid.rho,
                moments,
                fin_quarters,
            )
        };
        let mut derivatives = [[0.0; 3]; 3];
        let mut surface_yaw = vec![[0.0; 3]; plane.wings.len()];
        let mut fin_nr = [0.0; 4];
        for (j, (dv, dw)) in [(-side, Vec3::ZERO), (Vec3::ZERO, roll), (Vec3::ZERO, yaw)]
            .into_iter()
            .enumerate()
        {
            let step = if j == 0 { 0.019 } else { 0.076 };
            let (fp, mp, plus_bins) = loads(inflow + dv * step, dw * step);
            let (fm, mm, minus_bins) = loads(inflow - dv * step, -dw * step);
            if j == 2 {
                fin_nr = std::array::from_fn(|i| {
                    (plus_bins[i] - minus_bins[i]) / (2.0 * step * inertia.izz)
                });
            }
            derivatives[0][j] = (fp - fm).dot(side) / (2.0 * step * inertia.mass);
            for (i, (plus, minus)) in mp.iter().zip(&mm).enumerate() {
                let moment = (*plus - *minus) / (2.0 * step);
                derivatives[1][j] += moment.dot(roll) / inertia.ixx;
                surface_yaw[i][j] = moment.dot(yaw) / inertia.izz;
                derivatives[2][j] += surface_yaw[i][j];
            }
        }
        println!(
            "{}",
            json!({"mask":mask, "core_widths":factor, "part":part,
                              "derivatives":derivatives, "surface_yaw":surface_yaw, "fin_nr_quarters":fin_nr})
        );
        if matches!(experiment.as_deref(), Some("fin-free" | "fin-wall")) {
            break;
        }
    }
}
