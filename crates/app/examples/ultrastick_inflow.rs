/// Local axial inflow and near-field induction experiments on a fixed Foiley lattice.
use foiley_app::Project;
use foiley_core::linalg::{DenseMatrix, Lu};
use foiley_core::{Progress, Vec3};
use foiley_aero3d::{mesh, stability, vlm::VlmSystem};
use std::path::Path;

fn main() {
    let path = std::env::args()
        .nth(1)
        .expect("matched Ultra Stick project");
    let project = Project::load(Path::new(&path)).unwrap();
    let polar = project.plane_polars.last().unwrap();
    let def = polar.def.as_ref().unwrap();
    let point = &polar.points[0];
    let inertia = def.inertia.unwrap();
    let cg = inertia.cog;
    let s = point.stability.as_ref().unwrap();
    let (ex, ey, ez) = stability::axes(s.alpha, 0.0);
    let v0 = -ex * s.u0;
    let rho = def.fluid.rho;
    let plane = &project.planes[0];
    let mesh = mesh::build(plane, &project.foil_db(), &mesh::MeshOptions::default()).unwrap();
    let sys = VlmSystem::build(&mesh, false, cg, None, &Progress::none()).unwrap();
    let n = mesh.panels.len();
    let mut influence = DenseMatrix::zeros(n, n);
    influence.fill_columns_par(|j, column| {
        for (i, panel) in mesh.panels.iter().enumerate() {
            column[i] = sys.lat.control_velocity(j, i).dot(panel.normal);
        }
    });
    let lu = Lu::factor(influence).unwrap();
    println!("case,thrust_N,axis_height_m,step_factor,matrix");
    for (case, thrust, height, step_factor) in [
        ("off", 0.0, 0.035, 1.0),
        ("axial", 2.0, 0.035, 1.0),
        ("axial", 5.0, 0.035, 1.0),
        ("axial", 10.0, 0.035, 1.0),
        ("axial", 5.0, 0.0, 1.0),
        ("axial", 5.0, 0.035, 0.1),
        ("induced_moment", 0.0, 0.035, 1.0),
    ] {
        let radius: f64 = 0.3048 / 2.0;
        let downstream =
            (s.u0.powi(2) + 2.0 * thrust / (rho * std::f64::consts::PI * radius.powi(2))).sqrt();
        let wake_radius = radius * ((s.u0 + downstream) / (2.0 * downstream)).sqrt();
        let wash = |p: Vec3| {
            if p.y.hypot(p.z - height) < wake_radius {
                Vec3::X * (downstream - s.u0)
            } else {
                Vec3::ZERO
            }
        };
        let mut delta_gamma: Vec<f64> = mesh
            .panels
            .iter()
            .map(|p| -wash(p.ctrl).dot(p.normal))
            .collect();
        lu.solve(&mut delta_gamma);
        let loads = |v: Vec3, omega: Vec3| {
            let mut gamma = sys.solve(v, omega);
            for (g, add) in gamma.iter_mut().zip(&delta_gamma) {
                *g += add;
            }
            let raw = sys.loads(&gamma, v, omega);
            let mut f = raw.force + raw.induced_force;
            let mut m = raw.moment;
            for (j, p) in mesh.panels.iter().enumerate() {
                let mid = (p.va + p.vb) * 0.5;
                let vortex = (p.vb - p.va) * gamma[j];
                let extra = wash(mid).cross(vortex);
                f += extra;
                m += (mid - cg).cross(extra);
                if case == "induced_moment" {
                    let mut wi = Vec3::ZERO;
                    for (k, g) in gamma.iter().enumerate() {
                        wi += sys.lat.element_velocity(k, mid, false) * *g;
                    }
                    m += (mid - cg).cross(wi.cross(vortex));
                }
            }
            (f * rho, m * rho)
        };
        // with the air the surfaces move, as in the state matrix
        let [ix, _, iz, ixz] = s.inertia_s;
        let (ix, iz, ixz) = (ix + s.air_inertia[0][0], iz + s.air_inertia[2][2], ixz - s.air_inertia[0][2]);
        let mass = inertia.mass + s.air_mass[1][1];
        let det = ix * iz - ixz * ixz;
        let mut a = s.a_lat;
        for (col, (dv, omega)) in [(-ey, Vec3::ZERO), (Vec3::ZERO, ex), (Vec3::ZERO, ez)]
            .into_iter()
            .enumerate()
        {
            let step = 0.001 * s.u0 * step_factor / if col == 0 { 1.0 } else { 0.25 };
            let (fp, mp) = loads(v0 + dv * step, omega * step);
            let (fm, mm) = loads(v0 - dv * step, -omega * step);
            let m = (mp - mm) / (2.0 * step);
            let (l, yaw) = (m.dot(ex), m.dot(ez));
            a[0][col] = (fp - fm).dot(ey) / (2.0 * step * mass);
            a[1][col] = (iz * l + ixz * yaw) / det;
            a[2][col] = (ixz * l + ix * yaw) / det;
        }
        a[0][2] -= s.u0 * inertia.mass / mass;
        if case == "off" {
            for (row, expected) in a.iter().zip(s.a_lat) {
                for (v, e) in row.iter().zip(expected) {
                    assert!((v - e).abs() < 1e-7, "baseline mismatch: {v} {e}");
                }
            }
        }
        println!(
            "{case},{thrust},{height},{step_factor},{}",
            serde_json::to_string(&a).unwrap()
        );
    }
}
