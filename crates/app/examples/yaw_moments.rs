//! Reintegrate the VLM1 yaw moment with identical circulation and three local velocities.
use foiley_app::Project;
use foiley_core::{Progress, Vec3};
use foiley_aero3d::{mesh, stability, vlm::VlmSystem};
use std::path::Path;

fn main() {
    let project = Project::load(Path::new("tests/data/projects/flapped.foiley")).unwrap();
    let plane = &project.planes[0];
    let db = project.foil_db();
    let cog = plane.inertia(&db).cog;
    let mesh = mesh::build(plane, &db, &mesh::MeshOptions::default()).unwrap();
    let system = VlmSystem::build(&mesh, false, cog, None, &Progress::none()).unwrap();
    let (area, span, _) = plane.reference(false);
    let speed = 5.637939829976778;
    let (roll, _, yaw) = stability::axes(9.323718009269903, 0.0);
    let wind = -roll * speed;
    let rate = 0.01;
    println!("derivative,surface,Foiley,with_induction,fixed_wind_direction");
    for (name, axis) in [("Cnp", roll), ("Cnr", yaw)] {
        let mut moments = vec![[0.0; 3]; plane.wings.len()];
        for sign in [-1.0, 1.0] {
            let omega = axis * (sign * rate);
            let gamma = system.solve(wind, omega);
            for (index, panel) in mesh.panels.iter().enumerate() {
                let mid = (panel.va + panel.vb) * 0.5;
                let arm = mid - cog;
                let velocity = wind - omega.cross(arm);
                let mut induced = Vec3::ZERO;
                for (source, circulation) in gamma.iter().enumerate() {
                    induced += system.lat.element_velocity(source, mid, false) * *circulation;
                }
                // flow5's quad moment uses speed at the panel centre and a
                // force direction set by the unperturbed wind direction.
                let fixed_direction = -roll * (wind - omega.cross(panel.centre - cog)).norm();
                for (model, local) in [velocity, velocity + induced, fixed_direction].iter().enumerate() {
                    let force = local.cross(panel.vb - panel.va) * gamma[index];
                    moments[panel.wing][model] += sign * arm.cross(force).dot(yaw);
                }
            }
        }
        // Per unit density: divide by 2*rate, q*S*b, then scale to p*b/(2V) or r*b/(2V).
        let scale = 2.0 / (rate * speed * area * span * span);
        for (wing, moment) in plane.wings.iter().zip(moments) {
            let [base, induced, fixed] = moment.map(|value| value * scale);
            println!("{name},{},{base:.7},{induced:.7},{fixed:.7}", wing.name);
        }
    }
}
