//! Independent VLM1 treatments for the straight, uncambered Ultra Stick test geometry.
use foiley_core::{Spacing, Vec3};
use foiley_aero3d::{
    geom::Plane,
    mesh::Mesh,
    vlm::{leishman_horseshoe, segment, semi_infinite, Lattice, VlmSystem},
};
use rayon::prelude::*;

#[derive(Default)]
pub struct Treatments {
    core: bool,
    stations: bool,
    incidence: bool,
    induced_moments: bool,
    near_field_force: bool,
}

impl Treatments {
    pub fn parse(names: &str) -> Self {
        let mut t = Self::default();
        for name in names.split('+') {
            match name {
                "current" if names == "current" => (),
                "core" => t.core = true,
                "stations" => t.stations = true,
                "incidence" => t.incidence = true,
                "moments" => t.induced_moments = true,
                "loads" => {
                    t.induced_moments = true;
                    t.near_field_force = true;
                }
                _ => panic!("unknown AVL trial treatment {name}"),
            }
        }
        t
    }

    /// Keep the panel edges fixed for the station trial. The angle-of-incidence
    /// trial instead flattens each chord about its own leading edge, retaining
    /// the physical normal in the flow boundary condition.
    pub fn prepare(&self, plane: &Plane, mesh: &mut Mesh) -> Vec<Vec3> {
        let mut stations = vec![Vec3::ZERO; mesh.panels.len()];
        for strip in &mut mesh.strips {
            let wing = &plane.wings[strip.wing];
            let inner = &wing.sections[strip.surf];
            let outer = &wing.sections[strip.surf + 1];
            assert!(inner.dihedral == 0.0 && inner.twist == 0.0 && outer.twist == 0.0);
            let local = |p: Vec3| {
                (p - wing.position)
                    .rot_y(-wing.ry.to_radians())
                    .rot_x(-wing.rx.to_radians())
            };
            let fraction = |p: Vec3| (local(p).y.abs() - inner.y) / (outer.y - inner.y);
            let flatten = |p: Vec3| {
                let offset = inner.offset + fraction(p) * (outer.offset - inner.offset);
                let q = local(p);
                wing.to_plane(Vec3::new(offset, q.y, 0.0)) + Vec3::X * (q.x - offset)
            };
            let station = if self.stations {
                assert_eq!(inner.ydist, Spacing::Cosine);
                let a = fraction(strip.te_a).clamp(0.0, 1.0);
                let b = fraction(strip.te_b).clamp(0.0, 1.0);
                let theta = ((1.0 - 2.0 * a).acos() + (1.0 - 2.0 * b).acos()) * 0.5;
                ((1.0 - theta.cos()) * 0.5 - a) / (b - a)
            } else {
                0.5
            };
            let flat = self.incidence && wing.ry != 0.0;
            if flat {
                strip.te_a = flatten(strip.te_a);
                strip.te_b = flatten(strip.te_b);
            }
            for &i in &strip.panels {
                let p = &mut mesh.panels[i];
                if flat {
                    p.nodes = p.nodes.map(flatten);
                    p.va = flatten(p.va);
                    p.vb = flatten(p.vb);
                }
                if flat || self.stations {
                    let [la, ta, tb, lb] = p.nodes;
                    p.ctrl = la.lerp(ta, 0.75).lerp(lb.lerp(tb, 0.75), station);
                }
                stations[i] = if self.stations {
                    p.va.lerp(p.vb, station)
                } else {
                    (p.va + p.vb) * 0.5
                };
            }
        }
        stations
    }

    /// Keep Foiley's self-surface influence in every trial. Only interactions
    /// between different surfaces receive the two-strip-width core.
    pub fn velocity(&self, lat: &Lattice, j: usize, i: usize, p: Vec3, at_bound: bool) -> Vec3 {
        let source = &lat.mesh.panels[j];
        if source.wing == lat.mesh.panels[i].wing {
            return lat.element_velocity(j, p, at_bound && i == j);
        }
        let (a, b) = (source.va, source.vb);
        let span = b - a;
        let radius = lat.rc.max(2.0 * span.y.hypot(span.z));
        if self.core {
            return leishman_horseshoe(p, a, b, radius);
        }
        semi_infinite(p, b, Vec3::X, radius) - semi_infinite(p, a, Vec3::X, radius)
            + segment(p, a, b, radius)
    }

    /// The "moments" control retains the original total force. For "loads"
    /// the integrated near-field force includes induction exactly once.
    pub fn loads(
        &self,
        system: &VlmSystem,
        stations: &[Vec3],
        gamma: &[f64],
        wind: Vec3,
        omega: Vec3,
    ) -> (Vec3, Vec<Vec3>) {
        let panels = &system.lat.mesh.panels;
        if !self.induced_moments && !self.stations {
            let raw = system.loads(gamma, wind, omega);
            return (raw.force + raw.induced_force, raw.panel_force);
        }
        let trefftz = (!self.near_field_force).then(|| system.loads(gamma, wind, omega));
        let mut total = Vec3::ZERO;
        let mut forces: Vec<Vec3> = stations
            .iter()
            .zip(panels)
            .zip(gamma)
            .map(|((&p, panel), &g)| {
                let f = (wind - omega.cross(p - system.cog)).cross(panel.vb - panel.va) * g;
                total += f;
                f
            })
            .collect();
        if self.induced_moments {
            forces.par_iter_mut().enumerate().for_each(|(i, f)| {
                let mut induced = Vec3::ZERO;
                for (j, &g) in gamma.iter().enumerate() {
                    // A bound segment cannot induce velocity on itself. Its wake still can.
                    induced += self.velocity(&system.lat, j, i, stations[i], true) * g;
                }
                *f += induced.cross(panels[i].vb - panels[i].va) * gamma[i];
            });
        }
        let force = match trefftz {
            Some(raw) => total + raw.induced_force,
            None => forces.iter().fold(Vec3::ZERO, |sum, &f| sum + f),
        };
        (force, forces)
    }
}
