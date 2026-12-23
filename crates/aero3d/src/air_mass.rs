//! The air that the lifting surfaces move with them.  It adds to the mass and
//! the moments of inertia of an aircraft that accelerates: as in AVL, each strip
//! carries a cylinder of air on its chord, felt normal to the strip.

use crate::mesh::Mesh;
use foiley_core::vec3::Mat3;
use foiley_core::Vec3;
use std::f64::consts::PI;

/// Mass and moments of inertia of the moving air per unit density, geometry axes.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct AirMass {
    pub mass: Mat3,
    pub inertia: Mat3,
}

impl AirMass {
    /// Air of all strips of a mesh, its moments about `cog`.
    pub fn of_mesh(mesh: &Mesh, cog: Vec3) -> AirMass {
        let mut air = AirMass::default();
        for s in &mesh.strips {
            air.add_strip([s.le_a, s.te_a], [s.le_b, s.te_b], s.chord_normal, s.chord, s.c4.lerp((s.te_a + s.te_b) * 0.5, 1.0 / 3.0) - cog);
        }
        air
    }

    /// Add a strip with the leading and trailing edges `a` and `b` at its sides;
    /// `arm` goes from the centre of gravity to the middle of its chord.
    pub fn add_strip(&mut self, a: [Vec3; 2], b: [Vec3; 2], normal: Vec3, chord: f64, arm: Vec3) {
        let normal = Vec3::new(0.0, normal.y, normal.z).normalized();
        let half = |[le, te]: [Vec3; 2]| (le + te) * 0.5;
        let along = (half(b) - half(a)).normalized();
        let width = (b[0].y - a[0].y).hypot(b[0].z - a[0].z);
        // chord across the strip's own span: shorter on a swept wing
        let across = chord * (along.y * normal.z - along.z * normal.y).abs();
        let m = 0.25 * PI * chord * width * across;
        add_square(&mut self.mass, normal, m);
        add_square(&mut self.inertia, arm.cross(normal), m);
        add_square(&mut self.inertia, along, m * across * across / 64.0);
    }
}

/// `m += k v v^T`
fn add_square(m: &mut Mat3, v: Vec3, k: f64) {
    let v = [v.x, v.y, v.z];
    for (row, a) in m.0.iter_mut().zip(v) {
        for (cell, b) in row.iter_mut().zip(v) {
            *cell += k * a * b;
        }
    }
}

/// `own + density * air`
pub(crate) fn with_air(own: [[f64; 3]; 3], air: &Mat3, density: f64) -> Mat3 {
    Mat3(std::array::from_fn(|r| std::array::from_fn(|c| own[r][c] + density * air.0[r][c])))
}

/// The tensor `t` in the axes `to`, given in its own axes.
pub(crate) fn rotated(t: &Mat3, to: &[Vec3; 3]) -> Mat3 {
    Mat3(std::array::from_fn(|r| std::array::from_fn(|c| to[r].dot(t.mul_vec(to[c])))))
}

/// Inverse of a positive definite matrix; `None` for any other.
pub(crate) fn inverse(m: &Mat3) -> Option<Mat3> {
    let a = &m.0;
    let minor = |r: usize, c: usize| {
        let (r1, r2, c1, c2) = ((r + 1) % 3, (r + 2) % 3, (c + 1) % 3, (c + 2) % 3);
        a[r1][c1] * a[r2][c2] - a[r1][c2] * a[r2][c1]
    };
    let det: f64 = (0..3).map(|c| a[0][c] * minor(0, c)).sum();
    let positive = a[0][0] > 0.0 && minor(2, 2) > 0.0 && det > 0.0;
    positive.then(|| Mat3(std::array::from_fn(|r| std::array::from_fn(|c| minor(c, r) / det))))
}
