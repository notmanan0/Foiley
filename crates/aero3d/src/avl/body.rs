//! Slender-body discretization, source/doublet induced velocity, and Munk crossflow loads.

use foiley_core::Vec3;
use std::f64::consts::PI;

const FOUR_PI: f64 = 4.0 * PI;

/// One slender-body source+doublet line segment (`BODY`).
#[derive(Clone, Debug)]
pub struct BodySegment {
    pub body: usize,
    pub p1: Vec3,
    pub p2: Vec3,
    pub mid: Vec3,
    pub length: f64,
    pub radius1: f64,
    pub radius2: f64,
    pub area_mid: f64,
    /// `d(Area)/dx` along the segment (drives axial source strength)
    pub darea_dx: f64,
}

/// Segments per fuselage.
const SEGMENTS: usize = 16;

/// Slender-body segments of the fuselages.
pub fn slender_body_segments(fuses: &[crate::geom::Fuse]) -> Vec<BodySegment> {
    let mut segs = Vec::new();
    for (bi, fuse) in fuses.iter().enumerate() {
        if fuse.length() <= 1e-6 {
            continue;
        }
        let pts = fuse.axis_stations(SEGMENTS);
        for k in 0..SEGMENTS {
            let ((p1, r1), (p2, r2)) = (pts[k], pts[k + 1]);
            let length = (p2 - p1).norm().max(1e-12);
            let (a1, a2) = (PI * r1 * r1, PI * r2 * r2);
            segs.push(BodySegment {
                body: bi,
                p1,
                p2,
                mid: (p1 + p2) * 0.5,
                length,
                radius1: r1,
                radius2: r2,
                area_mid: 0.5 * (a1 + a2),
                darea_dx: (a2 - a1) / length,
            });
        }
    }
    segs
}

/// The crossflow a point inside a body meets.  A wing is modelled straight
/// through the body, but only the part outside feels the flow around it.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Inside {
    /// that at the body's side, twice the onset flow, as in AVL.  The part of the
    /// wing inside then lifts twice as much as the wing alone.
    AsAtSide,
    /// the onset flow only: the part inside carries what the wing alone would,
    /// close to the lift that a cylinder takes over from the wing
    Undisturbed,
}

/// Is `p` inside the body made of `segs`?
fn contains(segs: &[BodySegment], p: Vec3) -> bool {
    segs.iter().any(|s| {
        let t = (p.x - s.p1.x) / (s.p2.x - s.p1.x);
        let c = s.p1.lerp(s.p2, t);
        (0.0..=1.0).contains(&t) && (p.y - c.y).hypot(p.z - c.z) < s.radius1 + t * (s.radius2 - s.radius1)
    })
}

/// Velocity induced at `p` by the bodies: line sources (volume) and crossflow
/// doublets (angle of attack and sideslip) along each segment, integrated
/// exactly.  Inside the body radius the distance from the axis is held at the
/// radius, which leaves the velocity finite; `inside` says what happens to the
/// crossflow there.
#[allow(clippy::too_many_arguments)]
pub fn slender_body_velocity(
    body_segs: &[BodySegment],
    ref_xyz: Vec3,
    beta_pg: f64,
    z_sym: Option<(f64, f64)>,
    p: Vec3,
    vinf: Vec3,
    omega: Vec3,
    inside: Inside,
) -> Vec3 {
    let mut v = Vec3::ZERO;
    for (seg, clear) in body_segs.chunk_by(|a, b| a.body == b.body).flat_map(|body| {
        let clear = inside == Inside::Undisturbed && contains(body, p);
        body.iter().map(move |seg| (seg, clear))
    }) {
        let vloc = vinf - omega.cross(seg.mid - ref_xyz);
        // strengths per unit length; the crossflow near the axis, and so the
        // strengths, do not depend on the Mach number
        let source = vloc.x * seg.darea_dx;
        let doublet = Vec3::new(0.0, vloc.y, vloc.z) * (2.0 * seg.area_mid);
        let r2 = seg.area_mid / PI;
        let eval_at = |pt: Vec3, doublet: Vec3| -> Vec3 {
            let h = Vec3::new(0.0, pt.y - seg.mid.y, pt.z - seg.mid.z);
            let h2 = h.norm2().max(r2).max(1e-24);
            // antiderivatives along the axis (Prandtl-Glauert coordinates)
            let at = |x: f64| {
                let rho2 = x * x + h2;
                let rho = rho2.sqrt();
                let (i1, i3) = (-1.0 / rho, -1.0 / (rho2 * rho));
                let j3 = x / (h2 * rho);
                [i1, i3, j3, x / (h2 * rho2 * rho) + 2.0 * j3 / h2]
            };
            let (a, b) = (at((pt.x - seg.p1.x) / beta_pg), at((pt.x - seg.p2.x) / beta_pg));
            let [i1, i3, j3, j5]: [f64; 4] = std::array::from_fn(|k| a[k] - b[k]);
            let along = doublet.dot(h);
            let velocity = Vec3::X * (source * i1 - along * i3) + h * (source * j3 - along * j5) + doublet * j3;
            Vec3::new(velocity.x / beta_pg, velocity.y, velocity.z) / FOUR_PI
        };
        v += eval_at(p, if clear { Vec3::ZERO } else { doublet });
        if let Some((sz, zsym)) = z_sym {
            let vm = eval_at(Vec3::new(p.x, p.y, 2.0 * zsym - p.z), doublet);
            v += Vec3::new(sz * vm.x, sz * vm.y, -sz * vm.z);
        }
    }
    v
}

/// Munk slender-body crossflow force and moment (per unit density) about `ref_xyz`.
pub fn slender_body_loads(body_segs: &[BodySegment], ref_xyz: Vec3, vinf: Vec3, omega: Vec3) -> (Vec3, Vec3) {
    let mut f = Vec3::ZERO;
    let mut m = Vec3::ZERO;
    for seg in body_segs {
        let vloc = vinf - omega.cross(seg.mid - ref_xyz);
        let fb = Vec3::new(0.0, vloc.x * seg.darea_dx * vloc.y * seg.length, vloc.x * seg.darea_dx * vloc.z * seg.length);
        f += fb;
        m += (seg.mid - ref_xyz).cross(fb);
    }
    (f, m)
}

