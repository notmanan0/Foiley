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


/// Discretize Foiley fuselages into slender-body `BodySegment`s via `Fuse::section_cache()`.
pub fn slender_body_segments(fuses: &[crate::geom::Fuse]) -> Vec<BodySegment> {
    let mut segs = Vec::new();
    for (bi, fuse) in fuses.iter().enumerate() {
        let len = fuse.length();
        if len <= 1e-6 {
            continue;
        }
        let cache = fuse.section_cache();
        let x0 = fuse.position.x + fuse.frames.first().map(|f| f.x).unwrap_or(0.0);
        let n = 16usize;
        let mut pts = Vec::with_capacity(n + 1);
        for k in 0..=n {
            let x = x0 + len * k as f64 / n as f64;
            let (r, zc) = cache.section_at(x).map(|(w, h, z)| ((w * h).sqrt(), z)).unwrap_or((0.0, fuse.position.z));
            pts.push((Vec3::new(x, fuse.position.y, zc), r));
        }
        for k in 0..n {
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

/// Velocity induced at `p` by slender-body source+doublet segments.
pub fn slender_body_velocity(
    body_segs: &[BodySegment],
    ref_xyz: Vec3,
    beta_pg: f64,
    z_sym: Option<(f64, f64)>,
    p: Vec3,
    vinf: Vec3,
    omega: Vec3,
) -> Vec3 {
    if body_segs.is_empty() {
        return Vec3::ZERO;
    }
    let mut v = Vec3::ZERO;
    let inv_beta = 1.0 / beta_pg;
    for seg in body_segs {
        let vloc = vinf - omega.cross(seg.mid - ref_xyz);
        let q_src = vloc.x * seg.darea_dx * seg.length;
        let d_y = 2.0 * seg.area_mid * vloc.y * seg.length;
        let d_z = 2.0 * seg.area_mid * vloc.z * seg.length;
        let eval_at = |pt: Vec3| -> Vec3 {
            let dr = pt - seg.mid;
            let dx = dr.x * inv_beta;
            let r2 = dx * dx + dr.y * dr.y + dr.z * dr.z + (0.25 * seg.length).powi(2);
            let r = r2.sqrt();
            let r3 = r2 * r;
            let r5 = r3 * r2;
            let vs = Vec3::new(dx * inv_beta, dr.y, dr.z) * (q_src / (FOUR_PI * r3));
            let mu_r = d_y * dr.y + d_z * dr.z;
            let vd = Vec3::new(
                -3.0 * mu_r * dx * inv_beta / r5,
                d_y / r3 - 3.0 * mu_r * dr.y / r5,
                d_z / r3 - 3.0 * mu_r * dr.z / r5,
            ) / FOUR_PI;
            vs + vd
        };
        v += eval_at(p);
        if let Some((sz, zsym)) = z_sym {
            let vm = eval_at(Vec3::new(p.x, p.y, 2.0 * zsym - p.z));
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

