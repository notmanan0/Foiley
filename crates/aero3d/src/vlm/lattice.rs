use crate::mesh::Mesh;
use foiley_core::Vec3;
use std::f64::consts::PI;

pub(super) const FOUR_PI: f64 = 4.0 * PI;

/// Velocity induced at `p` by a straight vortex segment a->b of unit
/// circulation (Biot-Savart), with a viscous core `rc`: at distance h from the
/// line the velocity is scaled by h^2 / sqrt(h^4 + rc^4) (the core AVL uses),
/// which fades out quickly away from the line (1.5% at two core radii,
/// 0.03% at four, against 20% and 6% for h^2 / (h^2 + rc^2)).
#[inline]
pub fn segment(p: Vec3, a: Vec3, b: Vec3, rc: f64) -> Vec3 {
    let r0 = b - a;
    let r1 = p - a;
    let r2 = p - b;
    let c = r1.cross(r2);
    let c2 = c.norm2();
    let n1 = r1.norm();
    let n2 = r2.norm();
    let l0 = r0.norm2();
    if n1 < 1e-10 || n2 < 1e-10 || c2 < 1e-24 * l0.max(1e-30) {
        return Vec3::ZERO;
    }
    // distance from the line, for the core
    let h2 = c2 / l0.max(1e-30);
    let damp = if rc > 0.0 { h2 / h2.hypot(rc * rc) } else { 1.0 };
    let k = r0.dot(r1 / n1 - r2 / n2) / (FOUR_PI * c2) * damp;
    c * k
}

/// Velocity of a semi-infinite vortex starting at `a` going along unit `d`.
#[inline]
pub fn semi_infinite(p: Vec3, a: Vec3, d: Vec3, rc: f64) -> Vec3 {
    let r = p - a;
    let c = d.cross(r);
    let c2 = c.norm2();
    if c2 < 1e-24 {
        return Vec3::ZERO;
    }
    let damp = if rc > 0.0 { c2 / c2.hypot(rc * rc) } else { 1.0 };
    let cosb = r.dot(d) / r.norm().max(1e-30);
    // V = G/(4 pi h) (1 + cos b) e,  e = d x r / |d x r|
    c * ((1.0 + cosb) / (FOUR_PI * c2) * damp)
}

/// Prandtl-Glauert scaled Leishman R^4 horseshoe vortex kernel (exact AVL 3.52 kernel).
#[inline]
pub fn pg_horseshoe(p: Vec3, va: Vec3, vb: Vec3, core: f64, beta: f64, with_wake: bool) -> Vec3 {
    let inv_b = 1.0 / beta;
    let a = Vec3::new((va.x - p.x) * inv_b, va.y - p.y, va.z - p.z);
    let b = Vec3::new((vb.x - p.x) * inv_b, vb.y - p.y, vb.z - p.z);
    let cross = a.cross(b);
    let dot = a.dot(b);
    let ab = b - a;
    let (r2_a, r2_b) = (a.norm2(), b.norm2());
    let rc2 = core * core;
    let rc4 = rc2 * rc2;
    let bound = if rc2 > 0.0 {
        let line = cross.norm2().hypot(ab.norm2() * rc2);
        if line > 1e-30 {
            let ta = (r2_a - dot) / (r2_a * r2_a + rc4).sqrt().sqrt();
            let tb = (r2_b - dot) / (r2_b * r2_b + rc4).sqrt().sqrt();
            cross * ((ta + tb) / line)
        } else {
            Vec3::ZERO
        }
    } else {
        let (ra, rb) = (r2_a.sqrt(), r2_b.sqrt());
        let denom = ra * rb * (ra * rb + dot);
        if denom > 1e-24 { cross * ((ra + rb) / denom) } else { Vec3::ZERO }
    };
    let wake = if with_wake {
        let leg = |r: Vec3, r2: f64| -> Vec3 {
            if r2 <= 1e-30 {
                return Vec3::ZERO;
            }
            let tr2 = r.y * r.y + r.z * r.z;
            let denom = if rc2 > 0.0 { tr2.hypot(rc2) } else { tr2 };
            if denom <= 1e-30 {
                return Vec3::ZERO;
            }
            let factor = (1.0 - r.x / r2.sqrt()) / denom;
            Vec3::new(0.0, r.z * factor, -r.y * factor)
        };
        leg(b, r2_b) - leg(a, r2_a)
    } else {
        Vec3::ZERO
    };
    let v_pg = (bound + wake) / FOUR_PI;
    Vec3::new(v_pg.x * inv_b, v_pg.y, v_pg.z)
}

/// Unit-circulation incompressible horseshoe with a Leishman core and straight +x wake legs.
#[inline]
pub fn leishman_horseshoe(p: Vec3, start: Vec3, end: Vec3, radius: f64) -> Vec3 {
    pg_horseshoe(p, start, end, radius.max(0.0), 1.0, true)
}

/// Core radius of a vortex of a strip of transverse extent `span`, seen from
/// another surface: a quarter of the strip's width.  Within a lattice the
/// nearest leg is half a width from a control point, where this core changes
/// the velocity by 3%; it bounds the velocity where a wake passes closer than
/// that.  A wider core (AVL's is two widths) also weakens the downwash on a tail
/// well clear of the wake: the static margin of the default plane was 60% too
/// high on its default mesh.
pub(crate) fn foreign_core(span: Vec3) -> f64 {
    0.25 * span.y.hypot(span.z)
}

/// The vortex elements of a thin mesh.
#[derive(Clone)]
pub struct Lattice<'a> {
    pub mesh: &'a Mesh,
    pub rings: bool,
    /// downstream neighbour in the strip (None = trailing panel)
    pub(super) next: Vec<Option<usize>>,
    pub rc: f64,
    /// ground plane height below the origin (None = free flight)
    pub ground: Option<f64>,
    /// Prandtl-Glauert compressibility factor sqrt(1 - M^2) (1.0 = incompressible)
    pub beta: f64,
}

impl<'a> Lattice<'a> {
    pub fn new(mesh: &'a Mesh, rings: bool, ground: Option<f64>) -> Self {
        Self::with_mach(mesh, rings, ground, 0.0)
    }

    pub fn with_mach(mesh: &'a Mesh, rings: bool, ground: Option<f64>, mach: f64) -> Self {
        let mut next = vec![None; mesh.panels.len()];
        for s in &mesh.strips {
            for w in s.panels.windows(2) {
                next[w[0]] = Some(w[1]);
            }
        }
        let size = mesh.panels.iter().map(|p| p.size).fold(0.0, f64::max);
        let m = mach.clamp(0.0, crate::MACH_LIMIT);
        let beta = if m >= 0.05 { (1.0 - m * m).sqrt() } else { 1.0 };
        Lattice { mesh, rings, next, rc: 1e-6 * size.max(1e-3), ground, beta }
    }

    #[inline]
    pub(super) fn with_ground_fn(&self, p: Vec3, f: impl Fn(Vec3) -> Vec3) -> Vec3 {
        let v = f(p);
        match self.ground {
            None => v,
            Some(h) => {
                let m = f(Vec3::new(p.x, p.y, -p.z - 2.0 * h));
                v + Vec3::new(m.x, m.y, -m.z)
            }
        }
    }

    /// Velocity at `p` induced by element `j` with unit circulation.
    /// `wake_only` keeps only the trailing legs (Trefftz-type evaluations).
    pub fn element_velocity(&self, j: usize, p: Vec3, wake_only: bool) -> Vec3 {
        self.element_velocity_with_core(j, p, wake_only, self.rc)
    }

    #[inline]
    fn source_cross_core(&self, j: usize) -> f64 {
        let source = &self.mesh.panels[j];
        self.rc.max(foreign_core(source.vb - source.va))
    }

    #[inline]
    pub(super) fn collocation_core(&self, j: usize, i: usize) -> f64 {
        if self.mesh.component(self.mesh.panels[j].wing) == self.mesh.component(self.mesh.panels[i].wing) {
            self.rc
        } else {
            self.source_cross_core(j)
        }
    }

    /// Unit influence at the specified panel's collocation point.
    pub fn control_velocity(&self, j: usize, i: usize) -> Vec3 {
        self.element_velocity_with_core(j, self.mesh.panels[i].ctrl, false, self.collocation_core(j, i))
    }

    pub(super) fn element_velocity_with_core(&self, j: usize, p: Vec3, wake_only: bool, rc: f64) -> Vec3 {
        self.with_ground_fn(p, |q| self.element_velocity_free(j, q, wake_only, rc))
    }

    /// Prandtl-Glauert coordinates of `q`: x stretched by 1 / beta.
    #[inline]
    pub(super) fn pg_point(&self, q: Vec3) -> Vec3 {
        if self.beta < 1.0 { Vec3::new(q.x / self.beta, q.y, q.z) } else { q }
    }

    /// Physical velocity of a velocity evaluated in Prandtl-Glauert coordinates.
    #[inline]
    pub(super) fn pg_velocity(&self, v: Vec3) -> Vec3 {
        if self.beta < 1.0 { Vec3::new(v.x / self.beta, v.y, v.z) } else { v }
    }

    fn element_velocity_free(&self, j: usize, p: Vec3, wake_only: bool, rc: f64) -> Vec3 {
        let pj = &self.mesh.panels[j];
        let (va, vb) = (pj.va, pj.vb);
        let pg_pt = |q: Vec3| self.pg_point(q);
        let pg_vel = |v: Vec3| self.pg_velocity(v);
        let pp = pg_pt(p);
        let (pva, pvb) = (pg_pt(va), pg_pt(vb));
        let d = Vec3::X;
        if !self.rings {
            let legs = semi_infinite(pp, pvb, d, rc) - semi_infinite(pp, pva, d, rc);
            return pg_vel(if wake_only { legs } else { legs + segment(pp, pva, pvb, rc) });
        }
        let v = match self.next[j] {
            Some(k) => {
                if wake_only {
                    return Vec3::ZERO;
                }
                let (na, nb) = (pg_pt(self.mesh.panels[k].va), pg_pt(self.mesh.panels[k].vb));
                segment(pp, pva, pvb, rc) + segment(pp, pvb, nb, rc) + segment(pp, nb, na, rc) + segment(pp, na, pva, rc)
            }
            None => {
                let [la, ta, tb, lb] = pj.nodes;
                let ca = pg_pt(ta + (ta - la) * 0.25);
                let cb = pg_pt(tb + (tb - lb) * 0.25);
                let legs = semi_infinite(pp, cb, d, rc) - semi_infinite(pp, ca, d, rc);
                if wake_only {
                    legs + segment(pp, pvb, cb, rc) + segment(pp, ca, pva, rc)
                } else {
                    segment(pp, pva, pvb, rc) + segment(pp, pvb, cb, rc) + segment(pp, ca, pva, rc) + legs
                }
            }
        };
        pg_vel(v)
    }

    /// Velocity at `p` of element `j`'s own bound segment alone, without its
    /// ground image.
    pub(super) fn own_bound_velocity(&self, j: usize, p: Vec3) -> Vec3 {
        let pj = &self.mesh.panels[j];
        self.pg_velocity(segment(self.pg_point(p), self.pg_point(pj.va), self.pg_point(pj.vb), self.rc))
    }

    /// Net bound circulation on the 1/4-chord segment of each panel.
    pub fn bound_circulation(&self, gamma: &[f64]) -> Vec<f64> {
        if !self.rings {
            return gamma.to_vec();
        }
        let mut b = gamma.to_vec();
        for (j, nx) in self.next.iter().enumerate() {
            if let Some(k) = nx {
                b[*k] -= gamma[j];
            }
        }
        b
    }

    /// Circulation shed by each strip (strength of its trailing legs).
    pub fn strip_circulation(&self, gamma: &[f64]) -> Vec<f64> {
        self.mesh
            .strips
            .iter()
            .map(|s| if self.rings { s.panels.last().map(|&j| gamma[j]).unwrap_or(0.0) } else { s.panels.iter().map(|&j| gamma[j]).sum() })
            .collect()
    }

    /// Total induced velocity at a point (all elements).
    pub fn induced(&self, gamma: &[f64], p: Vec3) -> Vec3 {
        let mut v = Vec3::ZERO;
        for (j, g) in gamma.iter().enumerate() {
            if *g != 0.0 {
                v += self.element_velocity(j, p, false) * *g;
            }
        }
        v
    }
}

#[cfg(test)]
mod junction_tests {
    use super::*;
    use crate::{foildb::FoilDb, geom::Plane, mesh::{build, MeshOptions}};

    #[test]
    fn leishman_wake_retains_the_analytic_velocity_at_one_core_radius() {
        let a = -Vec3::Y;
        let b = Vec3::Y;
        let far_downstream = Vec3::X * 1e6;
        let velocity = leishman_horseshoe(far_downstream, a, b, 1.0);
        // Two opposite trailing legs each contribute 1/(2*pi*sqrt(2)).
        assert!((velocity.z + 1.0 / (PI * 2.0_f64.sqrt())).abs() < 1e-10);
        assert!(leishman_horseshoe(a, a, b, 1.0).is_finite());
        let p = Vec3::new(0.3, 0.1, -0.7);
        let finite = leishman_horseshoe(p, a, b, 0.1);
        assert!((finite + leishman_horseshoe(p, b, a, 0.1)).norm() < 1e-14);
        let filament = segment(p, a, b, 0.0) + semi_infinite(p, b, Vec3::X, 0.0)
            - semi_infinite(p, a, Vec3::X, 0.0);
        assert!((leishman_horseshoe(p, a, b, 1e-8) - filament).norm() < 1e-14);
    }

    #[test]
    fn nearby_foreign_collocation_point_has_bounded_influence() {
        let plane = Plane::default_plane("flat", "flat");
        let options = MeshOptions { allow_missing_foils: true, ..Default::default() };
        let mut mesh = build(&plane, &FoilDb::new(), &options).unwrap();
        let source = &mesh.panels[0];
        let i = mesh.panels.iter().position(|p| p.wing != source.wing).unwrap();
        let probe = (source.va + source.vb) * 0.5 + Vec3::Z * 1e-6;
        mesh.panels[i].ctrl = probe;
        for rings in [false, true] {
            let lattice = Lattice::new(&mesh, rings, None);
            assert_eq!(lattice.control_velocity(0, 0), lattice.element_velocity(0, mesh.panels[0].ctrl, false));
            assert!(lattice.control_velocity(0, i).norm() < 0.01 * lattice.element_velocity(0, probe, false).norm());
        }
    }
}
