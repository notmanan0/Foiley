//! Plane geometry: wings defined by sections, fuselages defined by frames,
//! point masses; reference dimensions and inertia.
//!
//! Axes: x aft, y to the right (starboard), z up.  Angles in degrees.

use crate::foildb::FoilDb;
use foiley_core::Vec3;
use serde::{Deserialize, Serialize};


mod fuse;
mod wing;

pub use fuse::{Fuse, FuseFrame, FuseSectionCache, NurbsBody, NurbsFrame};
pub use wing::{PointMass, SectionFrame, Wing, WingKind, WingSection};

/// Mass properties: mass, CoG, inertia tensor about the CoG.
#[derive(Clone, Copy, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct Inertia {
    pub mass: f64,
    pub cog: Vec3,
    pub ixx: f64,
    pub iyy: f64,
    pub izz: f64,
    pub ixz: f64,
    pub ixy: f64,
    pub iyz: f64,
}

/// Accumulates lumped masses and returns mass, CoG and inertia about the CoG.
#[derive(Default)]
struct MassAcc {
    m: Vec<(f64, Vec3)>,
}
impl MassAcc {
    fn add(&mut self, m: f64, p: Vec3) {
        if m > 0.0 && p.is_finite() {
            self.m.push((m, p));
        }
    }
    fn finish(&self) -> Inertia {
        let mass: f64 = self.m.iter().map(|a| a.0).sum();
        if mass <= 0.0 {
            return Inertia::default();
        }
        let cog = self.m.iter().fold(Vec3::ZERO, |a, (m, p)| a + *p * *m) / mass;
        let mut i = Inertia { mass, cog, ..Default::default() };
        for (m, p) in &self.m {
            let d = *p - cog;
            i.ixx += m * (d.y * d.y + d.z * d.z);
            i.iyy += m * (d.x * d.x + d.z * d.z);
            i.izz += m * (d.x * d.x + d.y * d.y);
            i.ixz += m * d.x * d.z;
            i.ixy += m * d.x * d.y;
            i.iyz += m * d.y * d.z;
        }
        i
    }
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Plane {
    pub name: String,
    #[serde(default)]
    pub description: String,
    pub wings: Vec<Wing>,
    #[serde(default)]
    pub fuses: Vec<Fuse>,
    #[serde(default)]
    pub point_masses: Vec<PointMass>,
}

impl Plane {
    /// A conventional glider-like default (wing, elevator, fin, pod).
    pub fn default_plane(wing_foil: &str, tail_foil: &str) -> Plane {
        Plane {
            name: "Plane".into(),
            description: String::new(),
            wings: vec![Wing::default_main(wing_foil), Wing::default_elevator(tail_foil), Wing::default_fin(tail_foil)],
            fuses: vec![],
            point_masses: vec![PointMass { tag: "ballast / battery".into(), mass: 0.6, position: Vec3::new(-0.08, 0.0, 0.0) }],
        }
    }

    pub fn validate(&self) -> Result<(), String> {
        if self.wings.is_empty() {
            return Err("the plane has no wing".into());
        }
        for w in &self.wings {
            w.validate()?;
        }
        for f in &self.fuses {
            f.validate()?;
        }
        Ok(())
    }

    /// The reference wing (first main wing, or the first wing).
    pub fn main_wing(&self) -> Option<&Wing> {
        self.wings.iter().find(|w| w.kind == WingKind::Main).or(self.wings.first())
    }

    /// Foil names used by the wings.
    pub fn foil_names(&self) -> Vec<String> {
        let mut v: Vec<String> = Vec::new();
        for w in &self.wings {
            for s in &w.sections {
                for f in [&s.foil_left, &s.foil_right] {
                    if !v.contains(f) {
                        v.push(f.clone());
                    }
                }
            }
        }
        v
    }

    /// Tail volumes (horizontal, vertical) relative to the main wing.
    pub fn tail_volumes(&self) -> (f64, f64) {
        let Some(m) = self.main_wing() else { return (0.0, 0.0) };
        let xm = m.position.x + m.sections[0].offset + 0.25 * m.sections[0].chord;
        let (sm, cm, bm) = (m.projected_area(), m.mac(), m.projected_span());
        let mut h = 0.0;
        let mut v = 0.0;
        for w in &self.wings {
            let l = w.position.x + w.sections[0].offset + 0.25 * w.sections[0].chord - xm;
            match w.kind {
                WingKind::Elevator if sm * cm > 0.0 => h += w.projected_area() * l / (sm * cm),
                WingKind::Fin if sm * bm > 0.0 => v += w.planform_area() * l / (sm * bm),
                _ => {}
            }
        }
        (h, v)
    }

    /// Mass properties.  Wing structural mass is spread over the wing
    /// volume (by local foil thickness), fuselage mass over its skin.
    pub fn inertia(&self, db: &FoilDb) -> Inertia {
        let mut acc = MassAcc::default();
        for w in &self.wings {
            for pm in &w.point_masses {
                acc.add(pm.mass, w.position + pm.position);
            }
            if w.mass > 0.0 {
                let mut elems: Vec<(f64, Vec3)> = Vec::new();
                for left in if w.two_sided { vec![false, true] } else { vec![false] } {
                    let fr = w.frames(left);
                    for i in 0..fr.len() - 1 {
                        let (sa, sb) = (db.shape(w.foil(i, left)), db.shape(w.foil(i + 1, left)));
                        let ta = sa.as_ref().map(|s| s.area).unwrap_or(0.0);
                        let tb = sb.as_ref().map(|s| s.area).unwrap_or(0.0);
                        let ns = 10;
                        let nc = 8;
                        let span = (fr[i + 1].q4 - fr[i].q4).norm();
                        for k in 0..ns {
                            let t = (k as f64 + 0.5) / ns as f64;
                            let c = fr[i].chord + t * (fr[i + 1].chord - fr[i].chord);
                            let thick_area = (ta + t * (tb - ta)).max(0.01) * c * c;
                            for l in 0..nc {
                                let xi = (l as f64 + 0.5) / nc as f64;
                                // thickness-weighted chordwise distribution ~ sqrt(xi)(1-xi)
                                let wgt = xi.sqrt() * (1.0 - xi) + 0.05;
                                let p = fr[i].point(xi, 0.0).lerp(fr[i + 1].point(xi, 0.0), t);
                                elems.push((thick_area * span / ns as f64 * wgt, p));
                            }
                        }
                    }
                }
                let tot: f64 = elems.iter().map(|e| e.0).sum();
                if tot > 0.0 {
                    for (v, p) in elems {
                        acc.add(w.mass * v / tot, p);
                    }
                }
            }
        }
        for f in &self.fuses {
            if f.mass > 0.0 {
                let tris = f.world_triangles(30, 12);
                let tot: f64 = tris.iter().map(|t| 0.5 * (t[1] - t[0]).cross(t[2] - t[0]).norm()).sum();
                if tot > 0.0 {
                    for t in &tris {
                        let a = 0.5 * (t[1] - t[0]).cross(t[2] - t[0]).norm();
                        acc.add(f.mass * a / tot, (t[0] + t[1] + t[2]) / 3.0);
                    }
                }
            }
        }
        for pm in &self.point_masses {
            acc.add(pm.mass, pm.position);
        }
        acc.finish()
    }

    /// Reference dimensions from the main wing: (area, span, chord).
    pub fn reference(&self, projected: bool) -> (f64, f64, f64) {
        match self.main_wing() {
            Some(w) => {
                if projected {
                    (w.projected_area(), w.projected_span(), w.mac())
                } else {
                    (w.planform_area(), w.planform_span(), w.mac())
                }
            }
            None => (1.0, 1.0, 1.0),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn rectangle_dims() {
        let mut w = Wing::new("w", WingKind::Main, vec![WingSection::new(0.0, 0.2, 0.0, "f"), WingSection::new(1.0, 0.2, 0.0, "f")]);
        assert!((w.planform_area() - 0.4).abs() < 1e-12);
        assert!((w.mac() - 0.2).abs() < 1e-12);
        assert!((w.aspect_ratio() - 10.0).abs() < 1e-12);
        w.sections[0].dihedral = 60.0;
        assert!((w.projected_span() - 1.0).abs() < 1e-12);
        let fr = w.frames(false);
        assert!((fr[1].le().z - 60f64.to_radians().sin()).abs() < 1e-12);
        let fl = w.frames(true);
        assert!((fl[1].le().y + 0.5).abs() < 1e-12);
    }
    #[test]
    fn twist_and_fin() {
        let mut w = Wing::new("w", WingKind::Main, vec![WingSection::new(0.0, 1.0, 0.0, "f"), WingSection::new(1.0, 1.0, 0.0, "f")]);
        w.sections[1].twist = 10.0;
        let fr = w.frames(false);
        // nose up: TE below LE
        assert!(fr[1].te().z < fr[1].le().z);
        // twisted about quarter chord
        assert!((fr[1].point(0.25, 0.0) - Vec3::new(0.25, 1.0, 0.0)).norm() < 1e-12);
        let f = Wing::default_fin("f");
        let tip = f.frames(false)[1].le();
        assert!(tip.z > 0.25 && tip.y.abs() < 1e-9, "{tip:?}");
    }
    #[test]
    fn taper_mac() {
        let w = Wing::new("w", WingKind::Main, vec![WingSection::new(0.0, 0.3, 0.0, "f"), WingSection::new(1.5, 0.15, 0.0, "f")]);
        // MAC = 2/3 cr (1+l+l^2)/(1+l)
        let l: f64 = 0.5;
        assert!((w.mac() - 2.0 / 3.0 * 0.3 * (1.0 + l + l * l) / (1.0 + l)).abs() < 1e-12);
    }
}
