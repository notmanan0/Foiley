//! Panel meshes.
//!
//! * Thin meshes put one layer of quads on the camber surface of every
//!   wing (vortex-lattice methods); fuselages are ignored.
//! * Thick meshes wrap the upper and lower surfaces, close the wing tips
//!   (and open roots) with patches, and include fuselages (panel method).
//!
//! Panels of a strip are ordered from the leading edge to the trailing edge
//! for thin meshes, and from the lower trailing edge around the leading edge
//! to the upper trailing edge for thick meshes.  Node order is
//! [LA, TA, TB, LB] (leading/trailing, side A/B); the normal is
//! (TB-LA) x (LB-TA) and points outwards (or up for thin surfaces).
//!
//! Every body in `Plane::fuses` is meshed (its panels carry `body_id`).  A
//! two-sided wing root is trimmed against the body it intersects (bounding-box
//! prefilter, then the section intersection), which gives that wing-body pair
//! its carry-through segment.  Bodies that interpenetrate each other are an
//! error (BVH over the body triangles).

use crate::geom::WingKind;
use foiley_core::Vec3;
use serde::{Deserialize, Serialize};
use std::collections::HashMap;

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub enum PanelKind {
    Mid,
    Bot,
    Top,
    Tip,
    Fuse,
}

#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct Panel {
    /// [LA, TA, TB, LB]
    pub nodes: [Vec3; 4],
    pub normal: Vec3,
    pub area: f64,
    /// collocation point (centroid)
    pub centre: Vec3,
    /// unit tangent vectors of the local frame (l x m = normal)
    pub l: Vec3,
    pub m: Vec3,
    /// characteristic size (max diagonal)
    pub size: f64,
    /// VLM control point (3/4 chord)
    pub ctrl: Vec3,
    /// VLM bound vortex end points (1/4 chord), side A and B
    pub va: Vec3,
    pub vb: Vec3,
    pub kind: PanelKind,
    /// wing index, or usize::MAX for fuselage panels
    pub wing: usize,
    /// body (index into `Plane::fuses`) of a fuselage panel; None for wing panels
    #[serde(default)]
    pub body_id: Option<usize>,
    pub strip: Option<usize>,
    pub trailing: bool,
    pub leading: bool,
    pub flap: Option<usize>,
    /// body panel inside a wing's root section: no air touches it
    #[serde(default)]
    pub covered: bool,
}

impl Panel {
    fn new(nodes: [Vec3; 4], kind: PanelKind, wing: usize, strip: Option<usize>) -> Panel {
        let [la, ta, tb, lb] = nodes;
        let nn = (tb - la).cross(lb - ta);
        let area = 0.5 * nn.norm();
        let normal = nn.normalized();
        let centre = (la + ta + tb + lb) * 0.25;
        // m: from centre towards the midpoint of side B ("spanwise"), l = m x n
        let mut m = ((lb + tb) * 0.5 - centre).normalized();
        m = (m - normal * normal.dot(m)).normalized();
        let l = m.cross(normal);
        let size = (tb - la).norm().max((lb - ta).norm());
        let va = la + (ta - la) * 0.25;
        let vb = lb + (tb - lb) * 0.25;
        let ctrl = ((la + (ta - la) * 0.75) + (lb + (tb - lb) * 0.75)) * 0.5;
        Panel { nodes, normal, area, centre, l, m, size, ctrl, va, vb, kind, wing, body_id: None, strip, trailing: false, leading: false, flap: None, covered: false }
    }

    /// A panel of a sheet that belongs to no surface.
    pub(crate) fn quad(nodes: [Vec3; 4]) -> Panel {
        Panel::new(nodes, PanelKind::Mid, usize::MAX, None)
    }

    /// A triangular panel (stored with the last node repeated).
    pub fn tri(a: Vec3, b: Vec3, c: Vec3, kind: PanelKind, wing: usize, strip: Option<usize>) -> Panel {
        let nn = (b - a).cross(c - a);
        let area = 0.5 * nn.norm();
        let normal = nn.normalized();
        let centre = (a + b + c) / 3.0;
        let mut m = (b - a).normalized();
        m = (m - normal * normal.dot(m)).normalized();
        let l = m.cross(normal);
        let size = (b - a).norm().max((c - b).norm()).max((a - c).norm());
        Panel { nodes: [a, b, c, c], normal, area, centre, l, m, size, ctrl: centre, va: a, vb: b, kind, wing, body_id: None, strip, trailing: false, leading: false, flap: None, covered: false }
    }

    /// Ends A and B of the line across the panel through `ctrl`.
    pub fn ctrl_line(&self) -> (Vec3, Vec3) {
        let [la, ta, tb, lb] = self.nodes;
        (la.lerp(ta, 0.75), lb.lerp(tb, 0.75))
    }

    pub fn is_tri(&self) -> bool {
        (self.nodes[3] - self.nodes[2]).norm2() == 0.0
    }
}

/// A spanwise strip of a wing (one chordwise row of panels).
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct Strip {
    pub wing: usize,
    pub left: bool,
    /// surface index (panel between sections `surf` and `surf+1`)
    pub surf: usize,
    /// spanwise fraction of the strip centre within the surface
    pub tau: f64,
    pub foil_a: String,
    pub foil_b: String,
    pub chord: f64,
    pub area: f64,
    pub width: f64,
    /// quarter-chord point
    pub c4: Vec3,
    pub le: Vec3,
    /// leading-edge end points (sides A and B)
    #[serde(default)]
    pub le_a: Vec3,
    #[serde(default)]
    pub le_b: Vec3,
    /// trailing-edge end points (sides A and B)
    pub te_a: Vec3,
    pub te_b: Vec3,
    /// mid-surface normal
    pub normal: Vec3,
    /// normal of the chord plane without flap deflection: 2D polars measure
    /// their angle of attack from it
    pub chord_normal: Vec3,
    /// signed developed span position of the strip centre (negative = left half)
    pub span_pos: f64,
    /// geometric twist, degrees
    pub twist: f64,
    /// panels of the strip (see module docs for the order)
    pub panels: Vec<usize>,
    /// thick meshes: panels touching the trailing edge on the lower and upper side
    #[serde(default)]
    pub te_low: usize,
    #[serde(default)]
    pub te_up: usize,
    /// second triangle of a TE quad (uniform doublets use the mean; linear
    /// doublets take the trace from the triangle that owns the TE segment)
    #[serde(default)]
    pub te_low2: Option<usize>,
    #[serde(default)]
    pub te_up2: Option<usize>,
    /// deflection of the flap this strip belongs to, degrees (+ down; 0 off a
    /// flap), from `MeshOptions::flaps`
    #[serde(default)]
    pub flap_deg: f64,
    /// Lines across the mid surface, from side A to side B, and the share of the
    /// strip's circulation bound on each, as the other surfaces see it.  Empty
    /// (all of it at the trailing edge) unless the wing is joined to a body.
    #[serde(default)]
    pub bound: Vec<(Vec3, Vec3, f64)>,
}

#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct WingMesh {
    pub name: String,
    pub kind: WingKind,
    pub strips: std::ops::Range<usize>,
    /// Wings joined end to end (a wing entered in several pieces, a winglet)
    /// share a component: their lattices are one surface, so their vortices
    /// act on each other without a core.
    #[serde(default)]
    pub component: usize,
}

#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct FlapInfo {
    pub wing: usize,
    /// index of the flap within its wing (left tip to right tip)
    pub index: usize,
    pub name: String,
    pub hinge_a: Vec3,
    pub hinge_b: Vec3,
    /// side of the wing the flap is on
    #[serde(default)]
    pub left: bool,
    /// wing surface (between sections `surf` and `surf + 1`)
    #[serde(default)]
    pub surf: usize,
    /// hinge chord fraction used for the surface (mean of its two foils' hinges)
    #[serde(default)]
    pub xhinge: f64,
}

#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct Mesh {
    pub panels: Vec<Panel>,
    pub strips: Vec<Strip>,
    pub wings: Vec<WingMesh>,
    pub flaps: Vec<FlapInfo>,
    pub thick: bool,
    /// number of wing panels (fuse panels follow)
    pub n_wing_panels: usize,
    /// wing roots trimmed on a fuselage: (left root strip, right root strip);
    /// their circulation is carried across the fuselage in the Trefftz plane
    #[serde(default)]
    pub carry: Vec<(usize, usize)>,
    /// `(index in carry, l, point)`: between lines `l` and `l + 1` of the root
    /// strips' `bound`, the mid surface goes through the body's skin at the centre
    /// line, because the wing passes over or under a part of the body
    #[serde(default)]
    pub through: Vec<(usize, usize, Vec3)>,
    /// `(wing, body)` of trimmed roots that do not meet the body edge to edge in
    /// a triangle mesh, because their section does not lie on it as a whole
    #[serde(default)]
    pub loose_roots: Vec<(usize, usize)>,
}

/// Options for mesh generation.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct MeshOptions {
    pub thick: bool,
    pub include_fuse: bool,
    /// flap deflections, degrees (+ = trailing edge down), keyed by (wing, flap index)
    pub flaps: HashMap<(usize, usize), f64>,
    /// Absolute deflection of all hinged flap regions on this elevator wing.
    pub elevator: Option<(usize, f64)>,
    /// extra tilt per wing (control polars), degrees
    pub tilts: HashMap<usize, f64>,
    /// use a flat plate for foils that are not loaded instead of failing
    pub allow_missing_foils: bool,
    /// split every panel into triangles (triangle panel method)
    pub triangulate: bool,
    /// display only: add fuselage panels to thin meshes too
    pub fuse_in_thin: bool,
    /// thin meshes: deflect flaps by turning the flap panels' normals about
    /// the hinge instead of moving their nodes (the small-disturbance model
    /// of AVL).  The vortex lattices use it: with the nodes moved, the ring
    /// sides of a deflected flap and of the undeflected wing beside it,
    /// which carry the chordwise running sum of circulation, separate at the
    /// flap's side edge into a close vortex pair whose strength grows with
    /// the lift, so VLM2's flap increments fell with angle of attack.
    pub flap_normals: bool,
}

mod build;
mod bvh;
mod joint;

pub use build::build;

impl Mesh {
    /// Wings that still run through a body after the roots are cut: `(wing,
    /// body)`.  Their panels inside the body carry load that is not there.
    pub fn wings_in_bodies(&self, plane: &crate::geom::Plane) -> Vec<(usize, usize)> {
        bvh::wings_in_bodies(&self.strips, &plane.fuses)
    }

    /// Strip index range of a wing.
    pub fn wing_strips(&self, iw: usize) -> std::ops::Range<usize> {
        self.wings.get(iw).map(|w| w.strips.clone()).unwrap_or(0..0)
    }

    /// The component wing `iw` belongs to (None for fuselage panels).
    pub fn component(&self, iw: usize) -> Option<usize> {
        self.wings.get(iw).map(|w| w.component)
    }

    /// Give wings whose end trailing-edge points coincide the same component.
    fn join_wings(&mut self) {
        // trailing-edge ends of the runs of joined strips, with their strip width
        let ends: Vec<Vec<(Vec3, f64)>> = self
            .wings
            .iter()
            .map(|w| {
                let strips = &self.strips[w.strips.clone()];
                let mut out = Vec::new();
                for (k, s) in strips.iter().enumerate() {
                    let tol = 1e-6 * s.width;
                    if k == 0 || (strips[k - 1].te_b - s.te_a).norm() > tol {
                        out.push((s.te_a, s.width));
                    }
                    if k + 1 == strips.len() || (strips[k + 1].te_a - s.te_b).norm() > tol {
                        out.push((s.te_b, s.width));
                    }
                }
                out
            })
            .collect();
        for w in 0..self.wings.len() {
            self.wings[w].component = w;
        }
        for i in 1..ends.len() {
            for j in 0..i {
                let touch = ends[i].iter().any(|a| ends[j].iter().any(|b| (a.0 - b.0).norm() < 0.02 * a.1.min(b.1)));
                let (ci, cj) = (self.wings[i].component, self.wings[j].component);
                if touch && ci != cj {
                    for w in &mut self.wings {
                        if w.component == ci.max(cj) {
                            w.component = ci.min(cj);
                        }
                    }
                }
            }
        }
    }

    /// Error when any part of the mesh lies on or below the ground plane,
    /// `h` below the origin.
    pub(crate) fn check_above_ground(&self, ground: Option<f64>) -> Result<(), crate::PlaneError> {
        match ground {
            Some(h) if !h.is_finite() || self.panels.iter().flat_map(|p| p.nodes).any(|p| p.z <= -h) => {
                Err(crate::PlaneError::Input("the mesh must lie above the ground plane".into()))
            }
            _ => Ok(()),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::foildb::FoilDb;
    use crate::geom::{Plane, Wing, WingSection};
    use foiley_foil2d::Foil;

    fn db() -> FoilDb {
        let mut d = FoilDb::new();
        d.add_foil(&Foil::naca("0012").unwrap());
        let mut f = Foil::naca("2412").unwrap();
        f.name = "flapped".into();
        f.hinge = Some((0.75, 0.5));
        d.add_foil(&f);
        d
    }

    #[test]
    fn thin_mesh_rect() {
        let w = Wing::new("w", WingKind::Main, vec![WingSection::new(0.0, 0.2, 0.0, "NACA 0012"), WingSection::new(1.0, 0.2, 0.0, "NACA 0012")]);
        let p = Plane { name: "p".into(), description: String::new(), wings: vec![w], fuses: vec![], point_masses: vec![] };
        let m = build(&p, &db(), &MeshOptions::default()).unwrap();
        assert_eq!(m.strips.len(), 22);
        assert_eq!(m.panels.len(), 22 * 13);
        let a: f64 = m.panels.iter().map(|p| p.area).sum();
        assert!((a - 0.4).abs() < 1e-3, "{a}");
        assert!(m.panels.iter().all(|p| p.normal.z > 0.99));
        // strips ordered left to right
        assert!(m.strips[0].span_pos < 0.0 && m.strips[21].span_pos > 0.0);
        let strips: f64 = m.strips.iter().map(|s| s.area).sum();
        assert!((strips - 0.4).abs() < 1e-3, "{strips}");
    }

    #[test]
    fn thick_mesh_closed() {
        let w = Wing::new("w", WingKind::Main, vec![WingSection::new(0.0, 0.2, 0.0, "NACA 0012"), WingSection::new(1.0, 0.2, 0.0, "NACA 0012")]);
        let p = Plane { name: "p".into(), description: String::new(), wings: vec![w], fuses: vec![], point_masses: vec![] };
        let m = build(&p, &db(), &MeshOptions { thick: true, ..Default::default() }).unwrap();
        // closed surface: sum of n*A ~ 0
        let s = m.panels.iter().fold(Vec3::ZERO, |a, p| a + p.normal * p.area);
        assert!(s.norm() < 1e-6, "{s:?}");
        // volume via divergence theorem ~ area(0012) * c^2 * span
        let v: f64 = m.panels.iter().map(|p| p.centre.dot(p.normal) * p.area).sum::<f64>() / 3.0;
        assert!((v - 0.0822 * 0.04 * 2.0).abs() / v < 0.03, "{v}");
    }

    #[test]
    fn flaps_deflect() {
        let mut w = Wing::new("w", WingKind::Main, vec![WingSection::new(0.0, 0.2, 0.0, "flapped"), WingSection::new(1.0, 0.2, 0.0, "flapped")]);
        w.sections[0].ny = 4;
        let p = Plane { name: "p".into(), description: String::new(), wings: vec![w], fuses: vec![], point_masses: vec![] };
        let mut o = MeshOptions::default();
        let m0 = build(&p, &db(), &o).unwrap();
        assert_eq!(m0.flaps.len(), 2);
        o.flaps.insert((0, 1), 10.0);
        let m1 = build(&p, &db(), &o).unwrap();
        let s = m1.strips.len() - 1;
        assert!(m1.strips[s].te_b.z < m0.strips[s].te_b.z - 0.005, "right flap TE should go down");
        assert!((m1.strips[0].te_a.z - m0.strips[0].te_a.z).abs() < 1e-12, "left flap untouched");
    }

    #[test]
    fn fuse_mesh() {
        let mut p = Plane::default_plane("NACA 0012", "NACA 0012");
        p.fuses.push(crate::geom::Fuse::default_pod());
        let m = build(&p, &db(), &MeshOptions { thick: true, include_fuse: true, ..Default::default() }).unwrap();
        assert!(m.panels.len() > m.n_wing_panels);
        let fuse_out = m.panels[m.n_wing_panels..].iter().fold(Vec3::ZERO, |a, p| a + p.normal * p.area);
        // open nose/tail only: nearly closed
        assert!(fuse_out.norm() < 1e-3, "{fuse_out:?}");
    }
}
