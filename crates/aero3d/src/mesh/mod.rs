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
use foiley_core::{Spacing, Vec3};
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
        Panel { nodes, normal, area, centre, l, m, size, ctrl, va, vb, kind, wing, body_id: None, strip, trailing: false, leading: false, flap: None }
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
        Panel { nodes: [a, b, c, c], normal, area, centre, l, m, size, ctrl: centre, va: a, vb: b, kind, wing, body_id: None, strip, trailing: false, leading: false, flap: None }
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
    /// trailing-edge end points (sides A and B)
    pub te_a: Vec3,
    pub te_b: Vec3,
    /// mid-surface normal
    pub normal: Vec3,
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
}

impl Strip {
    /// For thin strips the trailing panel; for thick the lower trailing panel.
    pub fn te_panel_low(&self) -> usize {
        if self.panels.is_empty() {
            0
        } else {
            self.panels[0]
        }
    }
}

#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct WingMesh {
    pub name: String,
    pub kind: WingKind,
    pub strips: std::ops::Range<usize>,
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
    /// neighbour panels used for surface-gradient reconstruction
    pub neighbours: Vec<Vec<usize>>,
    /// number of wing panels (fuse panels follow)
    pub n_wing_panels: usize,
    /// wing roots trimmed on a fuselage: (left root strip, right root strip);
    /// their circulation is carried across the fuselage in the Trefftz plane
    #[serde(default)]
    pub carry: Vec<(usize, usize)>,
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

pub use build::build;

impl Mesh {
    pub fn total_wing_area(&self) -> f64 {
        self.strips.iter().map(|s| s.area).sum()
    }
    /// Strip index range of a wing.
    pub fn wing_strips(&self, iw: usize) -> std::ops::Range<usize> {
        self.wings.get(iw).map(|w| w.strips.clone()).unwrap_or(0..0)
    }
    /// Spacing helper re-export for UIs.
    pub fn spacing_labels() -> Vec<(&'static str, Spacing)> {
        Spacing::ALL.iter().map(|s| (s.label(), *s)).collect()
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
        assert!((m.total_wing_area() - 0.4).abs() < 1e-3);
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
