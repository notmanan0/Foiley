//! The trailing-edge wake of the thick-panel method: geometric wake
//! columns shed from every strip, and unit-solution superposition.

use crate::mesh::{Mesh, Panel, PanelKind};
use foiley_core::Vec3;

/// Wake panels shed from one strip's trailing edge.
#[derive(Clone, Debug)]
pub struct WakeColumn {
    pub strip: usize,
    /// panels whose mean doublet strength defines the upper / lower TE value
    /// (one quad, or the two triangles of a split quad)
    pub upper_te: Vec<usize>,
    pub lower_te: Vec<usize>,
    pub panels: Vec<Panel>,
}

/// Doublets for one operating point from the unit solutions u, v, w, p, q, r.
pub(crate) fn combine_unit(unit: &[Vec<f64>; 6], vinf: Vec3, omega: Vec3) -> Vec<f64> {
    let c = [vinf.x, vinf.y, vinf.z, omega.x, omega.y, omega.z];
    let mut mu = vec![0.0; unit[0].len()];
    for k in 0..6 {
        if c[k] != 0.0 {
            for (m, u) in mu.iter_mut().zip(&unit[k]) {
                *m += c[k] * u;
            }
        }
    }
    mu
}

/// The wake that closes a wing across the fuselage between its trimmed roots
/// (`Mesh::carry`).  The circulation goes on through the body: without this
/// sheet the two halves would each shed a root vortex, as if the wing had a gap.
pub(crate) struct CarryWake {
    /// strips left and right of the body
    pub strips: (usize, usize),
    pub panels: Vec<Panel>,
}

pub(crate) fn build_carry_wake(mesh: &Mesh, length: f64, n: usize, ratio: f64) -> Vec<CarryWake> {
    let xend = wake_end(mesh, length);
    mesh.carry.iter().map(|&(l, r)| CarryWake { strips: (l, r), panels: shed(mesh.strips[l].te_b, mesh.strips[r].te_a, xend, n, ratio, l) }).collect()
}

fn wake_end(mesh: &Mesh, length: f64) -> f64 {
    mesh.strips.iter().map(|s| s.te_a.x.max(s.te_b.x)).fold(f64::MIN, f64::max) + length
}

/// `n` wake panels from the edge `a`-`b` to x = `xend`, each `ratio` longer than
/// the one before.
fn shed(mut a: Vec3, mut b: Vec3, xend: f64, n: usize, ratio: f64, strip: usize) -> Vec<Panel> {
    let n = n.max(1);
    let series: f64 = (0..n).map(|k| ratio.powi(k as i32)).sum();
    let (mut la, mut lb) = ((xend - a.x) / series, (xend - b.x) / series);
    (0..n)
        .map(|_| {
            let (a2, b2) = (a + Vec3::X * la, b + Vec3::X * lb);
            let p = mesh_panel([a, a2, b2, b], strip);
            (a, b) = (a2, b2);
            la *= ratio;
            lb *= ratio;
            p
        })
        .collect()
}

pub(crate) fn build_wake(mesh: &Mesh, length: f64, n: usize, ratio: f64) -> Vec<WakeColumn> {
    let xend = wake_end(mesh, length);
    mesh.strips
        .iter()
        .enumerate()
        .filter(|(_, s)| s.panels.len() >= 2)
        .map(|(is, s)| {
            let mut lower_te = vec![s.te_low];
            lower_te.extend(s.te_low2);
            let mut upper_te = vec![s.te_up];
            upper_te.extend(s.te_up2);
            WakeColumn { strip: is, upper_te, lower_te, panels: shed(s.te_a, s.te_b, xend, n, ratio, is) }
        })
        .collect()
}

fn mesh_panel(nodes: [Vec3; 4], strip: usize) -> Panel {
    // reuse the mesh panel constructor through a tiny thin mesh panel
    let [la, ta, tb, lb] = nodes;
    let nn = (tb - la).cross(lb - ta);
    let normal = nn.normalized();
    let centre = (la + ta + tb + lb) * 0.25;
    let mut m = ((lb + tb) * 0.5 - centre).normalized();
    m = (m - normal * normal.dot(m)).normalized();
    let l = m.cross(normal);
    Panel {
        nodes,
        normal,
        area: 0.5 * nn.norm(),
        centre,
        l,
        m,
        size: (tb - la).norm().max((lb - ta).norm()),
        ctrl: centre,
        va: la,
        vb: lb,
        kind: PanelKind::Mid,
        wing: usize::MAX,
        body_id: None,
        strip: Some(strip),
        trailing: false,
        leading: false,
        flap: None,
        covered: false,
    }
}
