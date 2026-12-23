//! The joint between a wing root and the body it leaves (triangle meshes).
//!
//! The strength of the doublets on the body jumps along the root section by the
//! strength on the wing beside it, so the panels of both have to meet edge to
//! edge there.  The root nodes are put on the body's facets, the body panels
//! around the root section are taken out, and the gap is filled again with
//! triangles that share the edges of both sides.  The part of the body inside
//! the root section stays, as the section itself: it keeps the body closed.

use super::{Panel, PanelKind};
use foiley_core::Vec3;
use spade::handles::FixedVertexHandle;
use spade::{AngleLimit, ConstrainedDelaunayTriangulation, Point2, RefinementParameters, Triangulation};
use std::collections::HashMap;

/// Where the line from `from` to `to` comes out of a body, as a fraction of it,
/// nearest to `from`.  The line goes on both ways.
fn exit(body: &[Panel], from: Vec3, to: Vec3) -> Option<f64> {
    let d = to - from;
    let hit = |p: &Panel| {
        let [a, b, c, _] = p.nodes;
        let (e1, e2) = (b - a, c - a);
        let h = d.cross(e2);
        let det = e1.dot(h);
        if d.dot(p.normal) <= 0.0 || det.abs() <= 1e-14 * e1.norm() * e2.norm() * d.norm() {
            return None;
        }
        // a line through the edge of two facets must not miss both
        const TOL: f64 = 1e-9;
        let s = from - a;
        let q = s.cross(e1);
        let (u, v) = (s.dot(h) / det, d.dot(q) / det);
        (u >= -TOL && v >= -TOL && u + v <= 1.0 + TOL).then(|| e2.dot(q) / det)
    };
    body.iter().filter_map(hit).min_by(|a, b| a.abs().total_cmp(&b.abs()))
}

/// The point of the line through `a` and `b` in the plane y = 0.
pub(super) fn on_centre(a: Vec3, b: Vec3) -> Option<Vec3> {
    let t = a.y / (a.y - b.y);
    t.is_finite().then(|| Vec3 { y: 0.0, ..a.lerp(b, t) })
}

/// End of one spanwise line of a wing.
#[derive(Clone, Copy)]
struct End {
    at: Vec3,
    /// on the skin of the body; otherwise the line passes over or under the body
    /// and ends in the plane of symmetry
    on_body: bool,
    /// the line's point in the plane of symmetry
    centre: Vec3,
}

/// A wing's root section on a body.
pub(super) struct Root {
    pub wing: usize,
    pub body: usize,
    pub left: bool,
    /// the outline on the body's skin; where a part of the section passes over or
    /// under the body, it is closed along the body's centre line
    curve: Vec<Vec3>,
    /// lines of the wing's mid surface on the body's skin
    mid: Vec<Vec<Vec3>>,
}

/// How a wing meets the body around its root.
pub(super) enum Meeting {
    /// the body's skin cuts the wing
    Cut(RootEnds),
    /// The wing swallows the end of a body thinner than itself: it goes on to the
    /// centre line, where these are its nodes (as in `RootEnds`).
    Swallowed([Vec<Vec3>; 3]),
    /// neither: the section and the body do not meet in one curve
    Unclear,
}

/// The inner end of a wing's grid on a body.
pub(super) struct RootEnds {
    /// new inner nodes of the lower side, mid surface and upper side, from the
    /// leading to the trailing edge
    pub nodes: [Vec<Vec3>; 3],
    /// triangles that fill the wing between a node on the body, the centre line
    /// and the next node, which passes the body: (upper side, nodes)
    pub fill: Vec<(bool, [Vec3; 3])>,
    /// where the mid surface goes through the skin at the centre line, and the
    /// node ahead of it
    pub through: Vec<(usize, Vec3)>,
    curve: Vec<Vec3>,
    mid: Vec<Vec<Vec3>>,
}

impl RootEnds {
    pub fn root(self, wing: usize, body: usize, left: bool) -> Root {
        Root { wing, body, left, curve: self.curve, mid: self.mid }
    }
}

/// Move the inner nodes of a wing, `inner` (lower side, mid surface, upper side),
/// along their spanwise lines to `outer` on to the body's facets.  Lines that
/// pass the body end at the centre line, if the wing reaches it (`to_centre`).
pub(super) fn root_ends(body: &[Panel], inner: [&[Vec3]; 3], outer: [&[Vec3]; 3], left: bool, to_centre: bool) -> Meeting {
    root_ends_of(body, inner, outer, left, to_centre).unwrap_or(Meeting::Unclear)
}

fn root_ends_of(body: &[Panel], inner: [&[Vec3]; 3], outer: [&[Vec3]; 3], left: bool, to_centre: bool) -> Option<Meeting> {
    let side = if left { -1.0 } else { 1.0 };
    let end = |a: Vec3, b: Vec3| -> Option<End> {
        let centre = if to_centre { on_centre(a, b)? } else { a };
        let on_skin = exit(body, a, b).filter(|&t| t < 0.95).map(|t| a.lerp(b, t)).filter(|p| !to_centre || p.y * side > 0.0);
        match on_skin {
            Some(at) => Some(End { at, on_body: true, centre }),
            None => to_centre.then_some(End { at: centre, on_body: false, centre }),
        }
    };
    let ends = |k: usize| inner[k].iter().zip(outer[k]).map(|(&a, &b)| end(a, b)).collect::<Option<Vec<_>>>();
    let (mut low, mid, mut up) = (ends(0)?, ends(1)?, ends(2)?);
    let n = mid.len() - 1;
    for l in [0, n] {
        // closed edges stay closed
        if (inner[0][l] - inner[2][l]).norm() < 1e-9 * (inner[1][n] - inner[1][0]).norm() {
            (low[l], up[l]) = (mid[l], mid[l]);
        }
    }
    let passes = |side: &[End]| side.iter().any(|e| !e.on_body);
    let chord = (mid[n].at - mid[0].at).norm();
    let width = low.iter().chain(&mid).chain(&up).filter(|e| e.on_body).map(|e| e.at.y.abs()).fold(0.0, f64::max);
    if passes(&low) && passes(&up) && width < 0.1 * chord {
        return Some(Meeting::Swallowed([&low, &mid, &up].map(|v| v.iter().map(|e| e.centre).collect())));
    }
    // where the wing's centre section goes through the skin between two lines
    let crossing = |a: &End, b: &End| {
        let (inside, outside) = if a.on_body { (a, b) } else { (b, a) };
        exit(body, inside.centre, outside.centre).filter(|t| (0.0..=1.0).contains(t)).map(|t| inside.centre.lerp(outside.centre, t))
    };
    // around the section: from the trailing edge below the wing and back above it
    let around: Vec<End> = low.iter().rev().chain(&up[..n]).copied().collect();
    let m = around.len();
    let (mut curve, mut fill) = (Vec::new(), Vec::new());
    let first = (0..m).find(|&i| around[i].on_body && !around[(i + m - 1) % m].on_body);
    let changes = (0..m).filter(|&i| around[i].on_body != around[(i + 1) % m].on_body).count();
    match (first, changes) {
        (None, _) if around[0].on_body => curve = around.iter().map(|e| e.at).collect(),
        (Some(i), 2) => {
            let run = (0..m).take_while(|k| around[(i + k) % m].on_body).count();
            let last = i + run - 1;
            for (a, b) in [(i, i + m - 1), (last, last + 1)] {
                let (a, b) = (a % m, b % m);
                let x = crossing(&around[a], &around[b])?;
                fill.push((a.max(b) > n || (a.max(b) == m - 1 && a.min(b) == 0), [around[a].at, x, around[b].at]));
            }
            curve.push(fill[0].1[1]);
            curve.extend((i..=last).map(|k| around[k % m].at));
            curve.push(fill[1].1[1]);
        }
        _ => return None,
    }
    let (mut lines, mut through) = (vec![Vec::new()], Vec::new());
    for l in 0..=n {
        if mid[l].on_body {
            lines.last_mut()?.push(mid[l].at);
        }
        if l < n && mid[l].on_body != mid[l + 1].on_body {
            let x = crossing(&mid[l], &mid[l + 1])?;
            lines.last_mut()?.push(x);
            through.push((l, x));
            if mid[l].on_body {
                lines.push(Vec::new());
            }
        }
    }
    let nodes = [&low, &mid, &up].map(|v| v.iter().map(|e| e.at).collect());
    Some(Meeting::Cut(RootEnds { nodes, fill, through, curve, mid: lines }))
}

/// The surface of a body around a root section, unrolled about the body's axis.
/// Coordinates are rounded, so that a plane's left and right side get the same mesh.
struct Unrolled<'a> {
    /// x and the body's centre (y, z) there
    axis: &'a [(f64, f64, f64)],
    side: f64,
    middle: f64,
    radius: f64,
}

impl Unrolled<'_> {
    fn polar(&self, p: Vec3) -> (f64, f64) {
        let i = self.axis.partition_point(|a| a.0 < p.x).clamp(1, self.axis.len() - 1);
        let (a, b) = (self.axis[i - 1], self.axis[i]);
        let t = ((p.x - a.0) / (b.0 - a.0)).clamp(0.0, 1.0);
        let (y, z) = (p.y - (a.1 + t * (b.1 - a.1)), p.z - (a.2 + t * (b.2 - a.2)));
        ((self.side * y).atan2(z), y.hypot(z))
    }

    fn at(&self, p: Vec3) -> [f64; 2] {
        use std::f64::consts::{PI, TAU};
        let angle = (self.polar(p).0 - self.middle + PI).rem_euclid(TAU) - PI;
        let step = 1e-9 * self.radius;
        [p.x, angle * self.radius].map(|v| (v / step).round() * step)
    }
}

type Mesh2 = ConstrainedDelaunayTriangulation<Point2<f64>>;

/// Make edges of `lines`.  None if two of them cross.
fn constrain(cdt: &mut Mesh2, lines: &[(FixedVertexHandle, FixedVertexHandle)]) -> Option<()> {
    for &(a, b) in lines {
        if a == b || !(cdt.exists_constraint(a, b) || cdt.can_add_constraint(a, b)) {
            return None;
        }
        cdt.add_constraint(a, b);
    }
    Some(())
}

fn cross(a: [f64; 2], b: [f64; 2], c: [f64; 2]) -> f64 {
    (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])
}

fn in_polygon(p: [f64; 2], polygon: &[[f64; 2]]) -> bool {
    let n = polygon.len();
    let crosses = |i: &usize| {
        let (a, b) = (polygon[*i], polygon[(i + 1) % n]);
        (a[1] > p[1]) != (b[1] > p[1]) && p[0] < a[0] + (p[1] - a[1]) / (b[1] - a[1]) * (b[0] - a[0])
    };
    (0..n).filter(crosses).count() % 2 == 1
}

/// Barycentric coordinates of `p` in `t`.
fn barycentric(t: &[[f64; 2]; 3], p: [f64; 2]) -> [f64; 3] {
    let area = cross(t[0], t[1], t[2]);
    [cross(p, t[1], t[2]) / area, cross(t[0], p, t[2]) / area, cross(t[0], t[1], p) / area]
}

fn segments_cross(a: [f64; 2], b: [f64; 2], c: [f64; 2], d: [f64; 2]) -> bool {
    (cross(a, b, c) > 0.0) != (cross(a, b, d) > 0.0) && (cross(c, d, a) > 0.0) != (cross(c, d, b) > 0.0)
}

fn overlap(t: &[[f64; 2]; 3], polygon: &[[f64; 2]]) -> bool {
    let n = polygon.len();
    t.iter().any(|&p| in_polygon(p, polygon))
        || polygon.iter().any(|&p| barycentric(t, p).iter().all(|&b| b >= 0.0))
        || (0..n).any(|i| (0..3).any(|k| segments_cross(polygon[i], polygon[(i + 1) % n], t[k], t[(k + 1) % 3])))
}

/// Number of each triangle's nodes, equal where nodes coincide.
fn weld(body: &[Panel]) -> Vec<[usize; 3]> {
    let reach = body.iter().flat_map(|p| p.nodes).fold(0.0f64, |m, v| m.max(v.norm()));
    let tol = 1e-8 * reach.max(1e-30);
    let mut cells: HashMap<[i64; 3], Vec<usize>> = HashMap::new();
    let mut nodes: Vec<Vec3> = Vec::new();
    let mut number = |v: Vec3| {
        let cell = [v.x, v.y, v.z].map(|c| (c / (4.0 * tol)).floor() as i64);
        for i in 0..27 {
            let near = [cell[0] + i % 3 - 1, cell[1] + i / 3 % 3 - 1, cell[2] + i / 9 - 1];
            if let Some(&n) = cells.get(&near).and_then(|c| c.iter().find(|&&n| (nodes[n] - v).norm() < tol)) {
                return n;
            }
        }
        nodes.push(v);
        cells.entry(cell).or_default().push(nodes.len() - 1);
        nodes.len() - 1
    };
    body.iter().map(|p| [number(p.nodes[0]), number(p.nodes[1]), number(p.nodes[2])]).collect()
}

/// Cut a root section into a body's triangles.  `axis` is the body's centre line.
/// Returns the body around the section, and the section's own triangles, which
/// close it.  None where the section cannot be unrolled on the body: it reaches
/// over the end of the body or into another section.
pub(super) fn join(body: &[Panel], root: &Root, axis: &[(f64, f64, f64)]) -> Option<(Vec<Panel>, Vec<Panel>)> {
    if axis.len() < 2 {
        return None;
    }
    let mut curve = root.curve.clone();
    curve.dedup_by(|a, b| (*a - *b).norm() < 1e-12);
    let mut map = Unrolled { axis, side: if root.left { -1.0 } else { 1.0 }, middle: 0.0, radius: 1.0 };
    let (sum, radius) = curve.iter().map(|&p| map.polar(p)).fold(((0.0, 0.0), 0.0), |((s, c), r), (a, d)| ((s + a.sin(), c + a.cos()), r + d));
    map.middle = sum.0.atan2(sum.1);
    map.radius = radius / curve.len() as f64;
    let polygon: Vec<[f64; 2]> = curve.iter().map(|&p| map.at(p)).collect();

    // unrolled triangles; None where the surface folds over or the unrolling is cut
    let flat: Vec<Option<[[f64; 2]; 3]>> = body
        .iter()
        .map(|p| {
            let t = [map.at(p.nodes[0]), map.at(p.nodes[1]), map.at(p.nodes[2])];
            let whole = (0..3).all(|k| (t[k][1] - t[(k + 1) % 3][1]).abs() < std::f64::consts::PI * map.radius);
            (whole && map.side * cross(t[0], t[1], t[2]) > 0.05 * p.area).then_some(t)
        })
        .collect();
    let own_side: Vec<bool> = body.iter().map(|p| map.polar(p.centre).0 > 0.0).collect();
    let mut cut: Vec<bool> = flat.iter().zip(&own_side).map(|(t, &own)| own && t.as_ref().is_some_and(|t| overlap(t, &polygon))).collect();
    if !cut.contains(&true) {
        return None;
    }
    // and their neighbours on this side of the body, so that the new triangles
    // are not squeezed between the section and an old edge
    let ids = weld(body);
    let touched: std::collections::HashSet<usize> = ids.iter().zip(&cut).filter(|(_, &c)| c).flat_map(|(t, _)| *t).collect();
    for i in 0..body.len() {
        cut[i] |= own_side[i] && flat[i].is_some() && ids[i].iter().any(|n| touched.contains(n));
    }
    let hole: Vec<usize> = (0..body.len()).filter(|&i| cut[i]).collect();
    let mut edges: HashMap<(usize, usize), (usize, usize)> = HashMap::new();
    for &i in &hole {
        for k in 0..3 {
            let (a, b) = (ids[i][k], ids[i][(k + 1) % 3]);
            edges.entry((a.min(b), a.max(b))).or_insert((0, 3 * i + k)).0 += 1;
        }
    }
    // edges of the gap, in an order that does not depend on that of the panels
    let mut rim: Vec<[(Vec3, [f64; 2]); 2]> = edges
        .values()
        .filter(|e| e.0 == 1)
        .map(|&(_, e)| {
            let (i, k) = (e / 3, e % 3);
            let t = flat[i].unwrap();
            let mut ends = [(body[i].nodes[k], t[k]), (body[i].nodes[(k + 1) % 3], t[(k + 1) % 3])];
            ends.sort_by(|a, b| a.1[0].total_cmp(&b.1[0]).then(a.1[1].total_cmp(&b.1[1])));
            ends
        })
        .collect();
    rim.sort_by(|a, b| (0..4).map(|k| a[k / 2].1[k % 2].total_cmp(&b[k / 2].1[k % 2])).find(|o| o.is_ne()).unwrap_or(std::cmp::Ordering::Equal));

    let mut cdt: Mesh2 = Mesh2::new();
    let mut place: HashMap<usize, Vec3> = HashMap::new();
    let mut insert = |cdt: &mut Mesh2, p: Vec3, q: [f64; 2]| {
        let v = cdt.insert(Point2::new(q[0], q[1])).ok()?;
        place.entry(v.index()).or_insert(p);
        Some(v)
    };
    let n = curve.len();
    let mut fixed = Vec::new();
    for i in 0..n {
        fixed.push((insert(&mut cdt, curve[i], polygon[i])?, insert(&mut cdt, curve[(i + 1) % n], polygon[(i + 1) % n])?));
    }
    for [a, b] in &rim {
        fixed.push((insert(&mut cdt, a.0, a.1)?, insert(&mut cdt, b.0, b.1)?));
    }
    constrain(&mut cdt, &fixed)?;
    // well-shaped triangles, no larger than the section's edges are long
    let edge = (0..n).map(|i| (curve[i] - curve[(i + 1) % n]).norm()).sum::<f64>() / n as f64;
    let size = 0.5 * edge * edge;
    cdt.refine(RefinementParameters::new().exclude_outer_faces(true).keep_constraint_edges().with_angle_limit(AngleLimit::from_deg(25.0)).with_max_allowed_area(size).with_max_additional_vertices(40 * n));

    // new nodes lie on the facets they replace
    let lift = |q: [f64; 2]| {
        let inside = |i: &usize| {
            let b = barycentric(flat[*i].as_ref().unwrap(), q);
            b[0].min(b[1]).min(b[2])
        };
        let &i = hole.iter().max_by(|a, b| inside(a).total_cmp(&inside(b)))?;
        let (b, v) = (barycentric(flat[i].as_ref().unwrap(), q), body[i].nodes);
        Some(v[0] * b[0] + v[1] * b[1] + v[2] * b[2])
    };
    let add = |out: &mut Vec<Panel>, [a, b, c]: [Vec3; 3]| {
        // counter-clockwise in (x, angle) is outwards on the right side
        let p = if root.left { Panel::tri(a, c, b, PanelKind::Fuse, usize::MAX, None) } else { Panel::tri(a, b, c, PanelKind::Fuse, usize::MAX, None) };
        if p.area > 1e-14 {
            out.push(p);
        }
    };
    let mut around: Vec<Panel> = body.iter().zip(&cut).filter(|(_, &c)| !c).map(|(p, _)| p.clone()).collect();
    let mut area = 0.0;
    for f in cdt.inner_faces() {
        let v = f.vertices();
        let q = v.map(|v| [v.position().x, v.position().y]);
        let c = [(q[0][0] + q[1][0] + q[2][0]) / 3.0, (q[0][1] + q[1][1] + q[2][1]) / 3.0];
        let in_gap = hole.iter().any(|&i| barycentric(flat[i].as_ref().unwrap(), c).iter().all(|&b| b >= -1e-9));
        if !in_gap || in_polygon(c, &polygon) {
            continue;
        }
        area += 0.5 * cross(q[0], q[1], q[2]).abs();
        let mut p = [Vec3::ZERO; 3];
        for k in 0..3 {
            p[k] = match place.get(&v[k].fix().index()) {
                Some(&p) => p,
                None => lift(q[k])?,
            };
        }
        add(&mut around, p);
    }
    // the gap is filled, once
    let gap: f64 = hole.iter().map(|&i| 0.5 * flat[i].map_or(0.0, |t| cross(t[0], t[1], t[2]).abs())).sum();
    let covered = 0.5 * (0..n).map(|i| cross([0.0; 2], polygon[i], polygon[(i + 1) % n])).sum::<f64>().abs();
    if (gap - covered - area).abs() > 1e-6 * gap {
        return None;
    }
    // the section, with edges along the wing's mid surface, where its circulation
    // crosses into the body
    let mut cdt = Mesh2::new();
    let mut nodes: HashMap<usize, Vec3> = HashMap::new();
    let mut number = |p: Vec3, q: [f64; 2]| {
        let v = cdt.insert(Point2::new(q[0], q[1])).ok()?;
        nodes.entry(v.index()).or_insert(p);
        Some(v)
    };
    let outline = curve.iter().zip(&polygon).map(|(&p, &q)| number(p, q)).collect::<Option<Vec<_>>>()?;
    let mid = root.mid.iter().map(|line| line.iter().map(|&p| number(p, map.at(p))).collect::<Option<Vec<_>>>()).collect::<Option<Vec<_>>>()?;
    let mut lines: Vec<_> = (0..n).map(|i| (outline[i], outline[(i + 1) % n])).collect();
    lines.extend(mid.iter().flat_map(|line| line.windows(2)).map(|w| (w[0], w[1])));
    constrain(&mut cdt, &lines)?;
    let mut section = Vec::new();
    for f in cdt.inner_faces() {
        let v = f.vertices();
        let q = v.map(|v| [v.position().x, v.position().y]);
        if in_polygon([(q[0][0] + q[1][0] + q[2][0]) / 3.0, (q[0][1] + q[1][1] + q[2][1]) / 3.0], &polygon) {
            add(&mut section, v.map(|v| nodes[&v.fix().index()]));
        }
    }
    for p in &mut section {
        p.covered = true;
    }
    Some((around, section))
}
