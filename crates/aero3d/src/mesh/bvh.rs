use super::Panel;
use crate::geom::Fuse;
use crate::PlaneError;
use foiley_core::Vec3;

/// Is `p` inside the cross section of a cached body at the plane x of `p`?
pub(super) fn inside_body_cached(cache: &crate::geom::FuseSectionCache, p: Vec3) -> bool {
    match cache.section_at(p.x) {
        Some(s) if s.half_width > 0.0 && s.half_height > 0.0 => ((p.y - s.y) / s.half_width).powi(2) + ((p.z - s.z) / s.half_height).powi(2) < 1.0,
        _ => false,
    }
}

/// Conservative bounding box of a body (sampled surface, inflated by 10% of
/// its diagonal so that the spline / NURBS surface between samples is inside).
pub(super) fn body_bbox(f: &Fuse) -> (Vec3, Vec3) {
    let (lo, hi) = pts_bbox(f.world_triangles(f.nx.max(2), f.nh.max(2)).iter().flatten());
    let pad = 0.1 * (hi - lo).norm() + 1e-9;
    (lo - Vec3::new(pad, pad, pad), hi + Vec3::new(pad, pad, pad))
}

/// Wings with whole strips inside a body: `(wing, body)`.  A thick mesh cuts a
/// wing at a body only at the root of a two-sided wing.
pub(super) fn wings_in_bodies(strips: &[super::Strip], bodies: &[Fuse]) -> Vec<(usize, usize)> {
    let mut out = Vec::new();
    for (ib, body) in bodies.iter().enumerate() {
        let (cache, bb) = (body.section_cache(), body_bbox(body));
        out.extend(strips.iter().filter(|s| in_box(s.c4, bb) && inside_body_cached(&cache, s.c4)).map(|s| (s.wing, ib)));
    }
    out.sort_unstable();
    out.dedup();
    out
}

fn pts_bbox<'a>(pts: impl Iterator<Item = &'a Vec3>) -> (Vec3, Vec3) {
    let mut lo = Vec3::new(f64::MAX, f64::MAX, f64::MAX);
    let mut hi = Vec3::new(f64::MIN, f64::MIN, f64::MIN);
    for p in pts {
        lo = Vec3::new(lo.x.min(p.x), lo.y.min(p.y), lo.z.min(p.z));
        hi = Vec3::new(hi.x.max(p.x), hi.y.max(p.y), hi.z.max(p.z));
    }
    (lo, hi)
}

pub(super) fn in_box(p: Vec3, (lo, hi): (Vec3, Vec3)) -> bool {
    p.x >= lo.x && p.x <= hi.x && p.y >= lo.y && p.y <= hi.y && p.z >= lo.z && p.z <= hi.z
}

fn boxes_overlap(a: (Vec3, Vec3), b: (Vec3, Vec3)) -> bool {
    a.0.x <= b.1.x && b.0.x <= a.1.x && a.0.y <= b.1.y && b.0.y <= a.1.y && a.0.z <= b.1.z && b.0.z <= a.1.z
}

/// Triangles of a panel range (quads split along LA-TB).
pub(super) fn panel_tris(panels: &[Panel]) -> Vec<[Vec3; 3]> {
    let mut v = Vec::with_capacity(2 * panels.len());
    for p in panels {
        let [a, b, c, d] = p.nodes;
        v.push([a, b, c]);
        if !p.is_tri() {
            v.push([a, c, d]);
        }
    }
    v
}

/// Axis-aligned bounding-volume hierarchy over triangles.
struct Bvh {
    tris: Vec<[Vec3; 3]>,
    /// (box, first, count): count 0 = inner node with children `first` and
    /// `first + 1`, otherwise a leaf holding `tris[first..first + count]`
    nodes: Vec<((Vec3, Vec3), usize, usize)>,
}

impl Bvh {
    fn new(mut tris: Vec<[Vec3; 3]>) -> Bvh {
        let mut nodes = Vec::with_capacity(tris.len() / 2 + 1);
        nodes.push(((Vec3::ZERO, Vec3::ZERO), 0, 0));
        let n = tris.len();
        Self::build(&mut tris, &mut nodes, 0, 0, n);
        Bvh { tris, nodes }
    }

    fn build(tris: &mut [[Vec3; 3]], nodes: &mut Vec<((Vec3, Vec3), usize, usize)>, node: usize, start: usize, end: usize) {
        let bb = pts_bbox(tris[start..end].iter().flatten());
        if end - start <= 8 {
            nodes[node] = (bb, start, end - start);
            return;
        }
        let ext = bb.1 - bb.0;
        let axis = if ext.x >= ext.y && ext.x >= ext.z {
            0
        } else if ext.y >= ext.z {
            1
        } else {
            2
        };
        let key = |t: &[Vec3; 3]| {
            let c = t[0] + t[1] + t[2];
            [c.x, c.y, c.z][axis]
        };
        let mid = (start + end) / 2;
        tris[start..end].select_nth_unstable_by(mid - start, |a, b| key(a).total_cmp(&key(b)));
        let left = nodes.len();
        nodes.push(((Vec3::ZERO, Vec3::ZERO), 0, 0));
        nodes.push(((Vec3::ZERO, Vec3::ZERO), 0, 0));
        nodes[node] = (bb, left, 0);
        Self::build(tris, nodes, left, start, mid);
        Self::build(tris, nodes, left + 1, mid, end);
    }

    /// Does any triangle of the tree intersect `t` (box `tb`)?
    fn intersects(&self, t: &[Vec3; 3], tb: (Vec3, Vec3), stack: &mut Vec<usize>) -> bool {
        stack.clear();
        stack.push(0);
        while let Some(i) = stack.pop() {
            let (bb, first, count) = self.nodes[i];
            if !boxes_overlap(bb, tb) {
                continue;
            }
            if count == 0 {
                stack.push(first);
                stack.push(first + 1);
            } else if self.tris[first..first + count].iter().any(|u| tris_intersect(t, u)) {
                return true;
            }
        }
        false
    }
}

/// Segment p-q against triangle t (Moller-Trumbore); parallel segments do not hit.
fn segment_hits(p: Vec3, q: Vec3, t: &[Vec3; 3]) -> bool {
    let d = q - p;
    let (e1, e2) = (t[1] - t[0], t[2] - t[0]);
    let h = d.cross(e2);
    let det = e1.dot(h);
    if det.abs() <= 1e-14 * e1.norm() * e2.norm() * d.norm() {
        return false;
    }
    let s = p - t[0];
    let u = s.dot(h) / det;
    if !(0.0..=1.0).contains(&u) {
        return false;
    }
    let qv = s.cross(e1);
    let v = d.dot(qv) / det;
    if v < 0.0 || u + v > 1.0 {
        return false;
    }
    let tt = e2.dot(qv) / det;
    (0.0..=1.0).contains(&tt)
}

/// Two triangles intersect when an edge of one crosses the other (coplanar contact is ignored).
fn tris_intersect(a: &[Vec3; 3], b: &[Vec3; 3]) -> bool {
    (0..3).any(|k| segment_hits(a[k], a[(k + 1) % 3], b) || segment_hits(b[k], b[(k + 1) % 3], a))
}

/// Ray-parity test of a point against a (nearly) closed triangulated body.
pub(super) fn point_in_tris(p: Vec3, tris: &[[Vec3; 3]], reach: f64) -> bool {
    // an oblique direction that does not run along mesh lines or out of an open nose / tail
    let dir = Vec3::new(0.2113, 0.9318, 0.2951).normalized();
    let q = p + dir * reach;
    tris.iter().filter(|t| segment_hits(p, q, t)).count() % 2 == 1
}

/// Body-body proximity and intersection check.  Bodies whose boxes overlap
/// are tested triangle against triangle through a BVH, and for containment
/// by ray parity.  Interpenetrating bodies are an error naming both.
pub(super) fn check_bodies(panels: &[Panel], ranges: &[std::ops::Range<usize>], bodies: &[Fuse]) -> Result<(), PlaneError> {
    let tris: Vec<Vec<[Vec3; 3]>> = ranges.iter().map(|r| panel_tris(&panels[r.clone()])).collect();
    let boxes: Vec<(Vec3, Vec3)> = tris.iter().map(|t| pts_bbox(t.iter().flatten())).collect();
    let label = |i: usize| format!("'{}' (body {})", bodies[i].name, i + 1);
    let mut stack = Vec::new();
    for j in 1..tris.len() {
        let mut tree: Option<Bvh> = None;
        for i in 0..j {
            if tris[i].is_empty() || tris[j].is_empty() || !boxes_overlap(boxes[i], boxes[j]) {
                continue;
            }
            let tree = tree.get_or_insert_with(|| Bvh::new(tris[j].clone()));
            for t in &tris[i] {
                let tb = pts_bbox(t.iter());
                if boxes_overlap(tb, boxes[j]) && tree.intersects(t, tb, &mut stack) {
                    let c = (t[0] + t[1] + t[2]) / 3.0;
                    return Err(PlaneError::Geometry(format!(
                        "bodies {} and {} interpenetrate: their surfaces intersect near ({:.4}, {:.4}, {:.4}) m; move or resize one of them",
                        label(i),
                        label(j),
                        c.x,
                        c.y,
                        c.z
                    )));
                }
            }
            let reach = 2.0 * ((boxes[i].1 - boxes[i].0).norm() + (boxes[j].1 - boxes[j].0).norm());
            for (inner, outer) in [(i, j), (j, i)] {
                let (bi, bo) = (boxes[inner], boxes[outer]);
                let nested = in_box(bi.0, bo) && in_box(bi.1, bo);
                if nested && point_in_tris(tris[inner][0][0], &tris[outer], reach) {
                    return Err(PlaneError::Geometry(format!("body {} lies inside body {}: bodies must not overlap", label(inner), label(outer))));
                }
            }
        }
    }
    Ok(())
}

