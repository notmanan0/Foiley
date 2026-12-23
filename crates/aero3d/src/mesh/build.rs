use super::bvh::{body_bbox, check_bodies, in_box, inside_body_cached, panel_tris, point_in_tris};
use super::joint;
use super::{FlapInfo, Mesh, MeshOptions, Panel, PanelKind, Strip, WingMesh};
use crate::foildb::{FoilDb, FoilShape};
use crate::geom::{Fuse, Plane};
use crate::PlaneError;
use foiley_core::interp::distribution;
use foiley_core::{Vec3, DEG};
use std::sync::Arc;

struct SurfGrid {
    /// chord fractions (LE = 0 .. TE = 1)
    xi: Vec<f64>,
    /// spanwise fractions 0..1 (side A -> side B)
    ts: Vec<f64>,
    /// [k][l] node grids
    mid: Vec<Vec<Vec3>>,
    low: Vec<Vec<Vec3>>,
    up: Vec<Vec<Vec3>>,
    flap_from: Option<usize>,
}

fn rotate_about(p: Vec3, a: Vec3, axis: Vec3, ang: f64) -> Vec3 {
    a + (p - a).rot_axis(axis, ang)
}

/// Where a wing leaves the body around its root.
struct RootTrim {
    body: usize,
    /// first surface of the wing that is meshed
    surface: usize,
    /// per chordwise node of that surface: the surface and span fraction at
    /// which the node's spanwise line leaves the body
    exits: Vec<(usize, f64)>,
}

/// Follow the wing's spanwise lines outwards from its root until all of them
/// have left the body, over as many surfaces as that takes: the surfaces before
/// that are inside the body.  None if the root is not inside a body.
/// `nodes(is)` are the chord fractions of surface `is`, `point(is, t, x)` the
/// camber surface.
fn trim_root(live: &[usize], nodes: impl Fn(usize) -> Vec<f64>, point: impl Fn(usize, f64, f64) -> Vec3, bodies: &[(crate::geom::FuseSectionCache, (Vec3, Vec3))]) -> Option<RootTrim> {
    // at most this fraction of a surface is cut off; past it the next one starts at the body
    const MAX: f64 = 0.9;
    let (&first, &last) = (live.first()?, live.last()?);
    for &is in live {
        let xi = nodes(is);
        // bounding-box prefilter, then the section test on the root nodes
        let (body, (cache, _)) = bodies.iter().enumerate().find(|(_, (cache, bb))| {
            xi.iter().any(|&x| {
                let p = point(first, 0.0, x);
                in_box(p, *bb) && inside_body_cached(cache, p)
            })
        })?;
        let inside = |s: usize, t: f64, x: f64| inside_body_cached(cache, point(s, t, x));
        let exit = |x: f64| -> (usize, f64) {
            for &s in live.iter().take_while(|&&s| s <= is) {
                if !inside(s, 0.0, x) {
                    return (s, 0.0);
                }
                let (mut lo, mut hi) = (0.0, MAX);
                if inside(s, MAX, x) {
                    if inside(s, 1.0, x) {
                        continue;
                    }
                    (lo, hi) = (MAX, 1.0);
                }
                for _ in 0..40 {
                    let m = 0.5 * (lo + hi);
                    if inside(s, m, x) {
                        lo = m;
                    } else {
                        hi = m;
                    }
                }
                return (s, hi);
            }
            (is, 1.0)
        };
        let mut exits: Vec<(usize, f64)> = xi.iter().map(|&x| exit(x)).collect();
        if is != last && exits.iter().any(|&(s, t)| s == is && t > MAX) {
            continue;
        }
        for e in &mut exits {
            if e.0 == is {
                e.1 = e.1.min(MAX);
            }
        }
        // only touching the body
        if is == first && exits.iter().all(|e| e.1 <= 1e-9) {
            return None;
        }
        return Some(RootTrim { body, surface: is, exits });
    }
    None
}

/// Panels of a whole body.
fn body_panels(f: &Fuse) -> Result<Vec<Panel>, PlaneError> {
    f.validate().map_err(PlaneError::Geometry)?;
    let mut out = Vec::new();
    match (f.grid(f.nx, f.nh, false), f.grid(f.nx, f.nh, true)) {
        (Some(gr), Some(gl)) => {
            for g in [&gr, &gl] {
                for i in 0..g.len() - 1 {
                    // section centre for the outward check
                    let c: Vec3 = (gr[i].iter().chain(gl[i].iter()).fold(Vec3::ZERO, |a, p| a + *p) + gr[i + 1].iter().chain(gl[i + 1].iter()).fold(Vec3::ZERO, |a, p| a + *p)) / (2.0 * (gr[i].len() + gl[i].len()) as f64);
                    for k in 0..g[i].len() - 1 {
                        let (p00, p01, p10, p11) = (g[i][k], g[i][k + 1], g[i + 1][k], g[i + 1][k + 1]);
                        let mut p = if (p00 - p01).norm() < 1e-12 {
                            Panel::tri(p00, p10, p11, PanelKind::Fuse, usize::MAX, None)
                        } else if (p10 - p11).norm() < 1e-12 {
                            Panel::tri(p00, p10, p01, PanelKind::Fuse, usize::MAX, None)
                        } else {
                            Panel::new([p00, p10, p11, p01], PanelKind::Fuse, usize::MAX, None)
                        };
                        if p.area < 1e-14 {
                            continue;
                        }
                        // A blunt cap lies in the section-centre plane.
                        // Orient it away from the interior of the body.
                        let outward = if (p00.x-p10.x).abs() < 1e-12 && p.normal.x.abs() > 0.999999 {
                            Vec3::X * (p.centre.x - 0.5 * (g[0][0].x + g.last().unwrap()[0].x))
                        } else {
                            p.centre - c
                        };
                        if p.normal.dot(outward) < 0.0 {
                            let [a, b, cc, d] = p.nodes;
                            p = if p.is_tri() { Panel::tri(a, cc, b, PanelKind::Fuse, usize::MAX, None) } else { Panel::new([d, cc, b, a], PanelKind::Fuse, usize::MAX, None) };
                        }
                        out.push(p);
                    }
                }
            }
        }
        _ => {
            for t in f.world_triangles(0, 0) {
                let p = Panel::tri(t[0], t[1], t[2], PanelKind::Fuse, usize::MAX, None);
                if p.area > 1e-14 {
                    out.push(p);
                }
            }
        }
    }
    Ok(out)
}

/// Move the inner nodes of a wing surface; the nodes outboard keep their
/// fractions `rs` of the spanwise lines.
fn move_root(g: &mut SurfGrid, rs: &[f64], left: bool, [low, mid, up]: &[Vec<Vec3>; 3]) {
    let outer = if left { 0 } else { rs.len() - 1 };
    for (grid, ends) in [(&mut g.low, low), (&mut g.mid, mid), (&mut g.up, up)] {
        let far = grid[outer].clone();
        for (row, &r) in grid.iter_mut().zip(rs) {
            for (l, p) in row.iter_mut().enumerate() {
                *p = ends[l].lerp(far[l], r);
            }
        }
    }
}

/// See [`Strip::bound`]: strip `k`'s circulation in proportion to the thickness
/// around the mid surface, so that none of it lies on the skin.
fn bound_lines(g: &SurfGrid, k: usize) -> Vec<(Vec3, Vec3, f64)> {
    let n = g.xi.len();
    let share = |l: usize| {
        let thickness = |k: usize| (g.up[k][l] - g.low[k][l]).norm();
        (thickness(k) + thickness(k + 1)) * (g.xi[(l + 1).min(n - 1)] - g.xi[l.saturating_sub(1)])
    };
    let mut lines: Vec<_> = (0..n).map(|l| (g.mid[k][l], g.mid[k + 1][l], if l == 0 || l == n - 1 { 0.0 } else { share(l) })).collect();
    let total: f64 = lines.iter().map(|l| l.2).sum();
    if total <= 0.0 {
        return vec![];
    }
    lines.iter_mut().for_each(|l| l.2 /= total);
    lines
}

/// Build the mesh of a plane.
pub fn build(plane: &Plane, db: &FoilDb, opt: &MeshOptions) -> Result<Mesh, PlaneError> {
    plane.validate().map_err(PlaneError::Geometry)?;
    let mut mesh = Mesh { panels: vec![], strips: vec![], wings: vec![], flaps: vec![], thick: opt.thick, n_wing_panels: 0, carry: vec![], through: vec![], loose_roots: vec![] };
    let shape = |name: &str| -> Result<Arc<FoilShape>, PlaneError> {
        match db.shape(name) {
            Some(s) => Ok(s),
            None if opt.allow_missing_foils => Ok(Arc::new(FoilShape::flat_plate())),
            None => Err(PlaneError::MissingFoil(name.to_string())),
        }
    };
    // bodies that trim wing roots (thick analysis meshes) and bodies that are meshed
    let trim_bodies: Vec<(crate::geom::FuseSectionCache, (Vec3, Vec3))> =
        if opt.thick && opt.include_fuse { plane.fuses.iter().map(|f| (f.section_cache(), body_bbox(f))).collect() } else { vec![] };
    let mesh_bodies: &[Fuse] = if opt.include_fuse && (opt.thick || opt.fuse_in_thin) { &plane.fuses } else { &[] };
    let mut bodies = mesh_bodies.iter().map(body_panels).collect::<Result<Vec<_>, _>>()?;
    // wing roots that meet their body edge to edge (triangle meshes)
    let mut roots: Vec<joint::Root> = Vec::new();
    // `(wing, body)` where the wing swallows the end of the body
    let mut swallowed: Vec<(usize, usize)> = Vec::new();
    if opt.triangulate {
        bodies = bodies.into_iter().map(|b| b.into_iter().flat_map(|p| split(p).into_iter().flatten()).collect()).collect();
    }

    for (iw, wing0) in plane.wings.iter().enumerate() {
        let mut wing = wing0.clone();
        if let Some(t) = opt.tilts.get(&iw) {
            wing.ry += t;
        }
        let first_strip = mesh.strips.len();
        let nsurf = wing.sections.len() - 1;
        let mut flap_counter = 0usize;
        // surface that starts on a body: [right, left] side
        let mut root_strips = [None; 2];
        for &left in wing.sides() {
            let frames = wing.frames(left);
            // surfaces with some span, and the foils at the sections they use
            let live: Vec<usize> = (0..nsurf).filter(|&is| (wing.sections[is + 1].y - wing.sections[is].y).abs() >= 1e-4).collect();
            let shapes: Vec<Arc<FoilShape>> = (0..=nsurf)
                .map(|i| shape(wing.foil(i, left)).or_else(|e| if live.iter().any(|&is| i == is || i == is + 1) { Err(e) } else { Ok(Arc::new(FoilShape::flat_plate())) }))
                .collect::<Result<_, _>>()?;
            // point of surface `is` at span fraction t and chord fraction x (which: 0 camber, 1 lower, 2 upper)
            let surface_point = |is: usize, t: f64, x: f64, which: u8| -> Vec3 {
                let e = |sh: &FoilShape| match which {
                    0 => sh.camber_at(x),
                    1 => sh.lower_at(x),
                    _ => sh.upper_at(x),
                };
                frames[is].point(x, e(&shapes[is])).lerp(frames[is + 1].point(x, e(&shapes[is + 1])), t)
            };
            // hinge (x/c, and its height at both sections), chordwise
            // distribution and first flap panel of a surface, which is split
            // at the hinge if both foils have one
            type Chordwise = (Option<(f64, f64, f64)>, Vec<f64>, Option<usize>);
            let chordwise = |is: usize| -> Chordwise {
                let s0 = &wing.sections[is];
                let hinge = match (shapes[is].hinge, shapes[is + 1].hinge) {
                    (Some(a), Some(b)) => Some((0.5 * (a.0 + b.0), a.1, b.1)),
                    _ => None,
                };
                let nx = s0.nx.max(1);
                match hinge {
                    Some((xh, _, _)) if nx >= 2 && xh > 0.02 && xh < 0.98 => {
                        let nf = (((1.0 - xh) * nx as f64).round() as usize).clamp(1, nx - 1);
                        let nl = nx - nf;
                        let mut v: Vec<f64> = distribution(s0.xdist, nl).into_iter().map(|t| t * xh).collect();
                        v.pop();
                        v.extend(distribution(s0.xdist, nf).into_iter().map(|t| xh + t * (1.0 - xh)));
                        (hinge, v, Some(nl))
                    }
                    _ => (hinge, distribution(s0.xdist, nx), None),
                }
            };
            let root = if wing.two_sided && !trim_bodies.is_empty() { trim_root(&live, |is| chordwise(is).1, |is, t, x| surface_point(is, t, x, 0), &trim_bodies) } else { None };
            let joined = opt.triangulate && root.is_some();
            let start = root.as_ref().map_or(live.first().copied().unwrap_or(0), |r| r.surface);
            if root.is_some() {
                root_strips[left as usize] = Some(start);
            }
            // axis (a point, a direction) and angle of the deflected flap of a surface
            let hinge_line = |is: usize, (xh, ya, yb): (f64, f64, f64)| {
                let at = |s: usize, y: f64| frames[s].point(xh, shapes[s].lower_at(xh) + y * (shapes[s].upper_at(xh) - shapes[s].lower_at(xh)));
                // hinge points ordered A (left) -> B (right)
                if left { (at(is + 1, yb), at(is, ya)) } else { (at(is, ya), at(is + 1, yb)) }
            };
            // surfaces from tip to root for the left side, root to tip for the right
            let order: Vec<usize> = if left { live.iter().rev().copied().collect() } else { live.clone() };
            // deflections, by surface: the flaps are numbered in this order
            let mut deflections = vec![None; nsurf];
            let mut index = flap_counter;
            for &is in &order {
                if chordwise(is).2.is_some() {
                    deflections[is] = opt.elevator.filter(|&(wing, _)| wing == iw).map(|(_, deg)| deg).or_else(|| opt.flaps.get(&(iw, index)).copied());
                    index += 1;
                }
            }
            for &is in &order {
                let s0 = &wing.sections[is];
                let s1 = &wing.sections[is + 1];
                let (hinge, xi, flap_from) = chordwise(is);
                if is < start {
                    // inside the body; its flap keeps its number
                    flap_counter += flap_from.is_some() as usize;
                    continue;
                }
                let (fa_name, fb_name) = (wing.foil(is, left).to_string(), wing.foil(is + 1, left).to_string());
                let point = |t: f64, x: f64, which: u8| surface_point(is, t, x, which);
                // wing root trimmed on the surface of the body it intersects, node by node
                let trim = root.as_ref().filter(|r| r.surface == is);
                let troot: Vec<f64> = match trim {
                    Some(r) => r.exits.iter().map(|&(s, t)| if s == is { t } else { 0.0 }).collect(),
                    None => vec![0.0; xi.len()],
                };
                let t_in = troot.iter().sum::<f64>() / troot.len().max(1) as f64;
                let rs: Vec<f64> = distribution(s0.ydist, s0.ny.max(1));
                // orientation: side A = left in plane axes
                let rs_or: Vec<f64> = if left { rs.iter().rev().cloned().collect() } else { rs.clone() };
                let ts: Vec<f64> = rs_or.iter().map(|r| t_in + r * (1.0 - t_in)).collect();
                let grid_of = |which: u8| -> Vec<Vec<Vec3>> {
                    let node = |r: f64, l: usize, x: f64| match trim.map(|t| t.exits[l]) {
                        // left the body in an earlier surface: straight on from there
                        Some((s, t)) if s != is => surface_point(s, t, x, which).lerp(point(1.0, x, which), r),
                        _ => point(troot[l] + r * (1.0 - troot[l]), x, which),
                    };
                    rs_or.iter().map(|&r| xi.iter().enumerate().map(|(l, &x)| node(r, l, x)).collect()).collect()
                };
                let mut g = SurfGrid { mid: grid_of(0), low: grid_of(1), up: grid_of(2), xi: xi.clone(), ts: ts.clone(), flap_from };
                // close the trailing edge
                let nl = g.xi.len() - 1;
                for k in 0..g.ts.len() {
                    let te = (g.low[k][nl] + g.up[k][nl]) * 0.5;
                    g.low[k][nl] = te;
                    g.up[k][nl] = te;
                }
                let strip_normal = |mid: &[Vec<Vec3>], k: usize| (mid[k + 1][nl] - mid[k][0]).cross(mid[k + 1][0] - mid[k][nl]).normalized();
                let chord_normals: Vec<Vec3> = (0..g.ts.len() - 1).map(|k| strip_normal(&g.mid, k)).collect();
                // flap
                let mut flap_id = None;
                let mut strip_flap = 0.0;
                let mut normal_turn: Option<(Vec3, f64)> = None;
                if let (Some(h), Some(_)) = (hinge, flap_from) {
                    let xh = h.0;
                    let (h_a, h_b) = hinge_line(is, h);
                    let id = mesh.flaps.len();
                    let idx = flap_counter;
                    flap_counter += 1;
                    let side = if left { "left" } else { "right" };
                    mesh.flaps.push(FlapInfo { wing: iw, index: idx, name: format!("{} flap {} ({side})", wing.name, idx + 1), hinge_a: h_a, hinge_b: h_b, left, surf: is, xhinge: xh });
                    flap_id = Some(id);
                    if let Some(d) = deflections[is] {
                        strip_flap = d;
                        if d.abs() > 1e-9 && opt.flap_normals && !opt.thick {
                            // vortex-lattice model: the sheet stays where it is and
                            // the flap panels' normals turn (see MeshOptions::flap_normals)
                            normal_turn = Some(((h_b - h_a).normalized(), d * DEG));
                        } else if d.abs() > 1e-9 {
                            let axis = (h_b - h_a).normalized();
                            let ang = d * DEG;
                            let ff = g.flap_from.unwrap();
                            // The flap next to it, where the hinge line bends: at the
                            // same angle the two would part or overlap at the section
                            // between them, so both end half way.
                            let beside = |k: usize| {
                                let at_inner = (k == 0) != left;
                                let live_at = live.iter().position(|&s| s == is)?;
                                let next = if (1..g.ts.len() - 1).contains(&k) {
                                    None
                                } else if at_inner {
                                    live_at.checked_sub(1).map(|i| live[i])
                                } else {
                                    live.get(live_at + 1).copied()
                                }?;
                                let (h, _, flap) = chordwise(next);
                                let same = flap.is_some() && deflections[next].is_some_and(|e| (e - d).abs() < 1e-9) && h.is_some_and(|h| (h.0 - xh).abs() < 1e-9);
                                same.then(|| hinge_line(next, h.unwrap()))
                            };
                            let beside: Vec<_> = (0..g.ts.len()).map(beside).collect();
                            for (k, beside) in beside.into_iter().enumerate() {
                                for l in ff + 1..g.xi.len() {
                                    for grid in [&mut g.mid, &mut g.low, &mut g.up] {
                                        let p = grid[k][l];
                                        grid[k][l] = rotate_about(p, h_a, axis, ang);
                                        if let Some((a, b)) = beside {
                                            grid[k][l] = grid[k][l].lerp(rotate_about(p, a, (b - a).normalized(), ang), 0.5);
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
                // the inner end: on a body, or closed along the centre line
                let (inner, outer) = if left { (g.ts.len() - 1, 0) } else { (0, g.ts.len() - 1) };
                let to_centre = wing.two_sided && Some(&is) == live.first() && s0.y.abs() < 1e-9;
                let mut fill = Vec::new();
                if let (Some(r), true) = (trim, opt.triangulate) {
                    let row = |k: usize| [&g.low[k][..], &g.mid[k][..], &g.up[k][..]];
                    match joint::root_ends(&bodies[r.body], row(inner), row(outer), left, to_centre) {
                        joint::Meeting::Cut(mut ends) => {
                            move_root(&mut g, &rs_or, left, &ends.nodes);
                            fill = std::mem::take(&mut ends.fill);
                            if left {
                                mesh.through.extend(ends.through.iter().map(|&(l, p)| (mesh.carry.len(), l, p)));
                            }
                            roots.push(ends.root(iw, r.body, left));
                        }
                        joint::Meeting::Swallowed(ends) => {
                            move_root(&mut g, &rs_or, left, &ends);
                            root_strips[left as usize] = None;
                            swallowed.push((iw, r.body));
                        }
                        joint::Meeting::Unclear => mesh.loose_roots.push((iw, r.body)),
                    }
                } else if to_centre && strip_flap != 0.0 && normal_turn.is_none() {
                    // a flap on a hinge with sweep or dihedral moves away from the centre line
                    let ends = [&g.low, &g.mid, &g.up].map(|grid| grid[inner].iter().zip(&grid[outer]).map(|(&a, &b)| joint::on_centre(a, b).unwrap_or(a)).collect());
                    move_root(&mut g, &rs_or, left, &ends);
                }
                let flap_from = g.flap_from;
                let is_flap = move |l: usize| flap_from.map(|f| l >= f).unwrap_or(false);
                // strips
                for (k, &chord_normal) in chord_normals.iter().enumerate() {
                    let (t0, t1) = (g.ts[k], g.ts[k + 1]);
                    let tm = 0.5 * (t0 + t1);
                    let lam = |a: Vec3, b: Vec3| a.lerp(b, 0.5);
                    let le = lam(g.mid[k][0], g.mid[k + 1][0]);
                    let te_a = g.mid[k][nl];
                    let te_b = g.mid[k + 1][nl];
                    let te = lam(te_a, te_b);
                    let chord = (te - le).norm();
                    let width = {
                        let d = g.mid[k + 1][0] - g.mid[k][0];
                        // width perpendicular to the chord
                        let cx = (te - le).normalized();
                        (d - cx * d.dot(cx)).norm()
                    };
                    let span_dev = s0.y + tm * (s1.y - s0.y);
                    let twist = s0.twist + tm * (s1.twist - s0.twist) + wing.ry;
                    let strip_id = mesh.strips.len();
                    let mut st = Strip {
                        wing: iw,
                        left,
                        surf: is,
                        tau: tm,
                        foil_a: fa_name.clone(),
                        foil_b: fb_name.clone(),
                        chord,
                        area: chord * width,
                        width,
                        c4: le.lerp(te, 0.25),
                        le,
                        le_a: g.mid[k][0],
                        le_b: g.mid[k + 1][0],
                        te_a,
                        te_b,
                        normal: strip_normal(&g.mid, k),
                        chord_normal,
                        span_pos: if left { -span_dev } else { span_dev },
                        twist,
                        panels: vec![],
                        te_low: 0,
                        te_up: 0,
                        te_low2: None,
                        te_up2: None,
                        flap_deg: strip_flap,
                        bound: if joined { bound_lines(&g, k) } else { vec![] },
                    };
                    let push = |mesh: &mut Mesh, nodes: [Vec3; 4], kind: PanelKind, lead: bool, trail: bool, flap: bool| -> usize {
                        let mut p = Panel::new(nodes, kind, iw, Some(strip_id));
                        p.leading = lead;
                        p.trailing = trail;
                        if flap {
                            p.flap = flap_id;
                            if let Some((axis, ang)) = normal_turn {
                                p.normal = p.normal.rot_axis(axis, ang);
                                p.l = p.m.cross(p.normal);
                            }
                        }
                        mesh.panels.push(p);
                        mesh.panels.len() - 1
                    };
                    if !opt.thick {
                        for l in 0..nl {
                            let nodes = [g.mid[k][l], g.mid[k][l + 1], g.mid[k + 1][l + 1], g.mid[k + 1][l]];
                            let id = push(&mut mesh, nodes, PanelKind::Mid, l == 0, l == nl - 1, is_flap(l));
                            if opt.flap_normals {
                                // Flow along the surface at the control point: the mean line's
                                // slope there differs from the panel's mean slope.
                                let (x0, x1) = (g.xi[l], g.xi[l + 1]);
                                let turn = |s: &FoilShape| {
                                    let slope = |a: f64, b: f64| ((s.camber_at(b) - s.camber_at(a)) / (b - a)).atan();
                                    let (x, h) = (x0 + 0.75 * (x1 - x0), 0.1 * (x1 - x0));
                                    slope(x - h, x + h) - slope(x0, x1)
                                };
                                let turn = (1.0 - tm) * turn(&shapes[is]) + tm * turn(&shapes[is + 1]);
                                if turn != 0.0 {
                                    let p = &mut mesh.panels[id];
                                    p.normal = p.normal.rot_axis(p.m, -turn);
                                    p.l = p.m.cross(p.normal);
                                }
                            }
                            st.panels.push(id);
                        }
                    } else {
                        // lower surface TE -> LE (A/B swapped so the normal points down/out)
                        for l in (0..nl).rev() {
                            let nodes = [g.low[k + 1][l], g.low[k + 1][l + 1], g.low[k][l + 1], g.low[k][l]];
                            let id = push(&mut mesh, nodes, PanelKind::Bot, l == 0, l == nl - 1, is_flap(l));
                            st.panels.push(id);
                        }
                        for l in 0..nl {
                            let nodes = [g.up[k][l], g.up[k][l + 1], g.up[k + 1][l + 1], g.up[k + 1][l]];
                            let id = push(&mut mesh, nodes, PanelKind::Top, l == 0, l == nl - 1, is_flap(l));
                            st.panels.push(id);
                        }
                    }
                    let inner_strip = k == if left { chord_normals.len() - 1 } else { 0 };
                    for &(upper, [a, b, c]) in fill.iter().filter(|_| inner_strip) {
                        let kind = if upper { PanelKind::Top } else { PanelKind::Bot };
                        let mut p = Panel::tri(a, b, c, kind, iw, Some(strip_id));
                        if p.normal.dot(st.normal) * if upper { 1.0 } else { -1.0 } < 0.0 {
                            p = Panel::tri(a, c, b, kind, iw, Some(strip_id));
                        }
                        if p.area > 1e-14 {
                            mesh.panels.push(p);
                        }
                    }
                    st.te_low = st.panels.first().copied().unwrap_or(0);
                    st.te_up = st.panels.last().copied().unwrap_or(0);
                    mesh.strips.push(st);
                }
                // closing patches for thick meshes: tips and open roots
                if opt.thick {
                    let is_tip = live.last() == Some(&is);
                    let is_root = is == start && (!wing.two_sided || s0.y > 1e-6);
                    let root_open_to_fuse = trim.is_some();
                    let mut caps: Vec<usize> = Vec::new();
                    // grid column index of the outer / inner side
                    let (outer, inner) = if left { (0, g.ts.len() - 1) } else { (g.ts.len() - 1, 0) };
                    if is_tip {
                        caps.push(outer);
                    }
                    if is_root && !root_open_to_fuse {
                        caps.push(inner);
                    }
                    for c in caps {
                        let out_dir = {
                            let other = if c == 0 { 1 } else { c - 1 };
                            (g.mid[c][0] - g.mid[other][0]).normalized()
                        };
                        for l in 0..nl {
                            let mut nodes = [g.low[c][l], g.low[c][l + 1], g.up[c][l + 1], g.up[c][l]];
                            let mut p = Panel::new(nodes, PanelKind::Tip, iw, None);
                            if p.area < 1e-14 {
                                continue;
                            }
                            if p.normal.dot(out_dir) < 0.0 {
                                nodes = [g.up[c][l], g.up[c][l + 1], g.low[c][l + 1], g.low[c][l]];
                                p = Panel::new(nodes, PanelKind::Tip, iw, None);
                            }
                            p.flap = if is_flap(l) { flap_id } else { None };
                            mesh.panels.push(p);
                        }
                    }
                }
            }
        }
        if let [Some(right), Some(left)] = root_strips {
            // left side strips run tip -> root, right side root -> tip
            let ls = (first_strip..mesh.strips.len()).rfind(|&i| mesh.strips[i].left && mesh.strips[i].surf == left);
            let rs = (first_strip..mesh.strips.len()).find(|&i| !mesh.strips[i].left && mesh.strips[i].surf == right);
            if let (Some(l), Some(r)) = (ls, rs) {
                mesh.carry.push((l, r));
            }
        }
        mesh.wings.push(WingMesh { name: wing.name.clone(), kind: wing.kind, strips: first_strip..mesh.strips.len(), component: 0 });
    }
    mesh.join_wings();
    mesh.n_wing_panels = mesh.panels.len();

    let mut sections = Vec::new();
    for r in &roots {
        let f = &plane.fuses[r.body];
        let axis: Vec<(f64, f64, f64)> = f.axis_stations(60).iter().map(|(p, _)| (p.x, p.y, p.z)).collect();
        if let Some((body, section)) = joint::join(&bodies[r.body], r, &axis) {
            bodies[r.body] = body;
            sections.push((r.body, section));
        } else {
            mesh.loose_roots.push((r.wing, r.body));
        }
    }
    for (w, wing) in mesh.wings.iter().enumerate() {
        let lines = |i: usize| mesh.strips[i].bound.len();
        if mesh.loose_roots.iter().chain(&swallowed).any(|r| r.0 == w) || mesh.carry.iter().any(|&(l, r)| wing.strips.contains(&l) && lines(l) != lines(r)) {
            mesh.strips[wing.strips.clone()].iter_mut().for_each(|s| s.bound.clear());
        }
    }
    mesh.loose_roots.dedup();
    swallowed.dedup();
    for (w, b) in swallowed {
        let wing: Vec<Panel> = mesh.panels.iter().filter(|p| p.wing == w).cloned().collect();
        let (tris, reach) = (panel_tris(&wing), 4.0 * wing.iter().chain(&bodies[b]).map(|p| p.centre.norm()).fold(0.0, f64::max));
        bodies[b].retain(|p| !point_in_tris(p.centre, &tris, reach));
    }
    for (b, s) in sections {
        bodies[b].extend(s);
    }
    // fuselages: every body, panels tagged with its index
    let mut body_ranges: Vec<std::ops::Range<usize>> = Vec::with_capacity(bodies.len());
    for (ib, body) in bodies.into_iter().enumerate() {
        let start = mesh.panels.len();
        mesh.panels.extend(body.into_iter().map(|p| Panel { body_id: Some(ib), ..p }));
        body_ranges.push(start..mesh.panels.len());
    }
    if opt.thick && body_ranges.len() >= 2 {
        check_bodies(&mesh.panels, &body_ranges, mesh_bodies)?;
    }

    if opt.triangulate {
        triangulate(&mut mesh);
    }

    if mesh.panels.iter().any(|p| !p.area.is_finite() || !p.centre.is_finite()) {
        return Err(PlaneError::Geometry("mesh contains degenerate panels".into()));
    }
    Ok(mesh)
}

/// Split a quadrilateral into two triangles, the one with the trailing-edge
/// segment first.  Slivers are left out.
fn split(p: Panel) -> [Option<Panel>; 2] {
    if p.is_tri() {
        return [Some(p), None];
    }
    // mirror-symmetric split (left/right and upper/lower): the diagonal
    // goes through the node with the smallest |y| (ties: smallest x, then z)
    let tol = 1e-9 * p.size.max(1e-12);
    let key = |v: Vec3| ((v.y.abs() / tol).round() as i64, (v.x / tol).round() as i64, (v.z / tol).round() as i64);
    let i0 = (0..4).min_by_key(|&i| key(p.nodes[i])).unwrap();
    let n = |k: usize| p.nodes[(i0 + k) % 4];
    let ta = Panel::tri(n(0), n(1), n(2), p.kind, p.wing, p.strip);
    let tb = Panel::tri(n(0), n(2), n(3), p.kind, p.wing, p.strip);
    // the trailing-edge segment joins nodes 1 and 2 of the quad
    let has_te = |k0: usize, k1: usize, k2: usize| [k0, k1, k2].iter().filter(|&&k| (i0 + k) % 4 == 1 || (i0 + k) % 4 == 2).count() == 2;
    let (mut t1, mut t2) = if has_te(0, 1, 2) { (ta, tb) } else { (tb, ta) };
    for t in [&mut t1, &mut t2] {
        t.flap = p.flap;
        t.leading = p.leading;
        t.body_id = p.body_id;
    }
    t1.trailing = p.trailing;
    [t1, t2].map(|t| (t.area > 1e-14).then_some(t))
}

/// Split every quadrilateral into triangles.
fn triangulate(mesh: &mut Mesh) {
    let old = std::mem::take(&mut mesh.panels);
    let mut map: Vec<(usize, Option<usize>)> = Vec::with_capacity(old.len());
    for p in old {
        let first = mesh.panels.len();
        mesh.panels.extend(split(p).into_iter().flatten());
        map.push((first, (mesh.panels.len() == first + 2).then_some(first + 1)));
    }
    for s in &mut mesh.strips {
        let mut np = Vec::with_capacity(s.panels.len() * 2);
        for &q in &s.panels {
            np.push(map[q].0);
            if let Some(b) = map[q].1 {
                np.push(b);
            }
        }
        s.te_low2 = map[s.te_low].1;
        s.te_up2 = map[s.te_up].1;
        s.te_low = map[s.te_low].0;
        s.te_up = map[s.te_up].0;
        s.panels = np;
    }
    mesh.n_wing_panels = mesh.panels.iter().filter(|p| p.kind != PanelKind::Fuse).count();
}

