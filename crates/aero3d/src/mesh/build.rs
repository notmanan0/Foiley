use super::bvh::{body_bbox, check_bodies, in_box, inside_body_cached};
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

/// Build the mesh of a plane.
pub fn build(plane: &Plane, db: &FoilDb, opt: &MeshOptions) -> Result<Mesh, PlaneError> {
    plane.validate().map_err(PlaneError::Geometry)?;
    let mut mesh = Mesh { panels: vec![], strips: vec![], wings: vec![], flaps: vec![], thick: opt.thick, neighbours: vec![], n_wing_panels: 0, carry: vec![] };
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

    for (iw, wing0) in plane.wings.iter().enumerate() {
        let mut wing = wing0.clone();
        if let Some(t) = opt.tilts.get(&iw) {
            wing.ry += t;
        }
        let first_strip = mesh.strips.len();
        let nsurf = wing.sections.len() - 1;
        let sides: Vec<bool> = if wing.two_sided { vec![true, false] } else { vec![false] };
        let mut flap_counter = 0usize;
        let mut root_trimmed = false;
        for &left in &sides {
            let frames = wing.frames(left);
            // surfaces from tip to root for the left side, root to tip for the right
            let order: Vec<usize> = if left { (0..nsurf).rev().collect() } else { (0..nsurf).collect() };
            for &is in &order {
                let s0 = &wing.sections[is];
                let s1 = &wing.sections[is + 1];
                if (s1.y - s0.y).abs() < 1e-4 {
                    continue;
                }
                let (fa_name, fb_name) = (wing.foil(is, left).to_string(), wing.foil(is + 1, left).to_string());
                let (sha, shb) = (shape(&fa_name)?, shape(&fb_name)?);
                let (fi, fo) = (&frames[is], &frames[is + 1]);
                // chordwise distribution, split at the hinge if both foils have one
                let hinge = match (sha.hinge, shb.hinge) {
                    (Some(a), Some(b)) => Some((0.5 * (a.0 + b.0), a.1, b.1)),
                    _ => None,
                };
                let nx = s0.nx.max(1);
                let (xi, flap_from) = match hinge {
                    Some((xh, _, _)) if nx >= 2 && xh > 0.02 && xh < 0.98 => {
                        let nf = (((1.0 - xh) * nx as f64).round() as usize).clamp(1, nx - 1);
                        let nl = nx - nf;
                        let mut v: Vec<f64> = distribution(s0.xdist, nl).into_iter().map(|t| t * xh).collect();
                        v.pop();
                        v.extend(distribution(s0.xdist, nf).into_iter().map(|t| xh + t * (1.0 - xh)));
                        (v, Some(nl))
                    }
                    _ => (distribution(s0.xdist, nx), None),
                };
                let point = |t: f64, x: f64, which: u8| -> Vec3 {
                    let ea = match which {
                        0 => sha.camber_at(x),
                        1 => sha.lower_at(x),
                        _ => sha.upper_at(x),
                    };
                    let eb = match which {
                        0 => shb.camber_at(x),
                        1 => shb.lower_at(x),
                        _ => shb.upper_at(x),
                    };
                    fi.point(x, ea).lerp(fo.point(x, eb), t)
                };
                // wing root trimmed on the surface of the body it intersects, node by node
                let mut troot = vec![0.0; xi.len()];
                let root_body = if wing.two_sided && is == 0 {
                    // bounding-box prefilter, then the section test on the root nodes
                    trim_bodies
                        .iter()
                        .find(|(cache, bb)| {
                            xi.iter().any(|&x| {
                                let p = point(0.0, x, 0);
                                in_box(p, *bb) && inside_body_cached(cache, p)
                            })
                        })
                        .map(|(cache, _)| cache)
                } else {
                    None
                };
                if let Some(cache) = root_body {
                    let inside = |p: Vec3| inside_body_cached(cache, p);
                    for (l, &x) in xi.iter().enumerate() {
                        if !inside(point(0.0, x, 0)) {
                            continue;
                        }
                        let (mut lo, mut hi) = (0.0, 0.9);
                        if inside(point(hi, x, 0)) {
                            troot[l] = hi;
                            continue;
                        }
                        for _ in 0..40 {
                            let m = 0.5 * (lo + hi);
                            if inside(point(m, x, 0)) {
                                lo = m;
                            } else {
                                hi = m;
                            }
                        }
                        troot[l] = hi;
                    }
                }
                let t_in = troot.iter().sum::<f64>() / troot.len().max(1) as f64;
                if t_in > 1e-9 {
                    root_trimmed = true;
                }
                let rs: Vec<f64> = distribution(s0.ydist, s0.ny.max(1));
                // orientation: side A = left in plane axes
                let rs_or: Vec<f64> = if left { rs.iter().rev().cloned().collect() } else { rs.clone() };
                let ts: Vec<f64> = rs_or.iter().map(|r| t_in + r * (1.0 - t_in)).collect();
                let grid_of = |which: u8| -> Vec<Vec<Vec3>> { rs_or.iter().map(|&r| xi.iter().enumerate().map(|(l, &x)| point(troot[l] + r * (1.0 - troot[l]), x, which)).collect()).collect() };
                let mut g = SurfGrid { mid: grid_of(0), low: grid_of(1), up: grid_of(2), xi: xi.clone(), ts: ts.clone(), flap_from };
                // close the trailing edge
                let nl = g.xi.len() - 1;
                for k in 0..g.ts.len() {
                    let te = (g.low[k][nl] + g.up[k][nl]) * 0.5;
                    g.low[k][nl] = te;
                    g.up[k][nl] = te;
                }
                // flap
                let mut flap_id = None;
                let mut strip_flap = 0.0;
                let mut normal_turn: Option<(Vec3, f64)> = None;
                if let (Some((xh, ya, yb)), Some(_)) = (hinge, flap_from) {
                    let ha = fi.point(xh, sha.lower_at(xh) + ya * (sha.upper_at(xh) - sha.lower_at(xh)));
                    let hb = fo.point(xh, shb.lower_at(xh) + yb * (shb.upper_at(xh) - shb.lower_at(xh)));
                    // hinge points ordered A (left) -> B (right)
                    let (h_a, h_b) = if left { (hb, ha) } else { (ha, hb) };
                    let id = mesh.flaps.len();
                    let idx = flap_counter;
                    flap_counter += 1;
                    let side = if left { "left" } else { "right" };
                    mesh.flaps.push(FlapInfo { wing: iw, index: idx, name: format!("{} flap {} ({side})", wing.name, idx + 1), hinge_a: h_a, hinge_b: h_b, left, surf: is, xhinge: xh });
                    flap_id = Some(id);
                    let deflection = opt.elevator.filter(|&(wing, _)| wing == iw).map(|(_, deg)| deg).or_else(|| opt.flaps.get(&(iw, idx)).copied());
                    if let Some(d) = deflection {
                        strip_flap = d;
                        if d.abs() > 1e-9 && opt.flap_normals && !opt.thick {
                            // vortex-lattice model: the sheet stays where it is and
                            // the flap panels' normals turn (see MeshOptions::flap_normals)
                            normal_turn = Some(((h_b - h_a).normalized(), d * DEG));
                        } else if d.abs() > 1e-9 {
                            let axis = (h_b - h_a).normalized();
                            let ang = d * DEG;
                            let ff = g.flap_from.unwrap();
                            for k in 0..g.ts.len() {
                                let hk = h_a.lerp(h_b, if left { 1.0 - g.ts[k] } else { g.ts[k] });
                                let _ = hk;
                                for l in ff + 1..g.xi.len() {
                                    g.mid[k][l] = rotate_about(g.mid[k][l], h_a, axis, ang);
                                    g.low[k][l] = rotate_about(g.low[k][l], h_a, axis, ang);
                                    g.up[k][l] = rotate_about(g.up[k][l], h_a, axis, ang);
                                }
                            }
                        }
                    }
                }
                let flap_from = g.flap_from;
                let is_flap = move |l: usize| flap_from.map(|f| l >= f).unwrap_or(false);
                // strips
                let ny = g.ts.len() - 1;
                for k in 0..ny {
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
                    let nrm = (g.mid[k + 1][nl] - g.mid[k][0]).cross(g.mid[k + 1][0] - g.mid[k][nl]).normalized();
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
                        te_a,
                        te_b,
                        normal: nrm,
                        span_pos: if left { -span_dev } else { span_dev },
                        twist,
                        panels: vec![],
                        te_low: 0,
                        te_up: 0,
                        te_low2: None,
                        te_up2: None,
                        flap_deg: strip_flap,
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
                    st.te_low = st.panels.first().copied().unwrap_or(0);
                    st.te_up = st.panels.last().copied().unwrap_or(0);
                    mesh.strips.push(st);
                }
                // closing patches for thick meshes: tips and open roots
                if opt.thick {
                    let is_tip = is == nsurf - 1;
                    let is_root = is == 0 && (!wing.two_sided || t_in > 0.0 || s0.y > 1e-6);
                    let root_open_to_fuse = t_in > 1e-9;
                    let mut caps: Vec<usize> = Vec::new();
                    // grid column index of the outer / inner side
                    let (outer, inner) = if left { (0, g.ts.len() - 1) } else { (g.ts.len() - 1, 0) };
                    if is_tip {
                        caps.push(outer);
                    }
                    if is_root && !root_open_to_fuse && (wing.close_inner || !wing.two_sided || s0.y > 1e-6) {
                        caps.push(inner);
                    }
                    for c in caps {
                        let ref_n = mesh.strips.last().map(|s| s.normal).unwrap_or(Vec3::Z);
                        let out_dir = {
                            let other = if c == 0 { 1 } else { c - 1 };
                            (g.mid[c][0] - g.mid[other][0]).normalized()
                        };
                        let _ = ref_n;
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
        if root_trimmed && wing.two_sided {
            // left side strips run tip -> root, right side root -> tip
            let ls = (first_strip..mesh.strips.len()).rfind(|&i| mesh.strips[i].left && mesh.strips[i].surf == 0);
            let rs = (first_strip..mesh.strips.len()).find(|&i| !mesh.strips[i].left && mesh.strips[i].surf == 0);
            if let (Some(l), Some(r)) = (ls, rs) {
                mesh.carry.push((l, r));
            }
        }
        mesh.wings.push(WingMesh { name: wing.name.clone(), kind: wing.kind, strips: first_strip..mesh.strips.len() });
    }
    mesh.n_wing_panels = mesh.panels.len();

    // fuselages: every body, panels tagged with its index
    let mut body_ranges: Vec<std::ops::Range<usize>> = Vec::with_capacity(mesh_bodies.len());
    for (ib, f) in mesh_bodies.iter().enumerate() {
        let body_start = mesh.panels.len();
        f.validate().map_err(PlaneError::Geometry)?;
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
                            mesh.panels.push(p);
                        }
                    }
                }
            }
            _ => {
                for t in f.world_triangles(0, 0) {
                    let p = Panel::tri(t[0], t[1], t[2], PanelKind::Fuse, usize::MAX, None);
                    if p.area > 1e-14 {
                        mesh.panels.push(p);
                    }
                }
            }
        }
        for p in &mut mesh.panels[body_start..] {
            p.body_id = Some(ib);
        }
        body_ranges.push(body_start..mesh.panels.len());
    }
    if opt.thick && body_ranges.len() >= 2 {
        check_bodies(&mesh.panels, &body_ranges, mesh_bodies)?;
    }

    if opt.triangulate {
        triangulate(&mut mesh);
    }

    // neighbours: panels sharing an edge (not across the trailing edge)
    let n = mesh.panels.len();
    let mut nb: Vec<Vec<usize>> = vec![Vec::new(); n];
    {
        use std::collections::HashMap;
        let size = mesh.panels.iter().map(|p| p.size).fold(0.0, f64::max).max(1e-9);
        let tol = 1e-7 * size;
        let key = |p: Vec3| ((p.x / tol).round() as i64, (p.y / tol).round() as i64, (p.z / tol).round() as i64);
        type Key = (i64, i64, i64);
        let mut edges: HashMap<(Key, Key), Vec<usize>> = HashMap::new();
        for (i, p) in mesh.panels.iter().enumerate() {
            for k in 0..4 {
                let (a, b) = (key(p.nodes[k]), key(p.nodes[(k + 1) % 4]));
                if a == b {
                    continue;
                }
                let e = if a < b { (a, b) } else { (b, a) };
                edges.entry(e).or_default().push(i);
            }
        }
        for list in edges.values() {
            for &i in list {
                for &j in list {
                    if i == j || nb[i].contains(&j) {
                        continue;
                    }
                    let (pi, pj) = (&mesh.panels[i], &mesh.panels[j]);
                    let across_te = pi.trailing && pj.trailing && pi.strip == pj.strip && pi.kind != pj.kind && matches!(pi.kind, PanelKind::Top | PanelKind::Bot) && matches!(pj.kind, PanelKind::Top | PanelKind::Bot);
                    if !across_te {
                        nb[i].push(j);
                    }
                }
            }
        }
    }
    // sorted, so that results do not depend on the HashMap's iteration order
    for list in &mut nb {
        list.sort_unstable();
    }
    mesh.neighbours = nb;
    if mesh.panels.iter().any(|p| !p.area.is_finite() || !p.centre.is_finite()) {
        return Err(PlaneError::Geometry("mesh contains degenerate panels".into()));
    }
    Ok(mesh)
}

/// Split every quadrilateral into two triangles (LA,TA,TB) + (LA,TB,LB);
/// the first one keeps the trailing-edge segment.
fn triangulate(mesh: &mut Mesh) {
    let old = std::mem::take(&mut mesh.panels);
    let mut map: Vec<(usize, Option<usize>)> = Vec::with_capacity(old.len());
    for p in old {
        if p.is_tri() {
            map.push((mesh.panels.len(), None));
            mesh.panels.push(p);
            continue;
        }
        // mirror-symmetric split (left/right and upper/lower): the diagonal
        // goes through the node with the smallest |y| (ties: smallest x, then z)
        let tol = 1e-9 * p.size.max(1e-12);
        let key = |v: Vec3| ((v.y.abs() / tol).round() as i64, (v.x / tol).round() as i64, (v.z / tol).round() as i64);
        let i0 = (0..4).min_by_key(|&i| key(p.nodes[i])).unwrap();
        let n = |k: usize| p.nodes[(i0 + k) % 4];
        let ta = Panel::tri(n(0), n(1), n(2), p.kind, p.wing, p.strip);
        let tb = Panel::tri(n(0), n(2), n(3), p.kind, p.wing, p.strip);
        // the first triangle keeps the trailing-edge segment (nodes 1-2 of the quad)
        let has_te = |k0: usize, k1: usize, k2: usize| [k0, k1, k2].iter().filter(|&&k| (i0 + k) % 4 == 1 || (i0 + k) % 4 == 2).count() == 2;
        let (mut t1, mut t2) = if has_te(0, 1, 2) { (ta, tb) } else { (tb, ta) };
        for t in [&mut t1, &mut t2] {
            t.flap = p.flap;
            t.leading = p.leading;
            t.body_id = p.body_id;
        }
        t1.trailing = p.trailing;
        let i1 = mesh.panels.len();
        let ok1 = t1.area > 1e-14;
        let ok2 = t2.area > 1e-14;
        if ok1 {
            mesh.panels.push(t1);
        }
        let i2 = mesh.panels.len();
        if ok2 {
            mesh.panels.push(t2);
        }
        map.push((if ok1 { i1 } else { i2 }, if ok1 && ok2 { Some(i2) } else { None }));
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

