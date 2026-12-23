//! Geometry and topology construction from STEP entities: curves,
//! surfaces, p-curves, and the vertex/edge/face builder.

use super::parse::{StepFile, Val};
use super::surfaces::{Curve, Frame, Surface};
use super::trim::*;
use super::NurbsSurface;
use foiley_core::Vec3;
use std::collections::HashMap;

pub(crate) struct Builder<'a> {
    pub(crate) f: &'a StepFile,
    pub(crate) m: Model,
    pub(crate) vmap: HashMap<u64, u32>,
    pub(crate) emap: HashMap<u64, Result<usize, String>>,
    pub(crate) smap: HashMap<u64, Result<Surface, String>>,
    /// vertices (by rounded position) and edges (by ends) of POLY_LOOPs
    pub(crate) poly_vertices: HashMap<[i64; 3], u32>,
    pub(crate) poly_edges: HashMap<[u32; 2], usize>,
}

/// The entity kind that makes `id` unsupported, for the notes.
pub(crate) fn kind_of(f: &StepFile, id: u64) -> String {
    let k = f.kind(id);
    if k.is_empty() {
        format!("missing entity #{id}")
    } else {
        k.to_string()
    }
}

/// Build a curve from a STEP curve entity (`length`: apply the length unit;
/// false for parameter-space curves).
pub(crate) fn build_curve(f: &StepFile, id: u64, length: bool) -> Result<Curve, String> {
    let e = f.get(id).ok_or_else(|| format!("missing entity #{id}"))?;
    let s = if length { f.scale_of(id) } else { 1.0 };
    let pt = |r: Option<&Val>| -> Option<Vec3> { r.and_then(|v| v.rf()).and_then(|r| if length { f.point(r) } else { f.point_raw(r) }) };
    let frame = |r: Option<&Val>| -> Option<Frame> { f.axis2_scaled(r?.rf()?, s) };
    let bad = || kind_of(f, id);
    if let Some(a) = e.part("LINE") {
        let p = pt(a.get(1)).ok_or_else(bad)?;
        let d = a.get(2).and_then(|v| v.rf()).and_then(|r| f.vector(r, length)).ok_or_else(bad)?;
        return Ok(Curve::Line { p, d });
    }
    if let Some(a) = e.part("CIRCLE") {
        let fr = frame(a.get(1)).ok_or_else(bad)?;
        let r = a.get(2).and_then(|v| v.num()).ok_or_else(bad)? * s;
        return Ok(Curve::Circle { f: fr, r });
    }
    if let Some(a) = e.part("ELLIPSE") {
        let fr = frame(a.get(1)).ok_or_else(bad)?;
        let r1 = a.get(2).and_then(|v| v.num()).ok_or_else(bad)? * s;
        let r2 = a.get(3).and_then(|v| v.num()).ok_or_else(bad)? * s;
        return Ok(Curve::Ellipse { f: fr, a: r1, b: r2 });
    }
    if let Some(a) = e.part("POLYLINE") {
        let pts: Option<Vec<Vec3>> = a.get(1).and_then(|v| v.list()).map(|l| l.iter().map(|v| pt(Some(v))).collect()).ok_or_else(bad)?;
        let pts = pts.ok_or_else(bad)?;
        if pts.len() < 2 {
            return Err(bad());
        }
        return Ok(Curve::Polyline(pts));
    }
    if let Some(a) = e.part("B_SPLINE_CURVE_WITH_KNOTS") {
        return bspline_curve(f, id, a, length).ok_or_else(bad);
    }
    if let Some(a) = e.part("TRIMMED_CURVE") {
        return build_curve(f, a.get(1).and_then(|v| v.rf()).ok_or_else(bad)?, length);
    }
    if let Some(a) = e.part("SURFACE_CURVE").or(e.part("SEAM_CURVE")).or(e.part("INTERSECTION_CURVE")) {
        return build_curve(f, a.get(1).and_then(|v| v.rf()).ok_or_else(bad)?, length);
    }
    Err(bad())
}

/// Knots repeated by their multiplicities; `None` for more than `most`.
fn expand_knots(m: &[Val], k: &[Val], most: usize) -> Option<Vec<f64>> {
    let mut out = Vec::new();
    for (mm, kk) in m.iter().zip(k) {
        let n = mm.num()? as usize;
        if n > most - out.len() {
            return None;
        }
        out.resize(out.len() + n, kk.num()?);
    }
    Some(out)
}

/// B_SPLINE_CURVE_WITH_KNOTS, simple or complex (rational) instance.
pub(crate) fn bspline_curve(f: &StepFile, id: u64, a: &[Val], length: bool) -> Option<Curve> {
    let e = f.get(id)?;
    // simple form: name, degree, ctrl, form, closed, self_int, mults, knots, spec
    // complex form: B_SPLINE_CURVE(degree, ctrl, form, closed, si) + B_SPLINE_CURVE_WITH_KNOTS(mults, knots, spec)
    let (deg, ctrl, mk) = if let Some(b) = e.part("B_SPLINE_CURVE") { (b.first()?.num()?, b.get(1)?, a) } else { (a.get(1)?.num()?, a.get(2)?, &a[6.min(a.len())..]) };
    let pts: Option<Vec<Vec3>> = ctrl.list()?.iter().map(|v| v.rf().and_then(|r| if length { f.point(r) } else { f.point_raw(r) })).collect();
    let pts = pts?;
    let (m, k) = (mk.first()?.list()?, mk.get(1)?.list()?);
    let p = deg as usize;
    let knots = expand_knots(m, k, pts.len() + super::MAX_DEGREE + 1)?;
    if pts.len() < 2 || knots.len() != pts.len() + p + 1 || p > super::MAX_DEGREE {
        return None;
    }
    let w = match e.part("RATIONAL_B_SPLINE_CURVE") {
        Some(r) => r.first()?.list()?.iter().map(|x| x.num().unwrap_or(1.0)).collect(),
        None => vec![1.0; pts.len()],
    };
    if w.len() != pts.len() {
        return None;
    }
    Some(Curve::BSpline(super::NurbsCurve { p, knots, ctrl: pts, w }))
}

/// Parameter-space curves of an edge geometry: (basis surface, 2D curve).
pub(crate) fn pcurves_of(f: &StepFile, geom: u64) -> Vec<(u64, Curve)> {
    let Some(e) = f.get(geom) else { return vec![] };
    let Some(a) = e.part("SURFACE_CURVE").or(e.part("SEAM_CURVE")).or(e.part("INTERSECTION_CURVE")) else { return vec![] };
    let mut out = Vec::new();
    for r in a.get(2).map(|v| v.refs()).unwrap_or_default() {
        let Some(pc) = f.part(r, "PCURVE") else { continue };
        let (Some(surf), Some(rep)) = (pc.get(1).and_then(|v| v.rf()), pc.get(2).and_then(|v| v.rf())) else { continue };
        let Some(items) = f.part(rep, "DEFINITIONAL_REPRESENTATION").and_then(|d| d.get(1)).map(|v| v.refs()) else { continue };
        if let Some(c) = items.first().and_then(|&c| build_curve(f, c, false).ok()) {
            out.push((surf, c));
        }
    }
    out
}

/// Build a surface from a STEP surface entity.
pub(crate) fn build_surface(f: &StepFile, id: u64) -> Result<Surface, String> {
    let e = f.get(id).ok_or_else(|| format!("missing entity #{id}"))?;
    let s = f.scale_of(id);
    let bad = || kind_of(f, id);
    let frame = |v: Option<&Val>| v.and_then(|v| v.rf()).and_then(|r| f.axis2(r));
    let num = |v: Option<&Val>| v.and_then(|v| v.num());
    if let Some(a) = e.part("PLANE") {
        return Ok(Surface::Plane(frame(a.get(1)).ok_or_else(bad)?));
    }
    if let Some(a) = e.part("CYLINDRICAL_SURFACE") {
        return Ok(Surface::Cylinder { f: frame(a.get(1)).ok_or_else(bad)?, r: num(a.get(2)).ok_or_else(bad)? * s });
    }
    if let Some(a) = e.part("CONICAL_SURFACE") {
        let ang = num(a.get(3)).ok_or_else(bad)? * f.angle_of(id);
        return Ok(Surface::Cone { f: frame(a.get(1)).ok_or_else(bad)?, r: num(a.get(2)).ok_or_else(bad)? * s, tan_a: ang.tan() });
    }
    if let Some(a) = e.part("SPHERICAL_SURFACE") {
        return Ok(Surface::Sphere { f: frame(a.get(1)).ok_or_else(bad)?, r: num(a.get(2)).ok_or_else(bad)? * s });
    }
    if let Some(a) = e.part("TOROIDAL_SURFACE").or(e.part("DEGENERATE_TOROIDAL_SURFACE")) {
        return Ok(Surface::Torus { f: frame(a.get(1)).ok_or_else(bad)?, big: num(a.get(2)).ok_or_else(bad)? * s, small: num(a.get(3)).ok_or_else(bad)? * s });
    }
    if let Some(a) = e.part("SURFACE_OF_REVOLUTION") {
        let c = build_curve(f, a.get(1).and_then(|v| v.rf()).ok_or_else(bad)?, true)?;
        let (o, ax) = a.get(2).and_then(|v| v.rf()).and_then(|r| f.axis1(r)).ok_or_else(bad)?;
        return Ok(Surface::Revolution { curve: Box::new(c), o, a: ax });
    }
    if let Some(a) = e.part("SURFACE_OF_LINEAR_EXTRUSION") {
        let c = build_curve(f, a.get(1).and_then(|v| v.rf()).ok_or_else(bad)?, true)?;
        let d = a.get(2).and_then(|v| v.rf()).and_then(|r| f.vector(r, true)).ok_or_else(bad)?;
        return Ok(Surface::Extrusion { curve: Box::new(c), d });
    }
    if e.has("B_SPLINE_SURFACE_WITH_KNOTS") {
        return bspline_surface(f, id).map(Surface::bspline).map_err(|_| bad());
    }
    Err(bad())
}

/// B_SPLINE_SURFACE_WITH_KNOTS, simple or complex (rational) instance.
pub(crate) fn bspline_surface(f: &StepFile, id: u64) -> Result<NurbsSurface, String> {
    let e = f.get(id).ok_or("missing")?;
    let a = e.part("B_SPLINE_SURFACE_WITH_KNOTS").ok_or("not a B-spline surface")?;
    // simple form: name, pu, pv, ctrl, form, uc, vc, si, umult, vmult, uknots, vknots, spec
    // complex form: B_SPLINE_SURFACE(pu, pv, ctrl, ...) + B_SPLINE_SURFACE_WITH_KNOTS(umult, vmult, uknots, vknots, spec)
    let (pu, pv, net, mults) = if let Some(b) = e.part("B_SPLINE_SURFACE") {
        (b.first().and_then(|v| v.num()), b.get(1).and_then(|v| v.num()), b.get(2), &a[..])
    } else {
        (a.get(1).and_then(|v| v.num()), a.get(2).and_then(|v| v.num()), a.get(3), &a[8.min(a.len())..])
    };
    let (Some(pu), Some(pv), Some(net)) = (pu, pv, net) else { return Err("bad B-spline surface".into()) };
    let rows = net.list().ok_or("bad control net")?;
    let ctrl: Option<Vec<Vec<Vec3>>> = rows.iter().map(|r| r.list().and_then(|c| c.iter().map(|p| p.rf().and_then(|r| f.point(r))).collect())).collect();
    let ctrl = ctrl.ok_or("bad control net")?;
    let nu = ctrl.len();
    let nv = ctrl.first().map(|r| r.len()).unwrap_or(0);
    let expand = |m: Option<&Val>, k: Option<&Val>, n: usize| expand_knots(m?.list()?, k?.list()?, n + super::MAX_DEGREE + 1);
    let (Some(ku), Some(kv)) = (expand(mults.first(), mults.get(2), nu), expand(mults.get(1), mults.get(3), nv)) else { return Err("bad knots".into()) };
    if pu as usize > super::MAX_DEGREE || pv as usize > super::MAX_DEGREE || nu < 2 || nv < 2 || ctrl.iter().any(|r| r.len() != nv) || ku.len() != nu + pu as usize + 1 || kv.len() != nv + pv as usize + 1 {
        return Err("inconsistent knot vectors".into());
    }
    let w = match e.part("RATIONAL_B_SPLINE_SURFACE") {
        Some(r) => r.first().and_then(|l| l.list()).map(|rows| rows.iter().map(|row| row.list().map(|c| c.iter().map(|x| x.num().unwrap_or(1.0)).collect()).unwrap_or_default()).collect()).unwrap_or_else(|| vec![vec![1.0; nv]; nu]),
        None => vec![vec![1.0; nv]; nu],
    };
    Ok(NurbsSurface { pu: pu as usize, pv: pv as usize, ku, kv, ctrl, w })
}

/// Plane of a FACE without a surface, which is bounded by POLY_LOOPs.
fn polygon_plane(f: &StepFile, face: &[Val]) -> Option<Surface> {
    let bounds = face.get(1)?.refs();
    let outer = bounds.iter().copied().find(|&b| f.kind(b) == "FACE_OUTER_BOUND").or(bounds.first().copied())?;
    let args = f.part(outer, "FACE_OUTER_BOUND").or(f.part(outer, "FACE_BOUND"))?;
    let pts: Option<Vec<Vec3>> = f.part(args.get(1)?.rf()?, "POLY_LOOP")?.get(1)?.refs().into_iter().map(|p| f.point(p)).collect();
    let pts = pts?;
    let o = *pts.first()?;
    let sum = pts.windows(2).fold(Vec3::ZERO, |n, w| n + (w[0] - o).cross(w[1] - o));
    let normal = if args.get(2).and_then(|v| v.boolean()).unwrap_or(true) { sum } else { sum * -1.0 };
    (normal.norm() > 0.0).then(|| Surface::Plane(Frame::new(o, normal, None)))
}

impl<'a> Builder<'a> {
    pub(crate) fn vertex(&mut self, vp: u64) -> Option<u32> {
        if let Some(&i) = self.vmap.get(&vp) {
            return Some(i);
        }
        let p = self.f.part(vp, "VERTEX_POINT")?.get(1)?.rf().and_then(|r| self.f.point(r))?;
        let i = self.push_vertex(p);
        self.vmap.insert(vp, i);
        Some(i)
    }
    pub(crate) fn push_vertex(&mut self, p: Vec3) -> u32 {
        self.m.vertices.push(p);
        (self.m.vertices.len() - 1) as u32
    }

    /// EDGE_CURVE -> edge index (sampled), or the unsupported kind.
    pub(crate) fn edge(&mut self, id: u64) -> Result<usize, String> {
        if let Some(r) = self.emap.get(&id) {
            return r.clone();
        }
        let r = self.make_edge(id);
        self.emap.insert(id, r.clone());
        r
    }
    pub(crate) fn make_edge(&mut self, id: u64) -> Result<usize, String> {
        let f = self.f;
        let a = f.part(id, "EDGE_CURVE").ok_or_else(|| kind_of(f, id))?;
        let v0 = a.get(1).and_then(|v| v.rf()).and_then(|r| self.vertex(r)).ok_or("VERTEX_POINT")?;
        let v1 = a.get(2).and_then(|v| v.rf()).and_then(|r| self.vertex(r)).ok_or("VERTEX_POINT")?;
        let geom = a.get(3).and_then(|v| v.rf()).ok_or("EDGE_CURVE")?;
        let same = a.get(4).and_then(|v| v.boolean()).unwrap_or(true);
        let curve = build_curve(f, geom, true)?;
        let pcurves = pcurves_of(f, geom);
        let (p0, p1) = (self.m.vertices[v0 as usize], self.m.vertices[v1 as usize]);
        let closed = v0 == v1 || (p1 - p0).norm() <= 1e-9 * self.m.diag;
        let mut t0 = curve.param_of(p0);
        let mut t1 = curve.param_of(p1);
        if let Some(per) = curve.period() {
            if closed {
                t1 = if same { t0 + per } else { t0 - per };
            } else if same {
                let d = (t1 - t0).rem_euclid(per);
                t1 = t0 + if d <= 1e-12 { per } else { d };
            } else {
                let d = (t0 - t1).rem_euclid(per);
                t1 = t0 - if d <= 1e-12 { per } else { d };
            }
        } else if let Some((ra, rb)) = curve.closed_range() {
            // both ends are the same point: which one is meant follows from
            // the direction; an edge may also run across them
            let (whole, eps) = (rb - ra, 1e-9 * (rb - ra));
            let at_end = |t: f64| t - ra <= eps || rb - t <= eps;
            let (first, last) = if same { (ra, rb) } else { (rb, ra) };
            if at_end(t0) {
                t0 = first;
            }
            if at_end(t1) {
                t1 = last;
            }
            if closed {
                t1 = if same { t0 + whole } else { t0 - whole };
            } else if same && t1 < t0 {
                t1 += whole;
            } else if !same && t1 > t0 {
                t1 -= whole;
            }
        } else if closed {
            if let Some((ra, rb)) = curve.range() {
                (t0, t1) = if same { (ra, rb) } else { (rb, ra) };
            }
        }
        let n0 = if closed { 4.max(curve.pieces()) } else { curve.pieces() };
        let c = &curve;
        let ts = if closed && curve.period().is_none() && curve.range().is_none() {
            vec![t0, t1] // degenerate (zero-length) edge
        } else {
            sample_curve(&|t| c.eval_around(t), t0, t1, n0, &self.m.tol)
        };
        let mut samples = Vec::with_capacity(ts.len());
        let last = ts.len() - 1;
        for (k, &t) in ts.iter().enumerate() {
            let vid = if k == 0 {
                v0
            } else if k == last {
                v1
            } else {
                let p = curve.eval_around(t);
                self.push_vertex(p)
            };
            samples.push((t, vid));
        }
        self.m.edges.push(Edge { step_id: id, curve, v: [v0, v1], samples, pcurves });
        Ok(self.m.edges.len() - 1)
    }

    pub(crate) fn surface(&mut self, id: u64) -> Result<Surface, String> {
        if let Some(s) = self.smap.get(&id) {
            return s.clone();
        }
        let s = build_surface(self.f, id);
        self.smap.insert(id, s.clone());
        s
    }

    pub(crate) fn skip(&mut self, what: String, face: u64) -> Result<(), String> {
        if self.m.notes.len() < 200 {
            self.m.notes.push(format!("face #{face}: {what} is not supported; face skipped"));
        }
        *self.m.unsupported.entry(what).or_default() += 1;
        Ok(())
    }

    pub(crate) fn face(&mut self, id: u64, shell: usize) -> Result<(), String> {
        let f = self.f;
        let (a, sid, same_sense, surface);
        if let Some(args) = f.part(id, "ADVANCED_FACE").or(f.part(id, "FACE_SURFACE")) {
            a = args;
            sid = match a.get(2).and_then(|v| v.rf()) {
                Some(s) => s,
                None => return self.skip("face without surface".into(), id),
            };
            same_sense = a.get(3).and_then(|v| v.boolean()).unwrap_or(true);
            surface = match self.surface(sid) {
                Ok(s) => s,
                Err(k) => return self.skip(k, id),
            };
        } else if let Some((args, plane)) = f.part(id, "FACE").and_then(|a| Some((a, polygon_plane(f, a)?))) {
            // a facet: the plane of its polygon, whose direction gives the normal
            (a, sid, same_sense, surface) = (args, 0, true, plane);
        } else {
            return self.skip(kind_of(f, id), id);
        }
        let mut bounds = Vec::new();
        for b in a.get(1).map(|v| v.refs()).unwrap_or_default() {
            let Some(be) = f.get(b) else { return self.skip(format!("missing bound #{b}"), id) };
            let outer = be.has("FACE_OUTER_BOUND");
            let Some(ba) = be.part("FACE_OUTER_BOUND").or(be.part("FACE_BOUND")) else { return self.skip(be.kind().to_string(), id) };
            let lp = ba.get(1).and_then(|v| v.rf()).unwrap_or(0);
            let orientation = ba.get(2).and_then(|v| v.boolean()).unwrap_or(true);
            let Some(le) = f.get(lp) else { return self.skip(format!("missing loop #{lp}"), id) };
            if le.has("VERTEX_LOOP") {
                continue; // a pole: the domain closes through it
            }
            let mut edges = Vec::new();
            if let Some(el) = le.part("EDGE_LOOP") {
                for oe in el.get(1).map(|v| v.refs()).unwrap_or_default() {
                    let Some(o) = f.part(oe, "ORIENTED_EDGE") else { return self.skip(kind_of(f, oe), id) };
                    let fwd = o.get(4).and_then(|v| v.boolean()).unwrap_or(true);
                    let Some(ec) = o.get(3).and_then(|v| v.rf()) else { return self.skip("ORIENTED_EDGE".into(), id) };
                    match self.edge(ec) {
                        Ok(ei) => edges.push((ei, fwd)),
                        Err(k) => return self.skip(k, id),
                    }
                }
            } else if let Some(pl) = le.part("POLY_LOOP") {
                let pts: Vec<Vec3> = pl.get(1).map(|v| v.refs()).unwrap_or_default().into_iter().filter_map(|r| f.point(r)).collect();
                for i in 0..pts.len() {
                    let (p, q) = (pts[i], pts[(i + 1) % pts.len()]);
                    if p != q {
                        edges.push(self.poly_edge(p, q));
                    }
                }
            } else {
                return self.skip(le.kind().to_string(), id);
            }
            if !edges.is_empty() {
                bounds.push(Bound { edges, outer, orientation });
            }
        }
        let natural = if bounds.is_empty() {
            match self.natural_loop(&surface) {
                Some(l) => Some(l),
                None => return self.skip(format!("unbounded {}", surface.kind()), id),
            }
        } else {
            None
        };
        self.m.faces.push(Face { step_id: id, surface_id: sid, surface, same_sense, bounds, shell, natural });
        Ok(())
    }

    /// Vertex of a POLY_LOOP, shared by position.
    fn poly_vertex(&mut self, p: Vec3) -> u32 {
        let key = [p.x, p.y, p.z].map(|c| (c / (1e-9 * self.m.diag)).round() as i64);
        if let Some(&i) = self.poly_vertices.get(&key) {
            return i;
        }
        // a file may mix such loops with ordinary edges
        let known = self.vmap.values().copied().find(|&i| (self.m.vertices[i as usize] - p).norm() <= 1e-12 * self.m.diag);
        let i = known.unwrap_or_else(|| self.push_vertex(p));
        self.poly_vertices.insert(key, i);
        i
    }

    /// Straight edge of a POLY_LOOP, and whether it runs from `p` to `q`: the
    /// faces on its two sides use it in opposite directions.
    fn poly_edge(&mut self, p: Vec3, q: Vec3) -> (usize, bool) {
        let (a, b) = (self.poly_vertex(p), self.poly_vertex(q));
        if let Some(&i) = self.poly_edges.get(&[a, b]) {
            return (i, true);
        }
        if let Some(&i) = self.poly_edges.get(&[b, a]) {
            return (i, false);
        }
        let curve = Curve::Line { p, d: q - p };
        let c = &curve;
        let ts = sample_curve(&|t| c.eval(t), 0.0, 1.0, 1, &self.m.tol);
        let last = ts.len() - 1;
        let samples = ts.iter().enumerate().map(|(k, &t)| (t, if k == 0 { a } else if k == last { b } else { self.push_vertex(c.eval(t)) })).collect();
        self.m.edges.push(Edge { step_id: 0, curve, v: [a, b], samples, pcurves: vec![] });
        let i = self.m.edges.len() - 1;
        self.poly_edges.insert([a, b], i);
        (i, true)
    }

    /// Boundary of the whole (bounded) parameter domain: the four sides,
    /// with periodic sides sharing vertices and collapsed sides (poles)
    /// reduced to one vertex.
    pub(crate) fn natural_loop(&mut self, s: &Surface) -> Option<ParamLoop> {
        let (tol, diag) = (self.m.tol, self.m.diag);
        Some(domain_loop(s, s.natural_domain()?, &tol, diag, &mut |p| self.push_vertex(p)))
    }
}

/// Boundary of the parameter rectangle `domain` of a surface, as described at
/// [`Builder::natural_loop`]; `push` makes a vertex.
pub(crate) fn domain_loop(s: &Surface, domain: [(f64, f64); 2], tol: &Tol, diag: f64, push: &mut dyn FnMut(Vec3) -> u32) -> ParamLoop {
        let [(u0, u1), (v0, v1)] = domain;
        let per = s.periods();
        let corners = [[u0, v0], [u1, v0], [u1, v1], [u0, v1]];
        let side = |k: usize| (corners[k], corners[(k + 1) % 4]);
        let sample_side = |a: [f64; 2], b: [f64; 2]| -> (Vec<f64>, bool) {
            let f = |t: f64| s.eval(a[0] + (b[0] - a[0]) * t, a[1] + (b[1] - a[1]) * t);
            let ts = sample_curve(&f, 0.0, 1.0, 4, tol);
            let p0 = f(0.0);
            let degenerate = ts.iter().all(|&t| (f(t) - p0).norm() <= 1e-9 * diag) && (0..=8).all(|i| (f(i as f64 / 8.0) - p0).norm() <= 1e-9 * diag);
            (ts, degenerate)
        };
        // union-find over the four corners
        let mut parent = [0usize, 1, 2, 3];
        fn find(p: &mut [usize; 4], i: usize) -> usize {
            let mut i = i;
            while p[i] != i {
                i = p[i];
            }
            i
        }
        let join = |p: &mut [usize; 4], a: usize, b: usize| {
            let (ra, rb) = (find(p, a), find(p, b));
            if ra != rb {
                p[ra.max(rb)] = ra.min(rb);
            }
        };
        let sides: Vec<(Vec<f64>, bool)> = (0..4).map(|k| sample_side(side(k).0, side(k).1)).collect();
        if per[0].is_some() {
            join(&mut parent, 0, 1);
            join(&mut parent, 3, 2);
        }
        if per[1].is_some() {
            join(&mut parent, 0, 3);
            join(&mut parent, 1, 2);
        }
        for (k, side) in sides.iter().enumerate() {
            if side.1 {
                join(&mut parent, k, (k + 1) % 4);
            }
        }
        let mut cid = [u32::MAX; 4];
        for k in 0..4 {
            let r = find(&mut parent, k);
            if cid[r] == u32::MAX {
                let c = corners[r];
                cid[r] = push(s.eval(c[0], c[1]));
            }
            cid[k] = cid[r];
        }
        // interior samples; the side opposite a periodic one reuses its vertices
        let mut interior: Vec<Vec<u32>> = vec![vec![]; 4];
        let mut params: Vec<Vec<f64>> = vec![vec![]; 4];
        for k in 0..4 {
            let partner = match k {
                2 if per[1].is_some() => Some(0),
                3 if per[0].is_some() => Some(1),
                _ => None,
            };
            if let Some(pk) = partner {
                // same curve, traversed the other way
                params[k] = params[pk].iter().rev().map(|t| 1.0 - t).collect();
                interior[k] = interior[pk].iter().rev().copied().collect();
                continue;
            }
            let (ts, degenerate) = &sides[k];
            let (a, b) = side(k);
            let inner: Vec<f64> = ts[1..ts.len() - 1].to_vec();
            interior[k] = inner
                .iter()
                .map(|&t| if *degenerate { cid[k] } else { push(s.eval(a[0] + (b[0] - a[0]) * t, a[1] + (b[1] - a[1]) * t)) })
                .collect();
            params[k] = inner;
        }
        let mut lp = ParamLoop::default();
        for k in 0..4 {
            let (a, b) = side(k);
            lp.uv.push(a);
            lp.ids.push(cid[k]);
            for (t, id) in params[k].iter().zip(&interior[k]) {
                lp.uv.push([a[0] + (b[0] - a[0]) * t, a[1] + (b[1] - a[1]) * t]);
                lp.ids.push(*id);
            }
        }
        lp
}

/// Bounding box (lo, hi) of points and of circles and elementary surfaces.
pub(crate) type Extent = (Vec3, Vec3);

pub(crate) const NO_EXTENT: Extent = (Vec3::new(f64::INFINITY, f64::INFINITY, f64::INFINITY), Vec3::new(f64::NEG_INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY));

pub(crate) fn grow((lo, hi): &mut Extent, p: Vec3, r: f64) {
    *lo = Vec3::new(lo.x.min(p.x - r), lo.y.min(p.y - r), lo.z.min(p.z - r));
    *hi = Vec3::new(hi.x.max(p.x + r), hi.y.max(p.y + r), hi.z.max(p.z + r));
}

/// Diagonal of a box (1 m when it is empty or a point).
pub(crate) fn diagonal((lo, hi): Extent) -> f64 {
    let d = (hi - lo).norm();
    if d.is_finite() && d > 0.0 {
        d
    } else {
        1.0
    }
}

const ROUND: [&str; 6] = ["CIRCLE", "ELLIPSE", "CYLINDRICAL_SURFACE", "CONICAL_SURFACE", "SPHERICAL_SURFACE", "TOROIDAL_SURFACE"];

/// Grow `ext` by one entity: a 3D point, or a round curve or surface.
pub(crate) fn add_extent(f: &StepFile, id: u64, ext: &mut Extent) {
    let Some(e) = f.get(id) else { return };
    if let Some(a) = e.part("CARTESIAN_POINT") {
        if a.get(1).and_then(|v| v.list()).map_or(0, |l| l.len()) == 3 {
            if let Some(p) = f.point(id) {
                grow(ext, p, 0.0);
            }
        }
        return;
    }
    for kind in ROUND {
        let Some(a) = e.part(kind) else { continue };
        let radius = |k: usize| a.get(k).and_then(|v| v.num()).unwrap_or(0.0) * f.scale_of(id);
        let r = radius(2) + if kind == "TOROIDAL_SURFACE" { radius(3) } else { 0.0 };
        if let Some(fr) = a.get(1).and_then(|v| v.rf()).and_then(|r| f.axis2(r)) {
            grow(ext, fr.o, r.abs());
        }
    }
}

/// Bounding-box diagonal of all of a STEP file's geometry.
pub(crate) fn file_diag(f: &StepFile) -> f64 {
    let mut in_2d = std::collections::HashSet::new();
    for id in f.ids_of("DEFINITIONAL_REPRESENTATION") {
        // parameter-space curves are not geometry
        let mut stack: Vec<u64> = f.part(id, "DEFINITIONAL_REPRESENTATION").and_then(|a| a.get(1)).map(|v| v.refs()).unwrap_or_default();
        let mut guard = 0;
        while let Some(r) = stack.pop() {
            guard += 1;
            if guard > 10_000 || !in_2d.insert(r) {
                continue;
            }
            if let Some(e) = f.get(r) {
                for (_, args) in &e.parts {
                    for a in args {
                        if let Some(x) = a.rf() {
                            stack.push(x);
                        }
                        stack.extend(a.refs());
                    }
                }
            }
        }
    }
    let mut ext = NO_EXTENT;
    for id in std::iter::once(&"CARTESIAN_POINT").chain(&ROUND).flat_map(|k| f.ids_of(k)).filter(|id| !in_2d.contains(id)) {
        add_extent(f, id, &mut ext);
    }
    diagonal(ext)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Parameter-space curves carry no length unit, and do not count
    /// towards the size of the model.
    #[test]
    fn parameter_space_circle_is_not_scaled() {
        let text = "ISO-10303-21;\nDATA;\n\
            #1=(LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.));\n\
            #2=(GEOMETRIC_REPRESENTATION_CONTEXT(3) GLOBAL_UNIT_ASSIGNED_CONTEXT((#1)) REPRESENTATION_CONTEXT('',''));\n\
            #3=CARTESIAN_POINT('',(30.,20.));\n#4=DIRECTION('',(1.,0.));\n#5=AXIS2_PLACEMENT_2D('',#3,#4);\n#6=CIRCLE('',#5,8.);\n\
            #7=DEFINITIONAL_REPRESENTATION('',(#6),#8);\n#8=(GEOMETRIC_REPRESENTATION_CONTEXT(2) REPRESENTATION_CONTEXT('',''));\n\
            #9=CARTESIAN_POINT('',(0.,0.,0.));\n#10=CARTESIAN_POINT('',(3.,4.,0.));\nENDSEC;\n";
        let f = StepFile::parse(text).unwrap();
        let Ok(Curve::Circle { f: fr, r }) = build_curve(&f, 6, false) else { panic!("not a circle") };
        assert_eq!((fr.o, r), (Vec3::new(30.0, 20.0, 0.0), 8.0));
        assert!((file_diag(&f) - 5e-3).abs() < 1e-15);
    }
}
