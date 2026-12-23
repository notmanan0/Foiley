//! B-rep topology of a STEP file (shells, faces, bounds, loops, edges,
//! vertices), edge sampling, and the trimmed parameter-space domain of
//! every face.
//!
//! Edges are sampled once, in 3D, and every sample is a global vertex, so
//! two faces sharing an edge share its vertices.  A face's loops are mapped
//! to its surface's (u, v) by its `PCURVE`s when present and otherwise by
//! inverting the 3D samples (Newton), with explicit seam handling on
//! periodic surfaces:
//! * values are unwrapped along each loop by continuity;
//! * an edge used twice by a face (a seam) is placed one period apart on
//!   its two uses, on the side that gives the loop its STEP orientation;
//! * singular points (cone apex, sphere poles) take their free parameter
//!   from their neighbours and are duplicated where the two neighbours
//!   disagree, so the pole becomes a segment of the domain boundary;
//! * a face bounded by two loops that each wind once around the period
//!   (a band without a seam edge) gets an artificial seam joining them, and
//!   a face bounded by one winding loop is closed through the surface pole.

use super::assembly::{self, Placement};
use super::build::{add_extent, diagonal, domain_loop, file_diag, grow, Builder, NO_EXTENT};
use super::parse::StepFile;
use super::surfaces::{wrap, Curve, Surface};
use foiley_core::Vec3;
use std::collections::{BTreeMap, HashMap};

/// Import settings.
#[derive(Clone, Debug)]
pub struct StepOptions {
    /// chordal deviation tolerance in metres (0 = `rel_chord_tol` times
    /// the model's bounding-box diagonal)
    pub chord_tol: f64,
    /// chordal tolerance relative to the bounding-box diagonal
    pub rel_chord_tol: f64,
    /// largest turning angle between adjacent edge segments, degrees
    pub angle_tol_deg: f64,
    /// longest triangle / edge-segment side in metres (0 = `rel_max_edge`
    /// times the bounding-box diagonal)
    pub max_edge: f64,
    /// longest side relative to the bounding-box diagonal
    pub rel_max_edge: f64,
    /// fail on any unsupported entity instead of skipping it with a note
    pub strict: bool,
}

impl Default for StepOptions {
    fn default() -> Self {
        StepOptions { chord_tol: 0.0, rel_chord_tol: 1e-3, angle_tol_deg: 20.0, max_edge: 0.0, rel_max_edge: 0.1, strict: false }
    }
}

/// Resolved absolute tolerances.
#[derive(Clone, Copy, Debug)]
pub struct Tol {
    pub chord: f64,
    /// radians
    pub angle: f64,
    pub max_edge: f64,
}

fn seg_dev(p: Vec3, a: Vec3, b: Vec3) -> f64 {
    let ab = b - a;
    let s = ((p - a).dot(ab) / ab.norm2().max(1e-300)).clamp(0.0, 1.0);
    (a + ab * s - p).norm()
}

fn turn(a: Vec3, m: Vec3, b: Vec3) -> f64 {
    let (d1, d2) = (m - a, b - m);
    let (n1, n2) = (d1.norm(), d2.norm());
    if n1 < 1e-300 || n2 < 1e-300 {
        return 0.0;
    }
    (d1.dot(d2) / (n1 * n2)).clamp(-1.0, 1.0).acos()
}

/// Adaptive sampling of the curve `f` on [t0, t1] (both ends included),
/// first split uniformly into `n0` pieces, then bisected until each piece
/// meets the chordal, angle and length tolerances.  Symmetric under
/// reversal of the interval, so a curve shared by two patches is sampled
/// identically from either side.
pub fn sample_curve(f: &dyn Fn(f64) -> Vec3, t0: f64, t1: f64, n0: usize, tol: &Tol) -> Vec<f64> {
    // recursion state passed explicitly
    #[allow(clippy::too_many_arguments)]
    fn rec(f: &dyn Fn(f64) -> Vec3, a: f64, pa: Vec3, b: f64, pb: Vec3, tol: &Tol, depth: usize, out: &mut Vec<f64>) {
        let m = 0.5 * (a + b);
        let pm = f(m);
        let ok = depth >= 18 || {
            let (q1, q3) = (f(a + 0.25 * (b - a)), f(a + 0.75 * (b - a)));
            seg_dev(pm, pa, pb) <= tol.chord && seg_dev(q1, pa, pb) <= tol.chord && seg_dev(q3, pa, pb) <= tol.chord && turn(pa, pm, pb) <= 0.5 * tol.angle && (pb - pa).norm() <= tol.max_edge
        };
        if ok {
            out.push(b);
        } else {
            rec(f, a, pa, m, pm, tol, depth + 1, out);
            rec(f, m, pm, b, pb, tol, depth + 1, out);
        }
    }
    let n0 = n0.max(1);
    let mut out = vec![t0];
    for k in 0..n0 {
        let a = t0 + (t1 - t0) * k as f64 / n0 as f64;
        let b = if k + 1 == n0 { t1 } else { t0 + (t1 - t0) * (k + 1) as f64 / n0 as f64 };
        rec(f, a, f(a), b, f(b), tol, 0, &mut out);
    }
    out
}

/// An edge: its curve, end vertices and samples (in the edge's direction,
/// from `v[0]` to `v[1]`).
#[derive(Clone, Debug)]
pub struct Edge {
    pub step_id: u64,
    pub curve: Curve,
    pub v: [u32; 2],
    /// (curve parameter, global vertex)
    pub samples: Vec<(f64, u32)>,
    /// parameter-space curves: (surface entity, 2D curve with z = 0)
    pub pcurves: Vec<(u64, Curve)>,
}

/// A face bound: oriented edges in loop order.
#[derive(Clone, Debug)]
pub struct Bound {
    pub edges: Vec<(usize, bool)>,
    /// FACE_OUTER_BOUND
    pub outer: bool,
    /// the bound's orientation flag
    pub orientation: bool,
}

#[derive(Clone, Debug)]
pub struct Face {
    pub step_id: u64,
    pub surface_id: u64,
    pub surface: Surface,
    /// face normal = surface normal (dS/du x dS/dv) when true
    pub same_sense: bool,
    pub bounds: Vec<Bound>,
    /// shell (body) index
    pub shell: usize,
    /// boundary of the whole parameter domain, for faces without edge loops
    pub natural: Option<ParamLoop>,
}

/// A closed polygon in a face's parameter space; `ids[i]` is the vertex of
/// `uv[i]` (global, or `>= Model::vertices.len()` for a vertex of
/// `Domain::extra`).  The closing segment (last to first) is implicit.
#[derive(Clone, Debug, Default)]
pub struct ParamLoop {
    pub uv: Vec<[f64; 2]>,
    pub ids: Vec<u32>,
}

impl ParamLoop {
    /// Signed area (positive counter-clockwise in (u, v)).
    pub fn signed_area(&self) -> f64 {
        let n = self.uv.len();
        (0..n)
            .map(|i| {
                let (a, b) = (self.uv[i], self.uv[(i + 1) % n]);
                a[0] * b[1] - b[0] * a[1]
            })
            .sum::<f64>()
            * 0.5
    }
    /// ([u_min, v_min], [u_max, v_max])
    pub fn bbox(&self) -> ([f64; 2], [f64; 2]) {
        let mut lo = [f64::INFINITY; 2];
        let mut hi = [f64::NEG_INFINITY; 2];
        for p in &self.uv {
            for k in 0..2 {
                lo[k] = lo[k].min(p[k]);
                hi[k] = hi[k].max(p[k]);
            }
        }
        (lo, hi)
    }
}

/// The trimmed parameter domain of a face.
#[derive(Clone, Debug, Default)]
pub struct Domain {
    pub loops: Vec<ParamLoop>,
    /// face-local vertices (artificial seams, poles)
    pub extra: Vec<Vec3>,
    /// loop points placed from a PCURVE
    pub used_pcurves: usize,
    /// artificial seams inserted between winding loops
    pub artificial_seams: usize,
    /// loops closed through a surface pole
    pub pole_closures: usize,
    /// tolerances for its artificial seams
    tol: Option<Tol>,
}

impl Domain {
    /// Sum of the loops' signed areas.
    pub fn area(&self) -> f64 {
        self.loops.iter().map(|l| l.signed_area()).sum()
    }
}

/// A STEP B-rep model: vertices, edges and faces.
pub struct Model {
    pub vertices: Vec<Vec3>,
    pub edges: Vec<Edge>,
    pub faces: Vec<Face>,
    pub notes: Vec<String>,
    /// unsupported entity kind -> count of faces skipped because of it
    pub unsupported: BTreeMap<String, usize>,
    pub length_scale: f64,
    /// bounding-box diagonal of the model, metres
    pub diag: f64,
    pub tol: Tol,
    /// chordal tolerance of each shell: the model's, but no cruder than
    /// [`SMALL_PART_CHORD`] of a part much smaller than the assembly
    pub shell_chord: Vec<f64>,
    pub n_shells: usize,
    /// parts of an assembly (empty: every shell stays where it is)
    pub parts: Vec<Part>,
    /// the file had no faces, only bare surfaces (GEOMETRIC_SET etc.)
    pub bare_surfaces: bool,
}

/// Shells that move together and where their copies go.
#[derive(Clone, Debug)]
pub struct Part {
    /// indices as in `Face::shell`
    pub shells: Vec<usize>,
    pub places: Vec<Placement>,
}

/// Group shells, given as the entities each is made of, into the parts of
/// an assembly.
fn parts_of(asm: &assembly::Assembly, shells: &[Vec<u64>], notes: &mut Vec<String>) -> Vec<Part> {
    let mut groups: BTreeMap<Vec<u32>, Vec<usize>> = BTreeMap::new();
    for (k, ids) in shells.iter().enumerate() {
        let owners = ids.first().map(|&id| asm.owners(id)).unwrap_or_default();
        groups.entry(owners).or_default().push(k);
    }
    let mut copies = 0;
    let parts: Vec<Part> = groups
        .into_iter()
        .map(|(owners, shells)| {
            let (places, n) = asm.placements(&owners);
            copies += n;
            Part { shells, places }
        })
        .collect();
    if copies > 0 {
        notes.push(format!("{copies} part(s) repeated at the same place; kept once"));
    }
    notes.push(format!("assembly: {} part(s) placed {} time(s); parts that touch or overlap are not joined", parts.len(), parts.iter().map(|p| p.places.len()).sum::<usize>()));
    parts
}

/// Chordal tolerance of a small part of an assembly, relative to the part.
const SMALL_PART_CHORD: f64 = 0.01;

/// Bounding box of the geometry of a shell, where the shell is defined.
fn shell_extent(f: &StepFile, shell: &[u64]) -> (Vec3, Vec3) {
    let mut ext = NO_EXTENT;
    for id in assembly::reach(f, shell.iter().copied(), &mut vec![]) {
        add_extent(f, id, &mut ext);
    }
    ext
}

/// Bounding-box diagonal of the placed parts.
fn placed_diag(parts: &[Part], extents: &[(Vec3, Vec3)]) -> f64 {
    let mut all = NO_EXTENT;
    for part in parts {
        let mut ext = NO_EXTENT;
        for (lo, hi) in part.shells.iter().map(|&k| extents[k]).filter(|(lo, hi)| lo.x <= hi.x) {
            grow(&mut ext, lo, 0.0);
            grow(&mut ext, hi, 0.0);
        }
        let (lo, hi) = ext;
        if lo.x > hi.x {
            continue;
        }
        for at in &part.places {
            for k in 0..8 {
                let pick = |bit: usize, a: f64, b: f64| if k & bit == 0 { a } else { b };
                grow(&mut all, at.apply(Vec3::new(pick(1, lo.x, hi.x), pick(2, lo.y, hi.y), pick(4, lo.z, hi.z))), 0.0);
            }
        }
    }
    diagonal(all)
}

/// The file's shells as lists of faces: faces outside any shell form one
/// more shell for each part they belong to.
/// The shells of cavities inside a body are left out: air never sees them.
fn read_shells(f: &StepFile, asm: Option<&assembly::Assembly>, notes: &mut Vec<String>) -> Vec<Vec<u64>> {
    let mut in_shell = std::collections::HashSet::new();
    let arg = |id: u64, kind: &str, k: usize| f.part(id, kind).and_then(|a| a.get(k)).cloned();
    let voids: std::collections::HashSet<u64> = f
        .ids_of("BREP_WITH_VOIDS")
        .into_iter()
        // the outer shell belongs to MANIFOLD_SOLID_BREP in a complex instance
        .filter_map(|id| f.part(id, "BREP_WITH_VOIDS")?.last().map(|v| v.refs()))
        .flatten()
        .map(|id| arg(id, "ORIENTED_CLOSED_SHELL", 2).and_then(|v| v.rf()).unwrap_or(id))
        .collect();
    if !voids.is_empty() {
        notes.push(format!("{} internal cavit{} left out (only the outside of a body meets the air)", voids.len(), if voids.len() == 1 { "y" } else { "ies" }));
    }
    let mut shells: Vec<Vec<u64>> = Vec::new();
    for kind in ["CLOSED_SHELL", "OPEN_SHELL", "CONNECTED_FACE_SET"] {
        for id in f.ids_of(kind) {
            let faces = f.part(id, kind).and_then(|a| a.get(1)).map(|v| v.refs()).unwrap_or_default();
            in_shell.extend(faces.iter().copied());
            if !voids.contains(&id) {
                shells.push(faces);
            }
        }
    }
    let mut loose: BTreeMap<Vec<u32>, Vec<u64>> = BTreeMap::new();
    for id in f.ids_of("ADVANCED_FACE").into_iter().chain(f.ids_of("FACE_SURFACE")).chain(f.ids_of("FACE")).filter(|i| !in_shell.contains(i)) {
        loose.entry(asm.map(|a| a.owners(id)).unwrap_or_default()).or_default().push(id);
    }
    shells.extend(loose.into_values());
    shells
}

/// Surfaces of a file without faces.
fn read_bare_surfaces(f: &StepFile) -> Vec<u64> {
    let mut ids: Vec<u64> = f.ids_of("GEOMETRIC_SET").into_iter().chain(f.ids_of("GEOMETRIC_CURVE_SET")).flat_map(|g| f.part(g, f.kind(g)).and_then(|a| a.get(1)).map(|v| v.refs()).unwrap_or_default()).collect();
    if ids.is_empty() {
        ids = f.ids_of("B_SPLINE_SURFACE_WITH_KNOTS");
    }
    ids.retain(|&id| {
        let kind = f.kind(id);
        !kind.contains("CURVE") && kind != "CARTESIAN_POINT"
    });
    ids
}

impl Model {
    pub fn from_step(text: &str, opts: &StepOptions) -> Result<Model, String> {
        Model::from_file(&StepFile::parse(text)?, opts)
    }

    pub fn from_file(f: &StepFile, opts: &StepOptions) -> Result<Model, String> {
        let structure = assembly::read(f)?;
        let mut notes = structure.as_ref().map(|a| a.notes.clone()).unwrap_or_default();
        let asm = structure.as_ref().filter(|a| a.places_parts());
        if let Some((n, first)) = f.missing {
            notes.push(format!("{n} record(s) that others refer to are not in the file (the first is #{first}); it may be damaged"));
        }
        let mut shells = read_shells(f, asm, &mut notes);
        let bare_surfaces = shells.is_empty();
        if bare_surfaces {
            // no topology: each surface is a face on its whole domain
            shells = read_bare_surfaces(f).into_iter().map(|id| vec![id]).collect();
        }
        let parts = asm.map(|a| parts_of(a, &shells, &mut notes)).unwrap_or_default();
        // only an assembly has parts far smaller than the whole
        let extents: Vec<(Vec3, Vec3)> = if parts.is_empty() { vec![] } else { shells.iter().map(|s| shell_extent(f, s)).collect() };
        let diag = if parts.is_empty() { file_diag(f) } else { placed_diag(&parts, &extents) };
        let tol = Tol {
            chord: if opts.chord_tol > 0.0 { opts.chord_tol } else { opts.rel_chord_tol.max(1e-9) * diag },
            angle: opts.angle_tol_deg.clamp(1.0, 90.0).to_radians(),
            max_edge: if opts.max_edge > 0.0 { opts.max_edge } else { opts.rel_max_edge.max(1e-6) * diag },
        };
        let shell_chord: Vec<f64> = (0..shells.len())
            .map(|k| match extents.get(k).filter(|e| opts.chord_tol <= 0.0 && e.0.x <= e.1.x) {
                Some(e) => {
                    let part = diagonal(*e);
                    tol.chord.min(part * SMALL_PART_CHORD.max(opts.rel_chord_tol * part / diag)).max(1e-9 * diag)
                }
                None => tol.chord,
            })
            .collect();
        let m = Model { vertices: vec![], edges: vec![], faces: vec![], notes, unsupported: BTreeMap::new(), length_scale: f.length_scale, diag, tol, shell_chord, n_shells: shells.len(), parts, bare_surfaces };
        let mut b = Builder { f, m, vmap: HashMap::new(), emap: HashMap::new(), smap: HashMap::new(), poly_vertices: HashMap::new(), poly_edges: HashMap::new() };
        if bare_surfaces {
            for (k, sid) in shells.iter().flatten().copied().enumerate() {
                b.m.tol.chord = b.m.shell_chord[k];
                match b.surface(sid) {
                    Ok(s) => match b.natural_loop(&s) {
                        Some(l) => b.m.faces.push(Face { step_id: sid, surface_id: sid, surface: s, same_sense: true, bounds: vec![], shell: k, natural: Some(l) }),
                        None => b.skip(format!("unbounded {}", s.kind()), sid)?,
                    },
                    Err(kd) => b.skip(kd, sid)?,
                }
            }
            b.m.n_shells = b.m.faces.len();
            b.m.weld_natural();
        } else {
            for (k, faces) in shells.iter().enumerate() {
                b.m.tol.chord = b.m.shell_chord[k];
                for &fid in faces {
                    b.face(fid, k)?;
                }
            }
        }
        let mut m = b.m;
        m.tol = tol;
        if !m.unsupported.is_empty() {
            let list: Vec<String> = m.unsupported.iter().map(|(k, n)| format!("{n} x {k}")).collect();
            let msg = format!("unsupported STEP entities: {}", list.join(", "));
            if opts.strict {
                return Err(msg);
            }
            m.notes.insert(0, msg);
        }
        if m.faces.is_empty() {
            return Err("no supported faces or surfaces in the STEP file".into());
        }
        Ok(m)
    }

    /// The tolerances of a face's shell.
    pub fn tol_of(&self, face: &Face) -> Tol {
        Tol { chord: self.shell_chord.get(face.shell).copied().unwrap_or(self.tol.chord), ..self.tol }
    }

    /// Merge the boundary vertices of bare surfaces that coincide, so patches
    /// of one part that share a boundary share its vertices.
    fn weld_natural(&mut self) {
        let mut part_of_shell: HashMap<usize, usize> = HashMap::new();
        for (i, p) in self.parts.iter().enumerate() {
            part_of_shell.extend(p.shells.iter().map(|&k| (k, i)));
        }
        let mut part = vec![0; self.vertices.len()];
        for f in &self.faces {
            for &id in f.natural.iter().flat_map(|l| &l.ids) {
                part[id as usize] = part_of_shell.get(&f.shell).copied().unwrap_or(0);
            }
        }
        let tol = 1e-7 * self.diag;
        let key = |p: Vec3, part: usize| ((p.x / tol).floor() as i64, (p.y / tol).floor() as i64, (p.z / tol).floor() as i64, part);
        let mut grid: HashMap<(i64, i64, i64, usize), Vec<u32>> = HashMap::new();
        let mut map: Vec<u32> = (0..self.vertices.len() as u32).collect();
        for (i, &p) in self.vertices.iter().enumerate() {
            let k = key(p, part[i]);
            let mut found = None;
            'search: for dx in -1..=1 {
                for dy in -1..=1 {
                    for dz in -1..=1 {
                        if let Some(c) = grid.get(&(k.0 + dx, k.1 + dy, k.2 + dz, k.3)) {
                            for &j in c {
                                if (self.vertices[j as usize] - p).norm() <= tol {
                                    found = Some(j);
                                    break 'search;
                                }
                            }
                        }
                    }
                }
            }
            match found {
                Some(j) => map[i] = j,
                None => grid.entry(k).or_default().push(i as u32),
            }
        }
        for f in &mut self.faces {
            if let Some(l) = &mut f.natural {
                for id in &mut l.ids {
                    *id = map[*id as usize];
                }
            }
        }
    }

    /// Kinds of the supported surfaces, with counts.
    pub fn surface_kinds(&self) -> BTreeMap<&'static str, usize> {
        let mut m = BTreeMap::new();
        for f in &self.faces {
            *m.entry(f.surface.kind()).or_default() += 1;
        }
        m
    }

    /// Kinds of the edge curves, with counts.
    pub fn curve_kinds(&self) -> BTreeMap<&'static str, usize> {
        let mut m = BTreeMap::new();
        for e in &self.edges {
            *m.entry(e.curve.kind()).or_default() += 1;
        }
        m
    }

    /// Position of a domain vertex id.
    pub fn vertex(&self, d: &Domain, id: u32) -> Vec3 {
        let n = self.vertices.len();
        if (id as usize) < n {
            self.vertices[id as usize]
        } else {
            d.extra[id as usize - n]
        }
    }

    /// The trimmed parameter-space domain of face `fi`.
    pub fn face_domain(&self, fi: usize) -> Result<Domain, String> {
        let face = &self.faces[fi];
        let mut dom = Domain { tol: Some(self.tol_of(face)), ..Default::default() };
        if let Some(l) = &face.natural {
            dom.loops.push(l.clone());
            return Ok(dom);
        }
        let s = &face.surface;
        let per = s.periods();
        let mut uses: HashMap<usize, usize> = HashMap::new();
        for b in &face.bounds {
            for &(e, _) in &b.edges {
                *uses.entry(e).or_default() += 1;
            }
        }
        let face_sign = if face.same_sense { 1.0 } else { -1.0 };
        let mut loops: Vec<(Vec<LoopPt>, [i64; 2], f64)> = Vec::new();
        for b in &face.bounds {
            let pts = self.raw_loop(face, b, &uses, &mut dom.used_pcurves);
            if pts.is_empty() {
                continue;
            }
            let outer = b.outer || face.bounds.len() == 1;
            let expected = if outer || face.bounds.iter().any(|x| x.outer) { face_sign * if b.orientation { 1.0 } else { -1.0 } * if outer { 1.0 } else { -1.0 } } else { 0.0 };
            let (fin, w) = unwrap_loop(s, &pts, b, &uses, expected);
            // the face lies left of every loop, outer or not
            loops.push((fin, w, face_sign * if b.orientation { 1.0 } else { -1.0 }));
        }
        // winding loops need closing: two opposite ones get an artificial seam, a single one closes through a pole
        let winding: Vec<usize> = (0..loops.len()).filter(|&i| loops[i].1 != [0, 0]).collect();
        let mut plain: Vec<ParamLoop> = loops.iter().enumerate().filter(|(i, _)| !winding.contains(i)).map(|(_, l)| to_param(&l.0)).collect();
        match winding.len() {
            0 => {
                // the face lies left of its loops: on a sphere or a torus with
                // only holes in it, the rest of the surface is the face
                let left = |l: &ParamLoop, b: &Bound| l.signed_area() * face_sign * if b.orientation { 1.0 } else { -1.0 };
                let bounds = face.bounds.iter().filter(|b| !b.edges.is_empty());
                if !plain.is_empty() && s.is_edgeless() && plain.iter().zip(bounds).all(|(l, b)| left(l, b) < 0.0) {
                    let mut domain = s.natural_domain().unwrap();
                    for d in 0..2 {
                        if let Some(p) = per[d] {
                            let o = free_origin(&spans(&plain, d), p).ok_or_else(|| format!("face #{}: its holes leave no place for a seam", face.step_id))?;
                            domain[d] = (o, o + p);
                        }
                    }
                    let first = self.vertices.len() as u32;
                    let mut extra = Vec::new();
                    plain.push(domain_loop(s, domain, &self.tol_of(face), self.diag, &mut |p| {
                        extra.push(p);
                        first + extra.len() as u32 - 1
                    }));
                    dom.extra = extra;
                    dom.artificial_seams += 1;
                }
            }
            2 => {
                let (a, b) = (&loops[winding[0]], &loops[winding[1]]);
                let d = if a.1[0] != 0 { 0 } else { 1 };
                if a.1[1 - d] != 0 || b.1[1 - d] != 0 || a.1[d] != -b.1[d] || a.1[d].abs() != 1 {
                    return Err(format!("face #{}: loops wind around the surface in an unsupported way", face.step_id));
                }
                let holes = spans(&plain, d);
                let l = self.join_seam(s, &mut dom, &a.0, &b.0, &holes, d, a.1[d], per[d].unwrap());
                plain.push(l);
                dom.artificial_seams += 1;
            }
            1 => {
                let a = &loops[winding[0]];
                let d = if a.1[0] != 0 { 0 } else { 1 };
                if a.1[1 - d] != 0 || a.1[d].abs() != 1 {
                    return Err(format!("face #{}: a loop winds around the surface in an unsupported way", face.step_id));
                }
                let holes = spans(&plain, d);
                let l = self.close_pole(s, &mut dom, &a.0, &holes, d, a.1[d], a.2, per[d].unwrap())?;
                plain.push(l);
                dom.pole_closures += 1;
            }
            _ => return Err(format!("face #{}: {} loops wind around the surface (unsupported)", face.step_id, winding.len())),
        }
        // Each loop was unwrapped by itself.  Bring the holes to the period of
        // the outer boundary (the widest loop), or they would be islands.
        for d in 0..2 {
            let (Some(p), true) = (per[d], plain.len() > 1) else { continue };
            let spans = spans(&plain, d);
            let big = (0..spans.len()).max_by(|&i, &j| (spans[i].1 - spans[i].0).total_cmp(&(spans[j].1 - spans[j].0))).unwrap();
            let middle = |s: (f64, f64)| 0.5 * (s.0 + s.1);
            for i in (0..plain.len()).filter(|&i| i != big) {
                let k = ((middle(spans[big]) - middle(spans[i])) / p).round();
                plain[i].uv.iter_mut().for_each(|q| q[d] += k * p);
            }
        }
        dom.loops = plain;
        Ok(dom)
    }

    fn raw_loop(&self, face: &Face, b: &Bound, uses: &HashMap<usize, usize>, used_pc: &mut usize) -> Vec<LoopPt> {
        let s = &face.surface;
        let per = s.periods();
        let mut pts = Vec::new();
        let mut prev: Option<[f64; 2]> = None;
        for (k, &(ei, fwd)) in b.edges.iter().enumerate() {
            let e = &self.edges[ei];
            let seam = uses[&ei] > 1;
            let pc = if seam { None } else { e.pcurves.iter().find(|(sid, _)| *sid == face.surface_id).map(|(_, c)| c) };
            let n = e.samples.len();
            for j in 0..n.saturating_sub(1) {
                let (t, id) = if fwd { e.samples[j] } else { e.samples[n - 1 - j] };
                let p = self.vertices[id as usize];
                let mut uv = None;
                if let Some(c) = pc {
                    let q = c.eval(t);
                    let cand = s.newton(p, [q.x, q.y]);
                    if (s.eval(cand[0], cand[1]) - p).norm() <= 1e-6 * self.diag {
                        uv = Some(cand);
                        *used_pc += 1;
                    }
                }
                let mut uv = uv.unwrap_or_else(|| s.invert(p, prev));
                // points on the natural seam get exactly its value, so the two
                // copies of a seam are exactly one period apart (no slivers)
                for d in 0..2 {
                    if let Some(pp) = per[d] {
                        let o = s.seam_origin(d);
                        let k = ((uv[d] - o) / pp).round();
                        if (uv[d] - (o + k * pp)).abs() < 1e-12 * pp {
                            uv[d] = o + k * pp;
                        }
                    }
                }
                pts.push(LoopPt { uv, id, use_k: k, sing: s.singular(uv[0], uv[1]) });
                prev = Some(uv);
            }
        }
        pts
    }

    /// Join two loops winding in direction `d` (`wa` = winding of `a`) by a
    /// seam, giving one simple polygon.
    #[allow(clippy::too_many_arguments)] // loop pair, seam direction and winding
    fn join_seam(&self, s: &Surface, dom: &mut Domain, a: &[LoopPt], b: &[LoopPt], holes: &[(f64, f64)], d: usize, wa: i64, per: f64) -> ParamLoop {
        let wb = -wa;
        let shift = |p: [f64; 2], k: f64| {
            let mut q = p;
            q[d] += k * per;
            q
        };
        // start of a: a non-singular point away from the holes; partner in b: closest in the seam direction
        let ia = seam_start(a, holes, d, per);
        let pa = a[ia].uv;
        let jb = (0..b.len()).filter(|&j| !b[j].sing.iter().any(|x| *x)).min_by(|&i, &j| wrap(b[i].uv[d] - pa[d], per).abs().total_cmp(&wrap(b[j].uv[d] - pa[d], per).abs())).unwrap_or(0);
        let mut out = ParamLoop::default();
        let n = a.len();
        for k in 0..=n {
            let i = (ia + k) % n;
            let p = if ia + k >= n { shift(a[i].uv, wa as f64) } else { a[i].uv };
            out.uv.push(p);
            out.ids.push(a[i].id);
        }
        let a_end = *out.uv.last().unwrap();
        let m = b.len();
        let mut bp: Vec<([f64; 2], u32)> = (0..=m)
            .map(|k| {
                let j = (jb + k) % m;
                (if jb + k >= m { shift(b[j].uv, wb as f64) } else { b[j].uv }, b[j].id)
            })
            .collect();
        let off = ((a_end[d] - bp[0].0[d]) / per).round();
        for q in &mut bp {
            q.0 = shift(q.0, off);
        }
        // seam from the end of a to the start of b, sampled once and used twice
        let (s0, s1) = (a_end, bp[0].0);
        let seam = self.param_line(s, dom, s0, s1);
        for (uv, id) in &seam {
            out.uv.push(*uv);
            out.ids.push(*id);
        }
        for (uv, id) in &bp {
            out.uv.push(*uv);
            out.ids.push(*id);
        }
        for (uv, id) in seam.iter().rev() {
            out.uv.push(shift(*uv, -(wa as f64)));
            out.ids.push(*id);
        }
        out
    }

    /// Close a loop winding once in direction `d` through the surface pole
    /// (in the other direction) on the face's side.
    #[allow(clippy::too_many_arguments)] // loop, pole direction, winding and period
    fn close_pole(&self, s: &Surface, dom: &mut Domain, a: &[LoopPt], holes: &[(f64, f64)], d: usize, wa: i64, expected: f64, per: f64) -> Result<ParamLoop, String> {
        let o = 1 - d;
        let (vmin, vmax) = a.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), p| (lo.min(p.uv[o]), hi.max(p.uv[o])));
        let poles = s.poles(o);
        // the face lies left of the loop when it is counter-clockwise: +v of a +u loop, -u of a +v loop
        let side = wa as f64 * expected * if d == 0 { 1.0 } else { -1.0 };
        let eps = 1e-9 * (1.0 + vmax.abs() + vmin.abs());
        let up = poles.iter().copied().filter(|&v| v >= vmax - eps).min_by(|x, y| x.total_cmp(y));
        let down = poles.iter().copied().filter(|&v| v <= vmin + eps).max_by(|x, y| x.total_cmp(y));
        let vp = if side > 0.0 {
            up
        } else if side < 0.0 {
            down
        } else {
            up.or(down)
        }
        .ok_or_else(|| format!("{}: a loop winds around the surface and there is no pole to close it", s.kind()))?;
        let ia = seam_start(a, holes, d, per);
        let n = a.len();
        let mut out = ParamLoop::default();
        for k in 0..=n {
            let i = (ia + k) % n;
            let mut p = a[i].uv;
            if ia + k >= n {
                p[d] += wa as f64 * per;
            }
            out.uv.push(p);
            out.ids.push(a[i].id);
        }
        let back = |mut q: [f64; 2]| {
            q[d] -= wa as f64 * per;
            q
        };
        let a_end = *out.uv.last().unwrap();
        let mut top = a_end;
        top[o] = vp;
        let line = self.param_line(s, dom, a_end, top);
        let pole = self.vertices.len() as u32 + dom.extra.len() as u32;
        dom.extra.push(s.eval(top[0], top[1]));
        for (uv, id) in &line {
            out.uv.push(*uv);
            out.ids.push(*id);
        }
        out.uv.push(top);
        out.ids.push(pole);
        out.uv.push(back(top));
        out.ids.push(pole);
        for (uv, id) in line.iter().rev() {
            out.uv.push(back(*uv));
            out.ids.push(*id);
        }
        Ok(out)
    }

    /// Interior samples of the straight parameter line p0 -> p1 (new
    /// face-local vertices).
    fn param_line(&self, s: &Surface, dom: &mut Domain, p0: [f64; 2], p1: [f64; 2]) -> Vec<([f64; 2], u32)> {
        let at = |t: f64| [p0[0] + (p1[0] - p0[0]) * t, p0[1] + (p1[1] - p0[1]) * t];
        let ts = sample_curve(&|t| {
            let q = at(t);
            s.eval(q[0], q[1])
        }, 0.0, 1.0, 1, &dom.tol.unwrap_or(self.tol));
        let mut out = Vec::new();
        for &t in &ts[1..ts.len() - 1] {
            let q = at(t);
            let id = self.vertices.len() as u32 + dom.extra.len() as u32;
            dom.extra.push(s.eval(q[0], q[1]));
            out.push((q, id));
        }
        out
    }
}

#[derive(Clone, Copy, Debug)]
pub(crate) struct LoopPt {
    pub uv: [f64; 2],
    pub id: u32,
    /// index of the oriented edge (in its bound) this point comes from
    pub use_k: usize,
    pub sing: [bool; 2],
}

/// Extent of each loop in parameter `d`.
fn spans(loops: &[ParamLoop], d: usize) -> Vec<(f64, f64)> {
    loops
        .iter()
        .map(|l| {
            let (lo, hi) = l.bbox();
            (lo[d], hi[d])
        })
        .collect()
}

/// Middle of the widest gap that the intervals leave in a period.
fn free_origin(spans: &[(f64, f64)], per: f64) -> Option<f64> {
    let mut s: Vec<(f64, f64)> = spans.iter().map(|&(a, b)| (a.rem_euclid(per), a.rem_euclid(per) + b - a)).collect();
    s.sort_by(|x, y| x.0.total_cmp(&y.0));
    s.push((s.first()?.0 + per, 0.0));
    let mut end = s.iter().map(|x| x.1 - per).fold(f64::NEG_INFINITY, f64::max);
    let mut best = (0.0, 0.0);
    for &(a, b) in &s {
        if a - end > best.0 {
            best = (a - end, 0.5 * (a + end));
        }
        end = end.max(b);
    }
    (best.0 > 1e-6 * per).then_some(best.1)
}

/// Where a seam in direction `d` leaves the loop `a`: the non-singular point
/// farthest from the holes (the first one without holes).
fn seam_start(a: &[LoopPt], holes: &[(f64, f64)], d: usize, per: f64) -> usize {
    let room = |x: f64| holes.iter().map(|&(lo, hi)| wrap(x - 0.5 * (lo + hi), per).abs() - 0.5 * (hi - lo)).fold(f64::MAX, f64::min);
    let mut best = (f64::NEG_INFINITY, 0);
    for (i, p) in a.iter().enumerate().filter(|(_, p)| !p.sing.iter().any(|x| *x)) {
        let r = room(p.uv[d]);
        if r > best.0 {
            best = (r, i);
        }
    }
    best.1
}

fn to_param(pts: &[LoopPt]) -> ParamLoop {
    ParamLoop { uv: pts.iter().map(|p| p.uv).collect(), ids: pts.iter().map(|p| p.id).collect() }
}

/// Unwrap a loop's periodic parameters (see the module notes).  Returns the
/// final points (singular points duplicated) and the loop's winding numbers.
fn unwrap_loop(s: &Surface, pts: &[LoopPt], b: &Bound, uses: &HashMap<usize, usize>, expected: f64) -> (Vec<LoopPt>, [i64; 2]) {
    let per = s.periods();
    // seams: edges used twice in this loop -> (first use, second use, direction)
    let mut seams: Vec<(usize, usize, usize)> = Vec::new();
    for (k, &(e, _)) in b.edges.iter().enumerate() {
        if uses[&e] < 2 {
            continue;
        }
        if let Some(k2) = (k + 1..b.edges.len()).find(|&j| b.edges[j].0 == e) {
            // seam direction: the parameter that is constant (mod period) along the edge
            let vals: Vec<[f64; 2]> = pts.iter().filter(|p| p.use_k == k && !p.sing.iter().any(|x| *x)).map(|p| p.uv).collect();
            let constant = |d: usize| per[d].map(|pp| vals.windows(2).all(|w| wrap(w[1][d] - w[0][d], pp).abs() < 1e-7 * pp)).unwrap_or(false);
            let dir = if constant(0) {
                0
            } else if constant(1) {
                1
            } else {
                continue;
            };
            seams.push((k, k2, dir));
        }
    }
    seams.truncate(4);
    let combos = 1usize << seams.len();
    // (cost, loop, winding)
    type Candidate = ((usize, u8), Vec<LoopPt>, [i64; 2]);
    let mut best: Option<Candidate> = None;
    for c in 0..combos {
        let signs: Vec<f64> = (0..seams.len()).map(|j| if c >> j & 1 == 1 { -1.0 } else { 1.0 }).collect();
        let vals = unwrap_with(pts, &per, &seams, &signs);
        let fin = duplicate_singular(pts, &vals);
        let (jumps, w) = jumps_and_winding(&fin, &per);
        let area = to_param(&fin).signed_area();
        let mismatch = if expected != 0.0 && area * expected < 0.0 { 1u8 } else { 0 };
        // a winding loop counts its closure as a jump only if it has seams (seamed loops must close)
        let bad = if seams.is_empty() { jumps.saturating_sub((w[0] != 0) as usize + (w[1] != 0) as usize) } else { jumps };
        let score = (bad, mismatch);
        if best.as_ref().map(|b| score < b.0).unwrap_or(true) {
            best = Some((score, fin, w));
        }
        if seams.is_empty() {
            break;
        }
    }
    let (_, fin, w) = best.unwrap();
    (fin, w)
}

fn unwrap_with(pts: &[LoopPt], per: &[Option<f64>; 2], seams: &[(usize, usize, usize)], signs: &[f64]) -> Vec<[f64; 2]> {
    let mut out: Vec<[f64; 2]> = pts.iter().map(|p| p.uv).collect();
    for d in 0..2 {
        let Some(pp) = per[d] else { continue };
        let mut last: Option<f64> = None;
        let mut first_vals: Vec<HashMap<u32, f64>> = vec![HashMap::new(); seams.len()];
        for i in 0..pts.len() {
            let p = &pts[i];
            if p.sing[d] {
                if let Some(l) = last {
                    out[i][d] = l;
                }
                continue;
            }
            let raw = p.uv[d];
            let cont = match last {
                Some(l) => raw + pp * ((l - raw) / pp).round(),
                None => raw,
            };
            let mut val = cont;
            for (j, &(k1, k2, dir)) in seams.iter().enumerate() {
                if dir != d {
                    continue;
                }
                if p.use_k == k2 {
                    if let Some(f) = first_vals[j].get(&p.id) {
                        val = f + signs[j] * pp;
                    }
                }
                if p.use_k == k1 {
                    first_vals[j].insert(p.id, cont);
                }
            }
            out[i][d] = val;
            last = Some(val);
        }
    }
    out
}

/// Give singular points the free parameter of their neighbours, duplicating
/// them where the previous and next neighbours disagree.
fn duplicate_singular(pts: &[LoopPt], vals: &[[f64; 2]]) -> Vec<LoopPt> {
    let n = pts.len();
    let regular = |i: usize, d: usize| !pts[i].sing[d];
    let mut out = Vec::with_capacity(n + 4);
    for i in 0..n {
        let p = pts[i];
        if !p.sing[0] && !p.sing[1] {
            out.push(LoopPt { uv: vals[i], ..p });
            continue;
        }
        let mut a = vals[i];
        let mut b = vals[i];
        for d in 0..2 {
            if !p.sing[d] {
                continue;
            }
            if let Some(j) = (1..n).map(|k| (i + n - k) % n).find(|&j| regular(j, d)) {
                a[d] = vals[j][d];
            }
            if let Some(j) = (1..n).map(|k| (i + k) % n).find(|&j| regular(j, d)) {
                b[d] = vals[j][d];
            }
        }
        out.push(LoopPt { uv: a, ..p });
        if (b[0] - a[0]).abs() > 1e-12 || (b[1] - a[1]).abs() > 1e-12 {
            out.push(LoopPt { uv: b, ..p });
        }
    }
    out
}

/// Jumps of more than half a period between consecutive regular points
/// (including the closing pair), and the winding numbers.
fn jumps_and_winding(fin: &[LoopPt], per: &[Option<f64>; 2]) -> (usize, [i64; 2]) {
    let n = fin.len();
    let mut jumps = 0;
    let mut w = [0i64; 2];
    for d in 0..2 {
        let Some(pp) = per[d] else { continue };
        let mut acc = 0.0;
        for i in 0..n {
            let (a, b) = (&fin[i], &fin[(i + 1) % n]);
            if a.sing[d] || b.sing[d] {
                continue;
            }
            let delta = b.uv[d] - a.uv[d];
            let wr = wrap(delta, pp);
            if (wr - delta).abs() > 0.5 * pp {
                jumps += 1;
            }
            acc += wr - delta;
        }
        w[d] = (acc / pp).round() as i64;
    }
    (jumps, w)
}
