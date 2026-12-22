//! Assembly structure of a STEP file: where each part's geometry goes.
//!
//! A part's shape lives in a representation, in the part's own coordinates.
//! Two constructs place one representation inside another:
//! * `REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION`, usually tied to an
//!   assembly occurrence by a `CONTEXT_DEPENDENT_SHAPE_REPRESENTATION`;
//! * `MAPPED_ITEM`, an item of the parent that shows a `REPRESENTATION_MAP`.
//!
//! Plain `SHAPE_REPRESENTATION_RELATIONSHIP`s join representations that share
//! coordinates (a product's placement-only representation and its B-rep), so
//! they are merged into one node first.  The nodes form a graph whose edges
//! carry placements; walking it from the nodes nobody places gives every
//! occurrence of every part.

use super::parse::{StepFile, Val};
use foiley_core::Vec3;
use std::collections::{HashMap, HashSet};

/// Most occurrences read from one file (a shared sub-assembly multiplies).
const MAX_INSTANCES: usize = 10_000;
/// Deepest nesting; anything beyond it is a cycle.
const MAX_DEPTH: usize = 64;

/// The affine map p -> x p.x + y p.y + z p.z + t, in metres.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Placement {
    pub x: Vec3,
    pub y: Vec3,
    pub z: Vec3,
    pub t: Vec3,
}

impl Placement {
    pub const IDENTITY: Placement = Placement { x: Vec3::X, y: Vec3::Y, z: Vec3::Z, t: Vec3::ZERO };

    fn linear(&self, v: Vec3) -> Vec3 {
        self.x * v.x + self.y * v.y + self.z * v.z
    }
    pub fn apply(&self, p: Vec3) -> Vec3 {
        self.linear(p) + self.t
    }
    /// The map that applies `inner` first.
    pub fn after(&self, inner: &Placement) -> Placement {
        Placement { x: self.linear(inner.x), y: self.linear(inner.y), z: self.linear(inner.z), t: self.apply(inner.t) }
    }
    fn det(&self) -> f64 {
        self.x.dot(self.y.cross(self.z))
    }
    /// Reflections turn a part's surface inside out.
    pub fn mirrors(&self) -> bool {
        self.det() < 0.0
    }
    fn inverse(&self) -> Option<Placement> {
        let d = self.det();
        if !d.is_finite() || d.abs() < 1e-300 {
            return None;
        }
        let (r0, r1, r2) = (self.y.cross(self.z) / d, self.z.cross(self.x) / d, self.x.cross(self.y) / d);
        let col = |f: fn(Vec3) -> f64| Vec3::new(f(r0), f(r1), f(r2));
        let m = Placement { x: col(|v| v.x), y: col(|v| v.y), z: col(|v| v.z), t: Vec3::ZERO };
        Some(Placement { t: -m.linear(self.t), ..m })
    }
    /// Same place, to a relative 1e-9 (orientation) and `1e-9 (1 + |t|)` metres.
    fn same(&self, o: &Placement) -> bool {
        let near = |a: Vec3, b: Vec3, tol: f64| (a - b).norm() <= tol;
        near(self.x, o.x, 1e-9) && near(self.y, o.y, 1e-9) && near(self.z, o.z, 1e-9) && near(self.t, o.t, 1e-9 * (1.0 + self.t.norm()))
    }
}

/// The placed parts of a file.
pub(crate) struct Assembly {
    /// placements of each node
    places: Vec<Vec<Placement>>,
    /// nodes that place another node or are placed
    linked: Vec<bool>,
    /// entity -> nodes whose items reach it
    owners: HashMap<u64, Vec<u32>>,
    pub(crate) notes: Vec<String>,
}

struct Edge {
    parent: usize,
    child: usize,
    place: Placement,
}

/// Name, description and the two representations of a relationship.
fn related(f: &StepFile, id: u64) -> Option<(u64, u64)> {
    let e = f.get(id)?;
    e.parts.iter().filter(|(n, _)| n.ends_with("REPRESENTATION_RELATIONSHIP")).find_map(|(_, a)| Some((a.get(2)?.rf()?, a.get(3)?.rf()?)))
}

/// A placement given as an axis system or a transformation operator, whose
/// lengths are in `scale` metres.
fn placement(f: &StepFile, id: u64, scale: f64) -> Option<Placement> {
    if let Some(fr) = f.axis2_scaled(id, scale) {
        return Some(Placement { x: fr.x, y: fr.y, z: fr.z, t: fr.o });
    }
    let e = f.get(id)?;
    // simple: names, axis1, axis2, local_origin, scale, axis3; complex: the
    // first four in the supertype and axis3 in the _3D part
    let args: Vec<Val> = match (e.part("CARTESIAN_TRANSFORMATION_OPERATOR"), e.part("CARTESIAN_TRANSFORMATION_OPERATOR_3D")) {
        (Some(a), Some(b)) => a.iter().chain(b).cloned().collect(),
        (None, Some(b)) => b.clone(),
        _ => return None,
    };
    let i = args.iter().position(|v| v.rf().is_some_and(|r| f.kind(r) == "CARTESIAN_POINT"))?;
    let dir = |k: Option<usize>| k.and_then(|k| args.get(k)).and_then(|v| v.rf()).and_then(|r| f.direction(r));
    let (a1, a2, a3) = (dir(i.checked_sub(2)), dir(i.checked_sub(1)), dir(Some(i + 1 + 1)));
    let s = args.get(i + 1).and_then(|v| v.num()).unwrap_or(1.0);
    if !(s.is_finite() && s > 0.0) {
        return None;
    }
    let z = a3.or_else(|| a1.zip(a2).map(|(a, b)| a.cross(b)).filter(|n| n.norm() > 1e-9).map(|n| n.normalized())).unwrap_or(Vec3::Z);
    let fr = super::Frame::new(Vec3::ZERO, z, a1);
    // axis2 only chooses the side: opposite z x x it makes a mirror image
    let y = if a2.is_some_and(|a| a.dot(fr.y) < 0.0) { -fr.y } else { fr.y };
    Some(Placement { x: fr.x * s, y: y * s, z: fr.z * s, t: f.point_raw(args[i].rf()?)? * scale })
}

/// Entities reachable from `start` without entering another representation.
/// Mapped items are reported to `mapped` and not followed.
pub(crate) fn reach(f: &StepFile, start: impl IntoIterator<Item = u64>, mapped: &mut Vec<u64>) -> HashSet<u64> {
    let mut seen = HashSet::new();
    let mut stack: Vec<u64> = start.into_iter().collect();
    while let Some(id) = stack.pop() {
        let Some(e) = f.get(id) else { continue };
        if f.representation(id).is_some() || e.has("REPRESENTATION_MAP") || !seen.insert(id) {
            continue;
        }
        if e.has("MAPPED_ITEM") {
            mapped.push(id);
            continue;
        }
        for (_, args) in &e.parts {
            args.iter().for_each(|v| v.each_ref(&mut |r| stack.push(r)));
        }
    }
    seen
}

fn find(p: &mut [usize], mut i: usize) -> usize {
    while p[i] != i {
        p[i] = p[p[i]];
        i = p[i];
    }
    i
}

/// Read the assembly structure; `None` when the file places nothing, so
/// every shape is already where it belongs.
pub(crate) fn read(f: &StepFile) -> Result<Option<Assembly>, String> {
    let mut notes = Vec::new();
    let transforms = f.ids_of("REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION");
    // occurrences: relationship -> (parent, child) product definitions
    let mut occurrence: HashMap<u64, (u64, u64)> = HashMap::new();
    let mut higher_usage: HashSet<u64> = HashSet::new();
    let mut positioned: HashSet<u64> = HashSet::new();
    for id in f.ids_of("CONTEXT_DEPENDENT_SHAPE_REPRESENTATION") {
        let Some(a) = f.part(id, "CONTEXT_DEPENDENT_SHAPE_REPRESENTATION") else { continue };
        let (Some(rel), Some(pds)) = (a.first().and_then(|v| v.rf()), a.get(1).and_then(|v| v.rf())) else { continue };
        let Some(usage) = f.part(pds, "PRODUCT_DEFINITION_SHAPE").and_then(|a| a.get(2)).and_then(|v| v.rf()) else { continue };
        positioned.insert(usage);
        if f.kind(usage) == "SPECIFIED_HIGHER_USAGE_OCCURRENCE" {
            // restates an occurrence of a deeper part, seen from the top
            higher_usage.insert(rel);
        } else if let Some(u) = f.part(usage, "NEXT_ASSEMBLY_USAGE_OCCURRENCE") {
            if let (Some(p), Some(c)) = (u.get(3).and_then(|v| v.rf()), u.get(4).and_then(|v| v.rf())) {
                occurrence.insert(rel, (p, c));
            }
        }
    }
    let maps = f.ids_of("MAPPED_ITEM");
    let unplaced = if maps.is_empty() { f.ids_of("NEXT_ASSEMBLY_USAGE_OCCURRENCE").into_iter().filter(|u| !positioned.contains(u)).count() } else { 0 };
    if unplaced > 0 {
        notes.push(format!("{unplaced} assembly component(s) have no position in the file; left at their own origin"));
    }
    if transforms.is_empty() && maps.is_empty() {
        return Ok((!notes.is_empty()).then(|| Assembly { places: vec![], linked: vec![], owners: HashMap::new(), notes }));
    }

    // representations of shape, plus whatever the relationships and maps use
    // (presentation representations also reach the solids, through styles)
    let shape = |id: u64| f.get(id).is_some_and(|e| e.parts.iter().any(|(n, _)| n.ends_with("SHAPE_REPRESENTATION") && n != "CONTEXT_DEPENDENT_SHAPE_REPRESENTATION"));
    let plain: Vec<(u64, u64)> = ["SHAPE_REPRESENTATION_RELATIONSHIP", "REPRESENTATION_RELATIONSHIP"]
        .iter()
        .flat_map(|k| f.ids_of(k))
        .filter(|id| !f.get(*id).is_some_and(|e| e.has("REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION")))
        .filter_map(|id| related(f, id))
        .collect();
    let map_of = |id: u64| -> Option<(u64, u64, u64)> {
        let a = f.part(id, "MAPPED_ITEM")?;
        let m = f.part(a.get(1)?.rf()?, "REPRESENTATION_MAP")?;
        Some((m.first()?.rf()?, m.get(1)?.rf()?, a.get(2)?.rf()?))
    };
    let mut reps: Vec<u64> = f.ids().into_iter().filter(|&id| shape(id)).collect();
    reps.extend(transforms.iter().filter_map(|&id| related(f, id)).chain(plain.iter().copied()).flat_map(|(a, b)| [a, b]));
    reps.extend(maps.iter().filter_map(|&id| map_of(id)).map(|m| m.1));
    reps.retain(|&id| f.representation(id).is_some());
    reps.sort_unstable();
    reps.dedup();
    let index: HashMap<u64, usize> = reps.iter().enumerate().map(|(i, &r)| (r, i)).collect();
    let mut parent: Vec<usize> = (0..reps.len()).collect();
    for (a, b) in plain {
        if let (Some(&a), Some(&b)) = (index.get(&a), index.get(&b)) {
            let (a, b) = (find(&mut parent, a), find(&mut parent, b));
            parent[a.max(b)] = a.min(b);
        }
    }
    let node: HashMap<u64, usize> = reps.iter().enumerate().map(|(i, &r)| (r, find(&mut parent, i))).collect();
    let mut items: Vec<HashSet<u64>> = vec![HashSet::new(); reps.len()];
    for &r in &reps {
        items[node[&r]].extend(f.representation(r).map(|(items, _)| items).unwrap_or_default());
    }

    let mut products: HashMap<u64, HashSet<usize>> = HashMap::new();
    for id in f.ids_of("SHAPE_DEFINITION_REPRESENTATION") {
        let Some(a) = f.part(id, "SHAPE_DEFINITION_REPRESENTATION") else { continue };
        let pd = a.first().and_then(|v| v.rf()).and_then(|p| f.part(p, "PRODUCT_DEFINITION_SHAPE")).and_then(|p| p.get(2)).and_then(|v| v.rf());
        if let (Some(pd), Some(n)) = (pd, a.get(1).and_then(|v| v.rf()).and_then(|r| node.get(&r))) {
            products.entry(pd).or_default().insert(*n);
        }
    }

    let mut edges: Vec<Edge> = Vec::new();
    let mut unread = 0;
    for &id in transforms.iter().filter(|id| !higher_usage.contains(id)) {
        let edge = (|| {
            let (r1, r2) = related(f, id)?;
            let (n1, n2) = (*node.get(&r1)?, *node.get(&r2)?);
            let op = f.part(id, "REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION")?.first()?.rf()?;
            // the map from the coordinates of r1 to those of r2
            let map = if let Some(a) = f.part(op, "ITEM_DEFINED_TRANSFORMATION") {
                let (mut i1, mut i2) = (a.get(2)?.rf()?, a.get(3)?.rf()?);
                let (own1, own2) = (items[n1].contains(&i1), items[n2].contains(&i2));
                if !(own1 && own2) && items[n1].contains(&i2) && items[n2].contains(&i1) {
                    std::mem::swap(&mut i1, &mut i2);
                }
                placement(f, i2, f.scale_of(r2))?.after(&placement(f, i1, f.scale_of(r1))?.inverse()?)
            } else {
                placement(f, op, f.scale_of(r2))?
            };
            // the part is r1 and the assembly r2, unless the occurrence says otherwise
            let is = |pd: u64, n: usize| products.get(&pd).is_some_and(|s| s.contains(&n));
            let reversed = occurrence.get(&id).is_some_and(|&(asm, part)| is(asm, n1) && is(part, n2) && !(is(asm, n2) && is(part, n1)));
            Some(if reversed { Edge { parent: n1, child: n2, place: map.inverse()? } } else { Edge { parent: n2, child: n1, place: map } })
        })();
        match edge {
            Some(e) if e.parent != e.child => edges.push(e),
            _ => unread += 1,
        }
    }

    let mut owners: HashMap<u64, Vec<u32>> = HashMap::new();
    let mut nodes: Vec<usize> = node.values().copied().collect();
    nodes.sort_unstable();
    nodes.dedup();
    for &n in &nodes {
        let mut mapped = Vec::new();
        for id in reach(f, items[n].iter().copied(), &mut mapped) {
            owners.entry(id).or_default().push(n as u32);
        }
        mapped.sort_unstable();
        for id in mapped {
            let edge = (|| {
                let (origin, rep, target) = map_of(id)?;
                let from = placement(f, origin, f.scale_of(rep))?.inverse()?;
                Some(Edge { parent: n, child: *node.get(&rep)?, place: placement(f, target, f.scale_of(id))?.after(&from) })
            })();
            match edge {
                Some(e) if e.parent != e.child => edges.push(e),
                _ => unread += 1,
            }
        }
    }
    if unread > 0 {
        notes.push(format!("{unread} part position(s) could not be read; check where the parts are"));
    }

    // every path from a root is one occurrence
    let mut linked = vec![false; reps.len()];
    let mut placed = vec![false; reps.len()];
    let mut children: Vec<Vec<usize>> = vec![vec![]; reps.len()];
    for (k, e) in edges.iter().enumerate() {
        linked[e.parent] = true;
        linked[e.child] = true;
        placed[e.child] = true;
        children[e.parent].push(k);
    }
    let mut places: Vec<Vec<Placement>> = vec![vec![]; reps.len()];
    let mut count = 0;
    let mut cyclic = false;
    let mut walk = |root: usize, places: &mut Vec<Vec<Placement>>| -> Result<(), String> {
        let mut stack = vec![(root, Placement::IDENTITY, 0)];
        while let Some((n, at, depth)) = stack.pop() {
            count += 1;
            if count > MAX_INSTANCES {
                return Err(format!("the assembly has more than {MAX_INSTANCES} placed parts; export only the outer shape"));
            }
            places[n].push(at);
            for &k in children[n].iter().rev() {
                if depth >= MAX_DEPTH {
                    cyclic = true;
                } else {
                    stack.push((edges[k].child, at.after(&edges[k].place), depth + 1));
                }
            }
        }
        Ok(())
    };
    for &n in nodes.iter().filter(|&&n| !placed[n]) {
        walk(n, &mut places)?;
    }
    if let Some(&n) = nodes.iter().find(|&&n| places[n].is_empty()) {
        return Err(format!("the assembly contains itself (representation #{})", reps[n]));
    }
    if cyclic {
        return Err(format!("the assembly is nested more than {MAX_DEPTH} deep"));
    }
    Ok(Some(Assembly { places, linked, owners, notes }))
}

impl Assembly {
    /// Nodes that own an entity.  A representation outside the assembly that
    /// lists the same solid (a property's, say) does not count beside one in it.
    pub(crate) fn owners(&self, id: u64) -> Vec<u32> {
        let all = self.owners.get(&id).cloned().unwrap_or_default();
        let linked: Vec<u32> = all.iter().copied().filter(|&n| self.linked[n as usize]).collect();
        if linked.is_empty() {
            all
        } else {
            linked
        }
    }

    /// Placements of the parts owned by `owners`, coincident copies dropped;
    /// geometry outside every representation stays where it is.
    pub(crate) fn placements(&self, owners: &[u32]) -> (Vec<Placement>, usize) {
        let mut out: Vec<Placement> = Vec::new();
        let mut copies = 0;
        for p in owners.iter().flat_map(|&n| &self.places[n as usize]) {
            if out.iter().any(|q| q.same(p)) {
                copies += 1;
            } else {
                out.push(*p);
            }
        }
        if out.is_empty() {
            out.push(Placement::IDENTITY);
        }
        (out, copies)
    }

    /// Whether the file places anything (notes alone do not).
    pub(crate) fn places_parts(&self) -> bool {
        self.linked.iter().any(|&l| l)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn placement_algebra() {
        let p = Placement { x: Vec3::Y * 2.0, y: Vec3::X * 2.0, z: Vec3::Z * 2.0, t: Vec3::new(1.0, -2.0, 3.0) };
        assert!(p.mirrors());
        let q = p.inverse().unwrap();
        assert!(q.after(&p).same(&Placement::IDENTITY) && p.after(&q).same(&Placement::IDENTITY));
        let v = Vec3::new(0.3, 0.7, -1.1);
        assert!((p.after(&p).apply(v) - p.apply(p.apply(v))).norm() < 1e-14);
        assert!(Placement { z: Vec3::ZERO, ..p }.inverse().is_none());
    }
}
