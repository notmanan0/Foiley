//! ISO 10303-21 (STEP physical file) reader: the DATA section as a map of
//! entities, plus typed accessors for the geometric primitives (points,
//! directions, vectors, placements) with the length unit of their
//! representation applied.

use super::surfaces::Frame;
use foiley_core::Vec3;
use std::collections::HashMap;

/// One parameter value of an entity.
#[derive(Clone, Debug)]
pub enum Val {
    Ref(u64),
    Num(f64),
    Str(String),
    Enum(String),
    List(Vec<Val>),
    Typed(String, Box<Val>),
    Unset,
}

impl Val {
    pub fn list(&self) -> Option<&[Val]> {
        match self {
            Val::List(v) => Some(v),
            _ => None,
        }
    }
    pub fn num(&self) -> Option<f64> {
        match self {
            Val::Num(x) => Some(*x),
            Val::Typed(_, v) => v.num(),
            _ => None,
        }
    }
    pub fn rf(&self) -> Option<u64> {
        match self {
            Val::Ref(r) => Some(*r),
            _ => None,
        }
    }
    /// `.T.` / `.F.` (None for anything else).
    pub fn boolean(&self) -> Option<bool> {
        match self {
            Val::Enum(e) if e == "T" => Some(true),
            Val::Enum(e) if e == "F" => Some(false),
            _ => None,
        }
    }
    pub fn enumeration(&self) -> Option<&str> {
        match self {
            Val::Enum(e) => Some(e),
            _ => None,
        }
    }
    pub fn string(&self) -> Option<&str> {
        match self {
            Val::Str(s) => Some(s),
            _ => None,
        }
    }
    /// All references in a list.
    pub fn refs(&self) -> Vec<u64> {
        self.list().map(|l| l.iter().filter_map(|v| v.rf()).collect()).unwrap_or_default()
    }
    /// Call `f` on every reference in the value, at any depth.
    pub fn each_ref(&self, f: &mut impl FnMut(u64)) {
        match self {
            Val::Ref(r) => f(*r),
            Val::List(l) => l.iter().for_each(|v| v.each_ref(f)),
            Val::Typed(_, v) => v.each_ref(f),
            _ => {}
        }
    }
}

/// One entity instance: simple (one part) or complex (several parts).
#[derive(Clone, Debug)]
pub struct Ent {
    pub parts: Vec<(String, Vec<Val>)>,
}

impl Ent {
    pub fn part(&self, name: &str) -> Option<&Vec<Val>> {
        self.parts.iter().find(|p| p.0 == name).map(|p| &p.1)
    }
    /// The first (for simple instances, the only) type name.
    pub fn kind(&self) -> &str {
        self.parts.first().map(|p| p.0.as_str()).unwrap_or("")
    }
    pub fn has(&self, name: &str) -> bool {
        self.parts.iter().any(|p| p.0 == name)
    }
}

/// Deepest nesting of lists and typed values that is read (real files need
/// about five levels).
const MAX_DEPTH: usize = 64;

struct Lexer<'a> {
    s: &'a [u8],
    i: usize,
    depth: usize,
}

impl<'a> Lexer<'a> {
    fn ws(&mut self) {
        loop {
            while self.i < self.s.len() && self.s[self.i].is_ascii_whitespace() {
                self.i += 1;
            }
            if self.i < self.s.len() && self.s[self.i..].starts_with(b"/*") {
                match self.s[self.i + 2..].windows(2).position(|w| w == b"*/") {
                    Some(k) => self.i += k + 4,
                    None => self.i = self.s.len(),
                }
            } else {
                break;
            }
        }
    }
    fn peek(&mut self) -> u8 {
        self.ws();
        *self.s.get(self.i).unwrap_or(&0)
    }
    fn ident(&mut self) -> String {
        self.ws();
        let st = self.i;
        while self.i < self.s.len() && (self.s[self.i].is_ascii_alphanumeric() || self.s[self.i] == b'_') {
            self.i += 1;
        }
        String::from_utf8_lossy(&self.s[st..self.i]).to_uppercase()
    }
    fn expect(&mut self, c: u8) -> Result<(), String> {
        if self.peek() == c {
            self.i += 1;
            Ok(())
        } else {
            Err(format!("STEP: expected '{}' at byte {}", c as char, self.i))
        }
    }
    fn value(&mut self) -> Result<Val, String> {
        if self.depth >= MAX_DEPTH {
            return Err(format!("STEP: lists nested more than {MAX_DEPTH} deep at byte {}", self.i));
        }
        self.depth += 1;
        let v = self.value_here();
        self.depth -= 1;
        v
    }
    fn value_here(&mut self) -> Result<Val, String> {
        match self.peek() {
            b'#' => {
                self.i += 1;
                let st = self.i;
                while self.i < self.s.len() && self.s[self.i].is_ascii_digit() {
                    self.i += 1;
                }
                std::str::from_utf8(&self.s[st..self.i]).ok().and_then(|t| t.parse().ok()).map(Val::Ref).ok_or_else(|| format!("STEP: bad reference at byte {st}"))
            }
            b'\'' => {
                self.i += 1;
                let mut out = Vec::new();
                while self.i < self.s.len() {
                    if self.s[self.i] == b'\'' {
                        if self.s.get(self.i + 1) == Some(&b'\'') {
                            out.push(b'\'');
                            self.i += 2;
                            continue;
                        }
                        self.i += 1;
                        break;
                    }
                    out.push(self.s[self.i]);
                    self.i += 1;
                }
                Ok(Val::Str(String::from_utf8_lossy(&out).to_string()))
            }
            b'.' => {
                self.i += 1;
                let st = self.i;
                while self.i < self.s.len() && self.s[self.i] != b'.' {
                    self.i += 1;
                }
                let e = String::from_utf8_lossy(&self.s[st..self.i]).to_uppercase();
                self.i += 1;
                Ok(Val::Enum(e))
            }
            b'(' => {
                self.i += 1;
                let mut v = Vec::new();
                if self.peek() == b')' {
                    self.i += 1;
                    return Ok(Val::List(v));
                }
                loop {
                    v.push(self.value()?);
                    match self.peek() {
                        b',' => self.i += 1,
                        b')' => {
                            self.i += 1;
                            break;
                        }
                        _ => return Err(format!("STEP: bad list at byte {}", self.i)),
                    }
                }
                Ok(Val::List(v))
            }
            b'$' | b'*' => {
                self.i += 1;
                Ok(Val::Unset)
            }
            b'"' => {
                // binary literal: skip
                self.i += 1;
                while self.i < self.s.len() && self.s[self.i] != b'"' {
                    self.i += 1;
                }
                self.i += 1;
                Ok(Val::Unset)
            }
            c if c == b'-' || c == b'+' || c.is_ascii_digit() => {
                let st = self.i;
                self.i += 1;
                while self.i < self.s.len() && (self.s[self.i].is_ascii_digit() || matches!(self.s[self.i], b'.' | b'E' | b'e' | b'-' | b'+')) {
                    self.i += 1;
                }
                let t = std::str::from_utf8(&self.s[st..self.i]).unwrap_or("0");
                let t = if t.ends_with('.') { format!("{t}0") } else { t.replace(".E", ".0E").replace(".e", ".0e") };
                t.parse::<f64>().map(Val::Num).map_err(|_| format!("STEP: bad number '{t}'"))
            }
            c if c.is_ascii_alphabetic() => {
                let name = self.ident();
                self.expect(b'(')?;
                self.i -= 1;
                let v = self.value()?;
                // typed parameter: NAME(value)
                let inner = match v {
                    Val::List(mut l) if l.len() == 1 => l.pop().unwrap(),
                    other => other,
                };
                Ok(Val::Typed(name, Box::new(inner)))
            }
            _ => Err(format!("STEP: unexpected character at byte {}", self.i)),
        }
    }
    fn args(&mut self) -> Result<Vec<Val>, String> {
        match self.value()? {
            Val::List(v) => Ok(v),
            _ => Err("STEP: expected an argument list".into()),
        }
    }
}

/// A parsed STEP file.
pub struct StepFile {
    ents: HashMap<u64, Ent>,
    /// metres per file length unit (the first one declared)
    pub length_scale: f64,
    /// radians per file plane-angle unit
    pub angle_scale: f64,
    /// the file declares a length unit
    pub has_length_unit: bool,
    /// (length, angle) scales of the entities of representations whose units
    /// differ from the two above
    local: HashMap<u64, (f64, f64)>,
    /// records that others refer to and that are not in the file: how many,
    /// and the lowest number
    pub missing: Option<(usize, u64)>,
}

/// Start of the records of the first DATA section at or after byte `from`:
/// `DATA;`, or `DATA('name',('schema'));` in edition 3 files.
fn data_section(text: &str, from: usize) -> Option<usize> {
    text[from..].match_indices("DATA").map(|(k, _)| from + k).find_map(|k| {
        if text[..k].ends_with(|c: char| c.is_ascii_alphanumeric() || c == '_') {
            return None;
        }
        let mut lx = Lexer { s: text.as_bytes(), i: k + 4, depth: 0 };
        if lx.peek() == b'(' {
            lx.value().ok()?;
        }
        lx.expect(b';').ok().map(|()| lx.i)
    })
}

impl StepFile {
    pub fn parse(text: &str) -> Result<StepFile, String> {
        let mut map = HashMap::new();
        let mut start = data_section(text, 0).ok_or("not a STEP file (no DATA section)")?;
        loop {
            let end = Self::parse_section(text, start, &mut map)?;
            match data_section(text, end) {
                Some(next) => start = next,
                None => break,
            }
        }
        Self::resolve(map)
    }

    /// Read the records from byte `start` to the end of their section, whose
    /// position is returned.
    fn parse_section(text: &str, start: usize, map: &mut HashMap<u64, Ent>) -> Result<usize, String> {
        let mut lx = Lexer { s: text.as_bytes(), i: start, depth: 0 };
        loop {
            lx.ws();
            if lx.i >= lx.s.len() {
                return Err("the STEP file is cut off: its DATA section has no end (ENDSEC)".into());
            }
            if lx.s[lx.i..].starts_with(b"ENDSEC") {
                return Ok(lx.i);
            }
            if lx.peek() != b'#' {
                // skip to the next statement
                while lx.i < lx.s.len() && lx.s[lx.i] != b';' {
                    lx.i += 1;
                }
                lx.i += 1;
                continue;
            }
            let id = match lx.value()? {
                Val::Ref(r) => r,
                _ => return Err(format!("STEP: bad entity id at byte {}", lx.i)),
            };
            lx.expect(b'=')?;
            let mut parts = Vec::new();
            if lx.peek() == b'(' {
                lx.i += 1;
                while lx.peek() != b')' {
                    let name = lx.ident();
                    if name.is_empty() {
                        return Err(format!("STEP: bad complex entity #{id}"));
                    }
                    parts.push((name, lx.args()?));
                }
                lx.i += 1;
            } else {
                let name = lx.ident();
                parts.push((name, lx.args()?));
            }
            lx.expect(b';')?;
            map.insert(id, Ent { parts });
        }
    }

    /// Find the units and the missing records.
    fn resolve(map: HashMap<u64, Ent>) -> Result<StepFile, String> {
        let mut missing = std::collections::BTreeSet::new();
        for (_, args) in map.values().flat_map(|e| &e.parts) {
            args.iter().for_each(|v| {
                v.each_ref(&mut |r| {
                    if !map.contains_key(&r) {
                        missing.insert(r);
                    }
                })
            });
        }
        let missing = missing.first().map(|&r| (missing.len(), r));
        let mut f = StepFile { ents: map, length_scale: 1.0, angle_scale: 1.0, has_length_unit: false, local: HashMap::new(), missing };
        let contexts = f.ids_of("GLOBAL_UNIT_ASSIGNED_CONTEXT");
        let length = contexts.iter().find_map(|&c| f.unit_scale(c, "LENGTH_UNIT"));
        f.has_length_unit = length.is_some();
        f.length_scale = length.unwrap_or(1.0);
        f.angle_scale = contexts.iter().find_map(|&c| f.unit_scale(c, "PLANE_ANGLE_UNIT")).unwrap_or(1.0);
        f.read_local_units(&contexts);
        Ok(f)
    }

    /// Record the entities of the representations that use other units.
    fn read_local_units(&mut self, contexts: &[u64]) {
        let file = (self.length_scale, self.angle_scale);
        let other: HashMap<u64, (f64, f64)> = contexts
            .iter()
            .map(|&c| (c, (self.unit_scale(c, "LENGTH_UNIT").unwrap_or(file.0), self.unit_scale(c, "PLANE_ANGLE_UNIT").unwrap_or(file.1))))
            .filter(|(_, u)| *u != file)
            .collect();
        if other.is_empty() {
            return;
        }
        for id in self.ids() {
            let Some((items, ctx)) = self.representation(id) else { continue };
            let Some(&units) = other.get(&ctx) else { continue };
            self.local.insert(id, units);
            for e in super::assembly::reach(self, items, &mut vec![]) {
                self.local.insert(e, units);
            }
        }
    }

    /// Read the coordinates as `metres` per unit whatever the file declares
    /// (parts in other units keep their ratio to the first one).
    pub fn override_length_unit(&mut self, metres: f64) {
        let k = metres / self.length_scale;
        self.length_scale = metres;
        self.local.values_mut().for_each(|u| u.0 *= k);
    }

    /// Items and context of a representation (None for other entities).
    pub fn representation(&self, id: u64) -> Option<(Vec<u64>, u64)> {
        let e = self.get(id)?;
        e.parts.iter().filter(|(n, _)| n.ends_with("REPRESENTATION")).find_map(|(_, a)| {
            a.get(1)?.list()?;
            Some((a[1].refs(), a.get(2)?.rf()?))
        })
    }
    /// Metres per length unit of entity `id` (a representation or anything in one).
    pub fn scale_of(&self, id: u64) -> f64 {
        self.local.get(&id).map_or(self.length_scale, |u| u.0)
    }
    /// Radians per plane-angle unit of entity `id`.
    pub fn angle_of(&self, id: u64) -> f64 {
        self.local.get(&id).map_or(self.angle_scale, |u| u.1)
    }

    pub fn get(&self, id: u64) -> Option<&Ent> {
        self.ents.get(&id)
    }
    pub fn len(&self) -> usize {
        self.ents.len()
    }
    pub fn is_empty(&self) -> bool {
        self.ents.is_empty()
    }
    /// Entity ids in increasing order.
    pub fn ids(&self) -> Vec<u64> {
        let mut v: Vec<u64> = self.ents.keys().copied().collect();
        v.sort_unstable();
        v
    }
    /// Ids of every entity that has a part `name`, in increasing order.
    pub fn ids_of(&self, name: &str) -> Vec<u64> {
        let mut v: Vec<u64> = self.ents.iter().filter(|(_, e)| e.has(name)).map(|(k, _)| *k).collect();
        v.sort_unstable();
        v
    }
    /// The arguments of part `name` of entity `id`.
    pub fn part(&self, id: u64, name: &str) -> Option<&Vec<Val>> {
        self.get(id)?.part(name)
    }
    pub fn kind(&self, id: u64) -> &str {
        self.get(id).map(|e| e.kind()).unwrap_or("")
    }

    /// CARTESIAN_POINT in metres (missing coordinates are 0).
    pub fn point(&self, id: u64) -> Option<Vec3> {
        Some(self.point_raw(id)? * self.scale_of(id))
    }
    /// CARTESIAN_POINT as raw coordinates (parameter space: no unit applied).
    pub fn point_raw(&self, id: u64) -> Option<Vec3> {
        let c = self.part(id, "CARTESIAN_POINT")?.get(1)?.list()?;
        Some(Vec3::new(c.first()?.num()?, c.get(1).and_then(|v| v.num()).unwrap_or(0.0), c.get(2).and_then(|v| v.num()).unwrap_or(0.0)))
    }
    /// DIRECTION, normalised.
    pub fn direction(&self, id: u64) -> Option<Vec3> {
        let c = self.part(id, "DIRECTION")?.get(1)?.list()?;
        let d = Vec3::new(c.first()?.num()?, c.get(1).and_then(|v| v.num()).unwrap_or(0.0), c.get(2).and_then(|v| v.num()).unwrap_or(0.0));
        let n = d.norm();
        (n > 0.0 && n.is_finite()).then(|| d / n)
    }
    /// VECTOR (direction times magnitude); `length` applies the length unit.
    pub fn vector(&self, id: u64, length: bool) -> Option<Vec3> {
        let a = self.part(id, "VECTOR")?;
        let d = self.direction(a.get(1)?.rf()?)?;
        let m = a.get(2)?.num()?;
        Some(d * (m * if length { self.scale_of(id) } else { 1.0 }))
    }
    /// AXIS2_PLACEMENT_3D as an orthonormal frame, origin in metres.
    pub fn axis2(&self, id: u64) -> Option<Frame> {
        self.axis2_scaled(id, self.scale_of(id))
    }
    /// AXIS2_PLACEMENT_3D or _2D with its origin multiplied by `scale`
    /// (1 in parameter space).
    pub fn axis2_scaled(&self, id: u64, scale: f64) -> Option<Frame> {
        let e = self.get(id)?;
        let dir = |v: Option<&Val>| v.and_then(|v| v.rf()).and_then(|r| self.direction(r));
        let (a, z, x) = if let Some(a) = e.part("AXIS2_PLACEMENT_3D") {
            (a, dir(a.get(2)).unwrap_or(Vec3::Z), dir(a.get(3)))
        } else {
            let a = e.part("AXIS2_PLACEMENT_2D")?;
            (a, Vec3::Z, dir(a.get(2)))
        };
        Some(Frame::new(self.point_raw(a.get(1)?.rf()?)? * scale, z, x))
    }
    /// AXIS1_PLACEMENT: (location, unit axis).
    pub fn axis1(&self, id: u64) -> Option<(Vec3, Vec3)> {
        let a = self.part(id, "AXIS1_PLACEMENT")?;
        let o = self.point(a.get(1)?.rf()?)?;
        let z = a.get(2).and_then(|v| v.rf()).and_then(|r| self.direction(r)).unwrap_or(Vec3::Z);
        Some((o, z))
    }

    /// Scale of the unit of kind `what` (LENGTH_UNIT / PLANE_ANGLE_UNIT)
    /// declared in the context `id`.
    fn unit_scale(&self, id: u64, what: &str) -> Option<f64> {
        let units = self.part(id, "GLOBAL_UNIT_ASSIGNED_CONTEXT")?.first()?.refs();
        units.into_iter().filter(|&u| self.get(u).is_some_and(|e| e.has(what))).find_map(|u| self.unit_of(u, 0))
    }
    fn unit_of(&self, id: u64, depth: usize) -> Option<f64> {
        if depth > 6 {
            return None;
        }
        let e = self.get(id)?;
        if let Some(si) = e.part("SI_UNIT") {
            let pre = match si.first().and_then(|v| v.enumeration()) {
                Some("EXA") => 1e18,
                Some("PETA") => 1e15,
                Some("TERA") => 1e12,
                Some("GIGA") => 1e9,
                Some("MEGA") => 1e6,
                Some("KILO") => 1e3,
                Some("HECTO") => 1e2,
                Some("DECA") => 1e1,
                Some("DECI") => 1e-1,
                Some("CENTI") => 1e-2,
                Some("MILLI") => 1e-3,
                Some("MICRO") => 1e-6,
                Some("NANO") => 1e-9,
                _ => 1.0,
            };
            return Some(pre);
        }
        if let Some(cb) = e.part("CONVERSION_BASED_UNIT") {
            let m = self.get(cb.get(1)?.rf()?)?;
            let a = m.parts.iter().find(|p| p.0.ends_with("MEASURE_WITH_UNIT")).map(|p| &p.1)?;
            let v = a.first()?.num()?;
            let s = self.unit_of(a.get(1)?.rf()?, depth + 1).unwrap_or(1.0);
            return Some(v * s);
        }
        None
    }
}
