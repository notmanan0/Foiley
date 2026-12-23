//! Complete parsers for AVL 3.52 `.avl`, `.mass`, `.run`, and `BFILE` files.

use crate::avl::model::*;
use foiley_core::interp::lerp_table;
use foiley_core::Vec3;
use foiley_foil2d::Foil;
use std::path::Path;

/// The lines of an `.avl` file that hold data, with their numbers.
struct Lines<'a> {
    rows: Vec<(usize, &'a str)>,
    next: usize,
}

impl<'a> Lines<'a> {
    fn new(text: &'a str) -> Self {
        let rows = text.lines().enumerate().map(|(i, l)| (i + 1, strip_comment(l).trim())).filter(|(_, l)| !l.is_empty()).collect();
        Lines { rows, next: 0 }
    }

    fn peek(&self) -> Option<(usize, &'a str)> {
        self.rows.get(self.next).copied()
    }

    /// The next line, which belongs to `what`.
    fn take(&mut self, what: &str) -> Result<(usize, &'a str), String> {
        let row = self.peek().ok_or_else(|| format!("AVL: the file ends inside {what}"))?;
        self.next += 1;
        Ok(row)
    }

    /// The numbers of the next line, at least `n` of them.
    fn numbers(&mut self, n: usize, what: &str) -> Result<Vec<f64>, String> {
        let (at, line) = self.take(what)?;
        let v = nums(line);
        if v.len() < n {
            return Err(format!("AVL line {at}: {what} needs {n} number{}: '{line}'", if n == 1 { "" } else { "s" }));
        }
        Ok(v)
    }
}

/// The block that the keyword lines belong to.
enum Cur {
    None,
    Surface(AvlSurface),
    Body(AvlBody),
}

impl Cur {
    fn surface(&mut self) -> Option<&mut AvlSurface> {
        if let Cur::Surface(s) = self { Some(s) } else { None }
    }
    fn section(&mut self) -> Option<&mut AvlSection> {
        self.surface().and_then(|s| s.sections.last_mut())
    }
    fn body(&mut self) -> Option<&mut AvlBody> {
        if let Cur::Body(b) = self { Some(b) } else { None }
    }
    fn transforms(&mut self) -> Option<&mut Vec<SurfaceTransform>> {
        match self {
            Cur::Surface(s) => Some(&mut s.transforms),
            Cur::Body(b) => Some(&mut b.transforms),
            Cur::None => None,
        }
    }
    fn finish(&mut self, ac: &mut AvlAircraft) {
        match std::mem::replace(self, Cur::None) {
            Cur::Surface(s) => ac.surfaces.push(s),
            Cur::Body(b) => ac.bodies.push(b),
            Cur::None => {}
        }
    }
}

/// AVL scales first and then moves, in whatever order the file has the
/// keywords, and a repeated keyword replaces the one before.
fn set_transform(list: &mut Vec<SurfaceTransform>, t: SurfaceTransform) {
    let rank = |t: &SurfaceTransform| match t {
        SurfaceTransform::Scale(_) => 0,
        SurfaceTransform::Translate(_) => 1,
        SurfaceTransform::AngleDeg(_) => 2,
    };
    list.retain(|old| rank(old) != rank(&t));
    list.push(t);
    list.sort_by_key(rank);
}

/// Parse an AVL `.avl` geometry file from text, optionally resolving adjacent
/// `AFILE` and `BFILE` paths relative to `base_dir`.  Lines that have no
/// effect are listed in [`AvlAircraft::warnings`].
pub fn parse_avl(text: &str, base_dir: Option<&Path>) -> Result<AvlAircraft, String> {
    let mut lines = Lines::new(text);
    if lines.rows.len() < 5 {
        return Err("AVL file too short: missing header lines".into());
    }
    let mut ac = AvlAircraft { name: lines.take("the header")?.1.to_string(), ..Default::default() };
    let mach = lines.take("the header")?.1;
    ac.mach = nums(mach).first().ok_or("AVL header: missing Mach number")?.clamp(0.0, 0.99);
    let sym = lines.numbers(3, "iYsym iZsym Zsym")?;
    ac.iysym = SymFlag::from_i32(sym[0].round() as i32);
    ac.izsym = SymFlag::from_i32(sym[1].round() as i32);
    ac.zsym = sym[2];
    let reference = lines.numbers(3, "Sref Cref Bref")?;
    for (value, (target, name)) in reference.iter().zip([(&mut ac.sref, "Sref"), (&mut ac.cref, "Cref"), (&mut ac.bref, "Bref")]) {
        *target = if *value > 0.0 {
            *value
        } else {
            ac.warnings.push(format!("{name} {value} is not positive: 1 is used"));
            1.0
        };
    }
    let r = lines.numbers(3, "Xref Yref Zref")?;
    ac.ref_xyz = Vec3::new(r[0], r[1], r[2]);
    // the line with CDp is optional
    if let Some((_, line)) = lines.peek().filter(|(_, l)| is_numeric_line(l)) {
        ac.cdp = nums(line)[0];
        lines.next += 1;
    }

    let mut cur = Cur::None;
    let mut next_comp = 1usize;
    while let Some((at, line)) = lines.peek() {
        lines.next += 1;
        // whether the keyword has something to act on here
        let used = match keyword(line).as_str() {
            "SURF" => {
                cur.finish(&mut ac);
                let name = lines.take("SURFACE")?.1.to_string();
                let n = lines.numbers(2, &format!("SURFACE '{name}' (Nchord Cspace)"))?;
                cur = Cur::Surface(AvlSurface {
                    name,
                    nchord: (n[0].round() as usize).max(1),
                    cspace: n[1],
                    // 0: the sections give their own strips
                    nspan: n.get(2).map(|&v| v.round() as usize).filter(|&v| v > 0),
                    sspace: n.get(3).copied(),
                    component: next_comp,
                    ..Default::default()
                });
                next_comp += 1;
                true
            }
            "BODY" => {
                cur.finish(&mut ac);
                let name = lines.take("BODY")?.1.to_string();
                let n = lines.numbers(2, &format!("BODY '{name}' (Nbody Bspace)"))?;
                cur = Cur::Body(AvlBody {
                    name,
                    nbody: (n[0].round() as usize).max(2),
                    bspace: n[1],
                    y_duplicate: None,
                    transforms: Vec::new(),
                    bfile: String::new(),
                    profile: Vec::new(),
                    camber: Vec::new(),
                });
                true
            }
            "COMP" | "INDE" => {
                let v = lines.numbers(1, "COMPONENT")?;
                cur.surface().map(|s| s.component = v[0].round().max(1.0) as usize).is_some()
            }
            "YDUP" => {
                let y = Some(lines.numbers(1, "YDUPLICATE")?[0]);
                match &mut cur {
                    Cur::Surface(s) => s.y_duplicate = y,
                    Cur::Body(b) => b.y_duplicate = y,
                    Cur::None => {}
                }
                !matches!(cur, Cur::None)
            }
            "SCAL" => {
                let n = lines.numbers(3, "SCALE")?;
                cur.transforms().map(|t| set_transform(t, SurfaceTransform::Scale(Vec3::new(n[0], n[1], n[2])))).is_some()
            }
            "TRAN" => {
                let n = lines.numbers(3, "TRANSLATE")?;
                cur.transforms().map(|t| set_transform(t, SurfaceTransform::Translate(Vec3::new(n[0], n[1], n[2])))).is_some()
            }
            "ANGL" | "AINC" => {
                let a = lines.numbers(1, "ANGLE")?[0];
                cur.surface().map(|s| set_transform(&mut s.transforms, SurfaceTransform::AngleDeg(a))).is_some()
            }
            "CORE" => {
                let n = lines.numbers(2, "CORE")?;
                ac.core = [n[0].max(0.0), n[1].max(0.0)];
                if n.get(2).is_some_and(|&v| v != 1.0) {
                    ac.warnings.push(format!("line {at}: the CORE factor of bodies is not used; the velocity inside a body stays that at its radius"));
                }
                true
            }
            "NOWA" => cur.surface().map(|s| s.no_wake = true).is_some(),
            "NOAL" => cur.surface().map(|s| s.no_albe = true).is_some(),
            "NOLO" => cur.surface().map(|s| s.no_load = true).is_some(),
            "CDCL" => {
                let n = lines.numbers(6, "CDCL")?;
                let polar = CdClPolar::new([(n[0], n[1]), (n[2], n[3]), (n[4], n[5])]);
                cur.surface()
                    .map(|s| match s.sections.last_mut() {
                        Some(sec) => sec.cdcl = Some(polar),
                        None => s.cdcl = Some(polar),
                    })
                    .is_some()
            }
            "BFIL" => {
                let (x1, x2) = parse_x1_x2(line);
                let fname = file_name(lines.take("BFILE")?.1);
                match cur.body() {
                    Some(b) => {
                        if let Some(dir) = base_dir {
                            (b.profile, b.camber) = body_shape(&read_near(dir, &fname)?, x1, x2);
                            if b.profile.len() < 2 {
                                return Err(format!("AVL line {at}: no body shape in '{fname}'"));
                            }
                        }
                        b.bfile = fname;
                        true
                    }
                    None => false,
                }
            }
            "BSEC" => {
                let n = lines.numbers(4, "BSECTION (X Y Z radius)")?;
                match cur.body() {
                    Some(b) => {
                        let r = (n[3] * n.get(4).copied().unwrap_or(n[3])).abs().sqrt();
                        if n[1] != 0.0 {
                            ac.warnings.push(format!("line {at}: the Y of a BSECTION is not used; move the body with TRANSLATE"));
                        }
                        b.profile.push((n[0], r));
                        b.camber.push(n[2]);
                        true
                    }
                    None => false,
                }
            }
            "SECT" => {
                let n = lines.numbers(5, "SECTION (Xle Yle Zle Chord Ainc)")?;
                let sec = AvlSection {
                    xle: n[0],
                    yle: n[1],
                    zle: n[2],
                    chord: n[3],
                    ainc_deg: n[4],
                    nspan: n.get(5).map(|&v| v.round() as usize).filter(|&v| v > 0),
                    sspace: n.get(6).copied(),
                    ..Default::default()
                };
                cur.surface().map(|s| s.sections.push(sec)).is_some()
            }
            "NACA" => {
                let (x1, x2) = parse_x1_x2(line);
                let (at, code) = lines.take("NACA")?;
                let code = code.split_whitespace().next().unwrap_or(code).to_string();
                Foil::naca(&code).map_err(|e| format!("AVL line {at}: NACA {code}: {e}"))?;
                cur.section().map(|s| s.foil = SectionFoil::Naca { code, x1, x2 }).is_some()
            }
            "AFIL" => {
                let (x1, x2) = parse_x1_x2(line);
                let fname = file_name(lines.take("AFILE")?.1);
                if let Some(dir) = base_dir.filter(|_| !ac.foil_files.contains_key(&fname)) {
                    let text = read_near(dir, &fname)?;
                    // the reader of foil files knows the usual formats
                    let pts: Vec<(f64, f64)> = match Foil::from_dat(&text, &fname) {
                        Ok(f) => f.x.into_iter().zip(f.y).collect(),
                        Err(_) => parse_coord_block(&text),
                    };
                    if pts.is_empty() {
                        return Err(format!("AVL: no coordinates in '{fname}'"));
                    }
                    ac.foil_files.insert(fname.clone(), pts);
                }
                cur.section().map(|s| s.foil = SectionFoil::File { path: fname, x1, x2 }).is_some()
            }
            "AIRF" => {
                let (x1, x2) = parse_x1_x2(line);
                let mut pts = Vec::new();
                while let Some((_, l)) = lines.peek().filter(|(_, l)| is_numeric_line(l)) {
                    let n = nums(l);
                    if n.len() >= 2 {
                        pts.push((n[0], n[1]));
                    }
                    lines.next += 1;
                }
                cur.section().map(|s| s.foil = SectionFoil::Coords { pts, x1, x2 }).is_some()
            }
            "CLAF" => {
                let v = lines.numbers(1, "CLAF")?[0];
                let inside = v > 0.0 && v < 2.0;
                if !inside {
                    ac.warnings.push(format!("line {at}: CLAF {v} is not between 0 and 2: 1 is used"));
                }
                cur.section().map(|s| s.claf = if inside { v } else { 1.0 }).is_some()
            }
            "CONT" => {
                let (at, text) = lines.take("CONTROL")?;
                let (name, n) = named_numbers(text);
                if n.len() < 2 {
                    return Err(format!("AVL line {at}: CONTROL needs a name, a gain and a hinge position: '{text}'"));
                }
                let v = |i: usize| n.get(i).copied();
                let hinge_vec = Vec3::new(v(2).unwrap_or(0.0), v(3).unwrap_or(0.0), v(4).unwrap_or(0.0));
                let control = ControlSpec { name, gain: n[0], x_hinge: n[1], hinge_vec, sgn_dup: v(5).unwrap_or(1.0) };
                cur.section().map(|s| s.controls.push(control)).is_some()
            }
            "DESI" => {
                let (name, n) = named_numbers(lines.take("DESIGN")?.1);
                let weight = n.first().copied().unwrap_or(1.0);
                cur.section().map(|s| s.designs.push(DesignVar { name, weight })).is_some()
            }
            _ => {
                ac.warnings.push(format!("line {at} ignored: '{line}'"));
                true
            }
        };
        if !used {
            ac.warnings.push(format!("line {at} ignored: {} has nothing to act on here", line.split_whitespace().next().unwrap_or(line)));
        }
    }
    cur.finish(&mut ac);
    for b in &mut ac.bodies {
        if b.profile.len() < 2 {
            if b.bfile.is_empty() {
                ac.warnings.push(format!("BODY '{}' has no shape (BFILE or BSECTION) and is left out", b.name));
            }
            continue;
        }
        // from the nose to the tail
        if b.profile[0].0 > b.profile[b.profile.len() - 1].0 {
            b.profile.reverse();
            b.camber.reverse();
        }
    }
    Ok(ac)
}

/// Read a file an `.avl` refers to.  A missing one is an error: the section
/// would silently lose its camber, or the body its shape.
fn read_near(dir: &Path, name: &str) -> Result<String, String> {
    let path = dir.join(name);
    std::fs::read_to_string(&path).map_err(|e| format!("AVL: {}: {e}", path.display()))
}

/// Parse an AVL `BFILE` body coordinate file into sorted `(x, radius)` stations.
pub fn parse_bfile(text: &str) -> Vec<(f64, f64)> {
    body_shape(text, 0.0, 1.0).0
}

/// Stations `(x, radius)` and the heights of the centreline of the body in a
/// `BFILE`, between the fractions `x1` and `x2` of its length.  The file has
/// the side view as an airfoil contour, or the radius along the axis.
fn body_shape(text: &str, x1: f64, x2: f64) -> (Vec<(f64, f64)>, Vec<f64>) {
    let pts = parse_coord_block(text);
    let Some(nose) = (0..pts.len()).min_by(|&a, &b| pts[a].0.total_cmp(&pts[b].0)) else {
        return (Vec::new(), Vec::new());
    };
    let side = |part: &[(f64, f64)]| -> (Vec<f64>, Vec<f64>) {
        let mut p = part.to_vec();
        p.sort_by(|a, b| a.0.total_cmp(&b.0));
        p.into_iter().unzip()
    };
    let whole = nose == 0 || nose + 1 == pts.len();
    let first = side(if whole { &pts } else { &pts[..=nose] });
    let second = if whole { (first.0.clone(), first.1.iter().map(|z| -z).collect()) } else { side(&pts[nose..]) };
    let start = pts[nose].0;
    let length = pts.iter().map(|p| p.0).fold(start, f64::max) - start;
    let lo = x1.clamp(0.0, 0.99);
    let hi = x2.clamp(lo + 1e-4, 1.0);
    const N: usize = 50;
    (0..=N)
        .map(|k| {
            // closer together at the round ends
            let t = 0.5 * (1.0 - (std::f64::consts::PI * k as f64 / N as f64).cos());
            let x = start + (lo + t * (hi - lo)) * length;
            let (a, b) = (lerp_table(&first.0, &first.1, x), lerp_table(&second.0, &second.1, x));
            ((x, 0.5 * (a - b).abs()), 0.5 * (a + b))
        })
        .unzip()
}

/// Parse an AVL `.mass` file with `Lunit`, `Munit`, `Tunit`, `g`, `rho`, and mass items.
/// Lines starting with `*` and `+` hold factors and offsets for the columns of
/// the items below them.
pub fn parse_mass(text: &str) -> Result<MassModel, String> {
    let mut model = MassModel::default();
    let (mut factor, mut offset) = ([1.0f64; 10], [0.0f64; 10]);
    for (at, raw) in text.lines().enumerate() {
        let line = strip_comment(raw).trim();
        if line.is_empty() {
            continue;
        }
        if let Some((key, value)) = line.split_once('=') {
            let target = match key.trim().to_ascii_uppercase().as_str() {
                "LUNIT" => Some(&mut model.lunit),
                "MUNIT" => Some(&mut model.munit),
                "TUNIT" => Some(&mut model.tunit),
                "G" => Some(&mut model.gravity),
                "RHO" => Some(&mut model.density),
                _ => None,
            };
            match (target, nums(value).first()) {
                (Some(t), Some(&v)) => *t = v,
                _ => model.warnings.push(format!("line {} ignored: '{line}'", at + 1)),
            }
            continue;
        }
        if let Some(rest) = line.strip_prefix(['*', '+']) {
            let row = if line.starts_with('*') { &mut factor } else { &mut offset };
            for (r, v) in row.iter_mut().zip(nums(rest)) {
                *r = v;
            }
            continue;
        }
        let n = nums(line);
        if n.len() < 4 {
            model.warnings.push(format!("line {} ignored: '{line}'", at + 1));
            continue;
        }
        let v: [f64; 10] = std::array::from_fn(|k| factor[k] * n.get(k).copied().unwrap_or(0.0) + offset[k]);
        let comment = raw.find(['!', '#']).map(|i| raw[i + 1..].trim()).filter(|s| !s.is_empty());
        let name = comment.map_or_else(|| format!("item_{}", model.items.len() + 1), str::to_string);
        model.items.push(MassItem {
            name,
            mass: v[0],
            xyz: Vec3::new(v[1], v[2], v[3]),
            ixx: v[4],
            iyy: v[5],
            izz: v[6],
            ixy: v[7],
            ixz: v[8],
            iyz: v[9],
        });
    }
    Ok(model)
}

/// Parse an AVL `.run` file containing one or more run cases.
pub fn parse_run(text: &str) -> Result<Vec<RunCase>, String> {
    Ok(parse_run_from(text, &RunCase::default()).0)
}

/// The run cases of an AVL `.run` file, and the lines that were not used.
/// What a case does not mention keeps its value from `base`.
pub fn parse_run_from(text: &str, base: &RunCase) -> (Vec<RunCase>, Vec<String>) {
    let mut cases: Vec<RunCase> = Vec::new();
    let mut warnings = Vec::new();
    for (at, raw) in text.lines().enumerate() {
        let line = raw.trim();
        if line.is_empty() || line.starts_with("---") || line.starts_with(['#', '!']) {
            continue;
        }
        if let Some(rest) = strip_prefix_ci(line, "Run case") {
            let name = rest.split_once(':').map(|(_, n)| n.trim()).unwrap_or(rest.trim());
            cases.push(RunCase { name: name.to_string(), ..base.clone() });
            continue;
        }
        let used = cases.last_mut().is_some_and(|c| run_line(c, line));
        if !used {
            warnings.push(format!("line {} ignored: '{line}'", at + 1));
        }
    }
    for c in &mut cases {
        if let Some(inr) = &mut c.inertia {
            inr.mass = c.mass;
            inr.cog = c.cog;
        }
    }
    (cases, warnings)
}

/// One `variable -> constraint = value` or `parameter = value` line of a run
/// case.  False if it says nothing Foiley knows.
fn run_line(c: &mut RunCase, line: &str) -> bool {
    let Some((lhs, rhs)) = line.split_once('=') else { return false };
    let Some(&v) = nums(rhs).first() else { return false };
    if let Some((var, con)) = lhs.split_once("->") {
        // AVL pads its names with blanks
        let words = |s: &str| s.split_whitespace().collect::<Vec<_>>().join(" ").to_ascii_lowercase();
        let var = match words(var).as_str() {
            "alpha" => TrimVar::Alpha,
            "beta" => TrimVar::Beta,
            "pb/2v" => TrimVar::Pb2V,
            "qc/2v" => TrimVar::Qc2V,
            "rb/2v" => TrimVar::Rb2V,
            other => TrimVar::Control(other.to_string()),
        };
        let con = match words(con).as_str() {
            "alpha" => TrimConstraint::AlphaDeg(v),
            "beta" => TrimConstraint::BetaDeg(v),
            "pb/2v" => TrimConstraint::Pb2V(v),
            "qc/2v" => TrimConstraint::Qc2V(v),
            "rb/2v" => TrimConstraint::Rb2V(v),
            "cl" => TrimConstraint::Cl(v),
            "cy" => TrimConstraint::Cy(v),
            "cl roll mom" | "cl_mom" | "crm" => TrimConstraint::Crm(v),
            "cm pitchmom" | "cm" => TrimConstraint::Cm(v),
            "cn yaw mom" | "cn" => TrimConstraint::Cn(v),
            // a control can only be given its own deflection
            other if matches!(&var, TrimVar::Control(n) if n == other) => TrimConstraint::ControlDeg(v),
            _ => return false,
        };
        c.constraints.push((var, con));
        return true;
    }
    let old = c.inertia.unwrap_or_default();
    let key = lhs.trim().to_ascii_lowercase();
    match key.as_str() {
        "alpha" => c.alpha_deg = v,
        "beta" => c.beta_deg = v,
        "pb/2v" => c.pb2v = v,
        "qc/2v" => c.qc2v = v,
        "rb/2v" => c.rb2v = v,
        "mach" => c.mach = v,
        "velocity" => c.velocity = v,
        "density" => c.density = v,
        "grav.acc." | "gravity" => c.gravity = v,
        "mass" => c.mass = v,
        "x_cg" => c.cog.x = v,
        "y_cg" => c.cog.y = v,
        "z_cg" => c.cog.z = v,
        "bank" => c.bank_deg = v,
        "elevation" => c.elevation_deg = Some(v),
        "heading" => c.heading_deg = v,
        "cdo" | "cd0" | "cdp" => c.cdp = v,
        "visc cl_a" => c.visc[0] = v,
        "visc cl_u" => c.visc[1] = v,
        "visc cm_a" => c.visc[2] = v,
        "visc cm_u" => c.visc[3] = v,
        "ixx" => c.inertia = Some(LumpedMass { ixx: v, ..old }),
        "iyy" => c.inertia = Some(LumpedMass { iyy: v, ..old }),
        "izz" => c.inertia = Some(LumpedMass { izz: v, ..old }),
        // AVL writes the elements of the inertia tensor, which are minus the
        // products of inertia; `Ixz` is Foiley's own name for the product
        "ixy" => c.inertia = Some(LumpedMass { ixy: -v, ..old }),
        "iyz" => c.inertia = Some(LumpedMass { iyz: -v, ..old }),
        "izx" => c.inertia = Some(LumpedMass { ixz: -v, ..old }),
        "ixz" => c.inertia = Some(LumpedMass { ixz: v, ..old }),
        // results AVL writes along with its input
        "cl" | "turn_rad." | "load_fac." => {}
        _ => return false,
    }
    true
}

fn strip_comment(line: &str) -> &str {
    let mut end = line.len();
    for ch in ['!', '#'] {
        if let Some(i) = line.find(ch) {
            end = end.min(i);
        }
    }
    &line[..end]
}

fn keyword(line: &str) -> String {
    line.split_whitespace()
        .next()
        .unwrap_or("")
        .chars()
        .take(4)
        .collect::<String>()
        .to_ascii_uppercase()
}

/// A number as Fortran reads it (`1.5`, `2.`, `1.0D-3`).
fn number(token: &str) -> Option<f64> {
    if !token.starts_with(|c: char| c.is_ascii_digit() || "+-.".contains(c)) {
        return None;
    }
    token.parse().ok().or_else(|| token.replace(['d', 'D'], "e").parse().ok()).filter(|v: &f64| v.is_finite())
}

fn tokens(line: &str) -> impl Iterator<Item = &str> {
    line.split(|c: char| c.is_whitespace() || c == ',').filter(|t| !t.is_empty())
}

/// The numbers a line starts with, separated by blanks or commas.
fn nums(line: &str) -> Vec<f64> {
    tokens(line).map_while(number).collect()
}

fn is_numeric_line(line: &str) -> bool {
    tokens(line).next().and_then(number).is_some()
}

/// `name number number ...`
fn named_numbers(line: &str) -> (String, Vec<f64>) {
    let mut t = tokens(line);
    let name = t.next().unwrap_or("").to_string();
    (name, t.map_while(number).collect())
}

fn file_name(line: &str) -> String {
    // a quoted name may have blanks in it and the range of x/c after it
    let line = line.trim();
    line.strip_prefix('"').and_then(|l| l.split_once('"')).map_or(line, |(name, _)| name).trim().to_string()
}

fn parse_x1_x2(line: &str) -> (f64, f64) {
    let (_, n) = named_numbers(line);
    if n.len() < 2 { (0.0, 1.0) } else { (n[0], n[1]) }
}

/// Coordinate pairs, one per line.  A title may contain numbers, and the
/// grid domain of an MSES file is a line of four.
fn parse_coord_block(text: &str) -> Vec<(f64, f64)> {
    let mut pts = Vec::new();
    for raw in text.lines() {
        let line = strip_comment(raw);
        let n = nums(line);
        let only_numbers = n.len() == tokens(line).count();
        if (2..=3).contains(&n.len()) && (only_numbers || !pts.is_empty()) {
            pts.push((n[0], n[1]));
        }
    }
    pts
}

fn strip_prefix_ci<'a>(s: &'a str, prefix: &str) -> Option<&'a str> {
    match s.get(..prefix.len()) {
        Some(head) if head.eq_ignore_ascii_case(prefix) => Some(&s[prefix.len()..]),
        _ => None,
    }
}
