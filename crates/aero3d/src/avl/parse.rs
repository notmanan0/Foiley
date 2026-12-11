//! Complete parsers for AVL 3.52 `.avl`, `.mass`, `.run`, and `BFILE` files.

use crate::avl::model::*;
use foiley_core::Vec3;
use std::collections::BTreeMap;
use std::path::Path;

/// Parse an AVL `.avl` geometry file from text, optionally resolving adjacent
/// `AFILE` and `BFILE` paths relative to `base_dir`.
pub fn parse_avl(text: &str, base_dir: Option<&Path>) -> Result<AvlAircraft, String> {
    let lines: Vec<&str> = text
        .lines()
        .map(strip_comment)
        .filter(|l| !l.trim().is_empty())
        .collect();
    if lines.len() < 5 {
        return Err("AVL file too short: missing header lines".into());
    }
    let mut ac = AvlAircraft::default();
    ac.name = lines[0].trim().to_string();

    // Line 1: Mach
    let toks1 = nums(lines[1]);
    if toks1.is_empty() {
        return Err("AVL header: missing Mach number".into());
    }
    ac.mach = toks1[0].clamp(0.0, 0.99);

    // Line 2: iYsym iZsym Zsym
    let toks2 = nums(lines[2]);
    if toks2.len() < 3 {
        return Err("AVL header: expected iYsym iZsym Zsym".into());
    }
    ac.iysym = SymFlag::from_i32(toks2[0].round() as i32);
    ac.izsym = SymFlag::from_i32(toks2[1].round() as i32);
    ac.zsym = toks2[2];

    // Line 3: Sref Cref Bref
    let toks3 = nums(lines[3]);
    if toks3.len() < 3 {
        return Err("AVL header: expected Sref Cref Bref".into());
    }
    ac.sref = toks3[0];
    ac.cref = toks3[1];
    ac.bref = toks3[2];

    // Line 4: Xref Yref Zref
    let toks4 = nums(lines[4]);
    if toks4.len() < 3 {
        return Err("AVL header: expected Xref Yref Zref".into());
    }
    ac.ref_xyz = Vec3::new(toks4[0], toks4[1], toks4[2]);

    // Optional Line 5: CDp (only if numeric, not a keyword)
    let mut idx = 5;
    if idx < lines.len() && is_numeric_line(lines[idx]) {
        let t5 = nums(lines[idx]);
        if !t5.is_empty() {
            ac.cdp = t5[0];
        }
        idx += 1;
    }

    enum Cur {
        None,
        Surface(AvlSurface),
        Body(AvlBody),
    }
    let mut cur = Cur::None;
    let mut next_comp = 1usize;

    let flush = |cur: &mut Cur, ac: &mut AvlAircraft| {
        match std::mem::replace(cur, Cur::None) {
            Cur::Surface(s) => ac.surfaces.push(s),
            Cur::Body(b) => ac.bodies.push(b),
            Cur::None => {}
        }
    };

    while idx < lines.len() {
        let line = lines[idx].trim();
        let kw = keyword(line);
        match kw.as_str() {
            "SURF" => {
                flush(&mut cur, &mut ac);
                idx += 1;
                if idx + 1 >= lines.len() {
                    return Err("AVL: truncated SURFACE block".into());
                }
                let name = lines[idx].trim().to_string();
                idx += 1;
                let n = nums(lines[idx]);
                if n.len() < 2 {
                    return Err(format!("AVL: SURFACE '{name}' missing Nchord Cspace"));
                }
                let surf = AvlSurface {
                    name,
                    nchord: (n[0].round() as usize).max(1),
                    cspace: n[1],
                    nspan: n.get(2).map(|&v| (v.round() as usize).max(1)),
                    sspace: n.get(3).copied(),
                    component: next_comp,
                    ..Default::default()
                };
                next_comp += 1;
                // Keep default component; COMPONENT/INDEX can override below.
                cur = Cur::Surface(surf);
                idx += 1;
            }
            "BODY" => {
                flush(&mut cur, &mut ac);
                idx += 1;
                if idx + 1 >= lines.len() {
                    return Err("AVL: truncated BODY block".into());
                }
                let name = lines[idx].trim().to_string();
                idx += 1;
                let n = nums(lines[idx]);
                if n.len() < 2 {
                    return Err(format!("AVL: BODY '{name}' missing Nbody Bspace"));
                }
                let body = AvlBody {
                    name,
                    nbody: (n[0].round() as usize).max(2),
                    bspace: n[1],
                    y_duplicate: None,
                    transforms: Vec::new(),
                    bfile: String::new(),
                    profile: Vec::new(),
                };
                cur = Cur::Body(body);
                idx += 1;
            }
            "COMP" | "INDE" => {
                idx += 1;
                if idx < lines.len() {
                    if let (Cur::Surface(s), Some(&v)) = (&mut cur, nums(lines[idx]).first()) {
                        s.component = v.round().max(1.0) as usize;
                    }
                    idx += 1;
                }
            }
            "YDUP" => {
                idx += 1;
                if idx < lines.len() {
                    if let Some(&y) = nums(lines[idx]).first() {
                        match &mut cur {
                            Cur::Surface(s) => s.y_duplicate = Some(y),
                            Cur::Body(b) => b.y_duplicate = Some(y),
                            Cur::None => {}
                        }
                    }
                    idx += 1;
                }
            }
            "SCAL" => {
                idx += 1;
                if idx < lines.len() {
                    let n = nums(lines[idx]);
                    if n.len() >= 3 {
                        let t = SurfaceTransform::Scale(Vec3::new(n[0], n[1], n[2]));
                        match &mut cur {
                            Cur::Surface(s) => s.transforms.push(t),
                            Cur::Body(b) => b.transforms.push(t),
                            Cur::None => {}
                        }
                    }
                    idx += 1;
                }
            }
            "TRAN" => {
                idx += 1;
                if idx < lines.len() {
                    let n = nums(lines[idx]);
                    if n.len() >= 3 {
                        let t = SurfaceTransform::Translate(Vec3::new(n[0], n[1], n[2]));
                        match &mut cur {
                            Cur::Surface(s) => s.transforms.push(t),
                            Cur::Body(b) => b.transforms.push(t),
                            Cur::None => {}
                        }
                    }
                    idx += 1;
                }
            }
            "ANGL" => {
                idx += 1;
                if idx < lines.len() {
                    if let Some(&a) = nums(lines[idx]).first() {
                        if let Cur::Surface(s) = &mut cur {
                            s.transforms.push(SurfaceTransform::AngleDeg(a));
                        }
                    }
                    idx += 1;
                }
            }
            "NOWA" => {
                if let Cur::Surface(s) = &mut cur {
                    s.no_wake = true;
                }
                idx += 1;
            }
            "NOAL" => {
                if let Cur::Surface(s) = &mut cur {
                    s.no_albe = true;
                }
                idx += 1;
            }
            "NOLO" => {
                if let Cur::Surface(s) = &mut cur {
                    s.no_load = true;
                }
                idx += 1;
            }
            "CDCL" => {
                idx += 1;
                if idx < lines.len() {
                    let n = nums(lines[idx]);
                    if n.len() >= 6 {
                        let polar = CdClPolar { cl: [n[0], n[2], n[4]], cd: [n[1], n[3], n[5]] };
                        if let Cur::Surface(s) = &mut cur {
                            if let Some(sec) = s.sections.last_mut() {
                                sec.cdcl = Some(polar);
                            } else {
                                s.cdcl = Some(polar);
                            }
                        }
                    }
                    idx += 1;
                }
            }
            "BFIL" => {
                let crop = parse_x1_x2(line);
                let _ = crop;
                idx += 1;
                if idx < lines.len() {
                    let fname = lines[idx].trim().trim_matches('"').to_string();
                    if let Cur::Body(b) = &mut cur {
                        b.bfile = fname.clone();
                        if let Some(dir) = base_dir {
                            let path = dir.join(&fname);
                            if let Ok(txt) = std::fs::read_to_string(&path) {
                                b.profile = parse_bfile(&txt);
                            }
                        }
                    }
                    idx += 1;
                }
            }
            "SECT" => {
                idx += 1;
                if idx >= lines.len() {
                    return Err("AVL: truncated SECTION".into());
                }
                let n = nums(lines[idx]);
                if n.len() < 5 {
                    return Err(format!("AVL: SECTION needs at least 5 numbers: '{}'", lines[idx]));
                }
                let sec = AvlSection {
                    xle: n[0],
                    yle: n[1],
                    zle: n[2],
                    chord: n[3],
                    ainc_deg: n[4],
                    nspan: n.get(5).map(|&v| (v.round() as usize).max(1)),
                    sspace: n.get(6).copied(),
                    ..Default::default()
                };
                if let Cur::Surface(s) = &mut cur {
                    s.sections.push(sec);
                }
                idx += 1;
            }
            "NACA" => {
                let (x1, x2) = parse_x1_x2(line);
                idx += 1;
                if idx < lines.len() {
                    let code = lines[idx].split_whitespace().next().unwrap_or("0012").to_string();
                    if let Cur::Surface(s) = &mut cur {
                        if let Some(sec) = s.sections.last_mut() {
                            sec.foil = SectionFoil::Naca { code, x1, x2 };
                        }
                    }
                    idx += 1;
                }
            }
            "AFIL" => {
                let (x1, x2) = parse_x1_x2(line);
                idx += 1;
                if idx < lines.len() {
                    let fname = lines[idx].trim().trim_matches('"').to_string();
                    if let Some(dir) = base_dir {
                        if !ac.foil_files.contains_key(&fname) {
                            let path = dir.join(&fname);
                            if let Ok(txt) = std::fs::read_to_string(&path) {
                                let pts = parse_coord_block(&txt);
                                if !pts.is_empty() {
                                    ac.foil_files.insert(fname.clone(), pts);
                                }
                            }
                        }
                    }
                    if let Cur::Surface(s) = &mut cur {
                        if let Some(sec) = s.sections.last_mut() {
                            sec.foil = SectionFoil::File { path: fname, x1, x2 };
                        }
                    }
                    idx += 1;
                }
            }
            "AIRF" => {
                let (x1, x2) = parse_x1_x2(line);
                idx += 1;
                let mut pts = Vec::new();
                while idx < lines.len() && is_numeric_line(lines[idx]) {
                    let n = nums(lines[idx]);
                    if n.len() >= 2 {
                        pts.push((n[0], n[1]));
                    }
                    idx += 1;
                }
                if let Cur::Surface(s) = &mut cur {
                    if let Some(sec) = s.sections.last_mut() {
                        sec.foil = SectionFoil::Coords { pts, x1, x2 };
                    }
                }
            }
            "CLAF" => {
                idx += 1;
                if idx < lines.len() {
                    if let (Cur::Surface(s), Some(&v)) = (&mut cur, nums(lines[idx]).first()) {
                        if let Some(sec) = s.sections.last_mut() {
                            sec.claf = v.clamp(0.1, 2.0);
                        }
                    }
                    idx += 1;
                }
            }
            "CONT" => {
                idx += 1;
                if idx < lines.len() {
                    let toks: Vec<&str> = lines[idx].split_whitespace().collect();
                    if toks.len() >= 3 {
                        let name = toks[0].to_string();
                        let gain = toks[1].parse().unwrap_or(1.0);
                        let x_hinge = toks[2].parse().unwrap_or(0.75);
                        let hx = toks.get(3).and_then(|t| t.parse().ok()).unwrap_or(0.0);
                        let hy = toks.get(4).and_then(|t| t.parse().ok()).unwrap_or(0.0);
                        let hz = toks.get(5).and_then(|t| t.parse().ok()).unwrap_or(0.0);
                        let sgn_dup = toks.get(6).and_then(|t| t.parse().ok()).unwrap_or(1.0);
                        if let Cur::Surface(s) = &mut cur {
                            if let Some(sec) = s.sections.last_mut() {
                                sec.controls.push(ControlSpec {
                                    name,
                                    gain,
                                    x_hinge,
                                    hinge_vec: Vec3::new(hx, hy, hz),
                                    sgn_dup,
                                });
                            }
                        }
                    }
                    idx += 1;
                }
            }
            "DESI" => {
                idx += 1;
                if idx < lines.len() {
                    let toks: Vec<&str> = lines[idx].split_whitespace().collect();
                    if toks.len() >= 2 {
                        let name = toks[0].to_string();
                        let weight = toks[1].parse().unwrap_or(1.0);
                        if let Cur::Surface(s) = &mut cur {
                            if let Some(sec) = s.sections.last_mut() {
                                sec.designs.push(DesignVar { name, weight });
                            }
                        }
                    }
                    idx += 1;
                }
            }
            _ => {
                idx += 1;
            }
        }
    }
    flush(&mut cur, &mut ac);
    Ok(ac)
}

/// Parse an AVL `BFILE` axisymmetric body coordinate file into sorted `(x, radius)` stations.
pub fn parse_bfile(text: &str) -> Vec<(f64, f64)> {
    let pts = parse_coord_block(text);
    if pts.is_empty() {
        return Vec::new();
    }
    // AVL BFILE uses upper-then-lower contour (like an airfoil); convert to (x, half-thickness)
    // by grouping by x or taking upper half if monotonic.
    let mut by_x: BTreeMap<i64, (f64, f64, f64)> = BTreeMap::new();
    for (x, z) in pts {
        let key = (x * 1e6).round() as i64;
        by_x.entry(key)
            .and_modify(|e| {
                e.1 = e.1.min(z);
                e.2 = e.2.max(z);
            })
            .or_insert((x, z, z));
    }
    let mut out: Vec<(f64, f64)> = by_x
        .into_values()
        .map(|(x, zmin, zmax)| {
            let r = if (zmax - zmin) > 1e-9 { 0.5 * (zmax - zmin) } else { zmax.abs() };
            (x, r)
        })
        .collect();
    out.sort_by(|a, b| a.0.total_cmp(&b.0));
    out
}

/// Parse an AVL `.mass` file with `Lunit`, `Munit`, `Tunit`, `g`, `rho`, and mass items.
pub fn parse_mass(text: &str) -> Result<MassModel, String> {
    let mut model = MassModel::default();
    let mut item_idx = 0usize;
    for raw in text.lines() {
        let line = strip_comment(raw).trim();
        if line.is_empty() {
            continue;
        }
        let upper = line.to_ascii_uppercase();
        if upper.starts_with("LUNIT") {
            if let Some(v) = after_eq(line) { model.lunit = v; }
            continue;
        }
        if upper.starts_with("MUNIT") {
            if let Some(v) = after_eq(line) { model.munit = v; }
            continue;
        }
        if upper.starts_with("TUNIT") {
            if let Some(v) = after_eq(line) { model.tunit = v; }
            continue;
        }
        if upper.starts_with("G ") || upper.starts_with("G=") {
            if let Some(v) = after_eq(line) { model.gravity = v; }
            continue;
        }
        if upper.starts_with("RHO") {
            if let Some(v) = after_eq(line) { model.density = v; }
            continue;
        }
        if line.starts_with('*') || line.starts_with('+') {
            continue;
        }
        let n = nums(line);
        if n.len() >= 4 {
            item_idx += 1;
            let comment = raw
                .find('!')
                .or_else(|| raw.find('#'))
                .map(|i| raw[i + 1..].trim().to_string())
                .filter(|s| !s.is_empty())
                .unwrap_or_else(|| format!("item_{item_idx}"));
            model.items.push(MassItem {
                name: comment,
                mass: n[0],
                xyz: Vec3::new(n[1], n[2], n[3]),
                ixx: n.get(4).copied().unwrap_or(0.0),
                iyy: n.get(5).copied().unwrap_or(0.0),
                izz: n.get(6).copied().unwrap_or(0.0),
                ixy: n.get(7).copied().unwrap_or(0.0),
                ixz: n.get(8).copied().unwrap_or(0.0),
                iyz: n.get(9).copied().unwrap_or(0.0),
            });
        }
    }
    Ok(model)
}

/// Parse an AVL `.run` file containing one or more run cases.
pub fn parse_run(text: &str) -> Result<Vec<RunCase>, String> {
    let mut cases: Vec<RunCase> = Vec::new();
    let mut cur: Option<RunCase> = None;
    for raw in text.lines() {
        let line = raw.trim();
        if line.is_empty() || line.starts_with("---") {
            continue;
        }
        if let Some(rest) = strip_prefix_ci(line, "Run case") {
            if let Some(c) = cur.take() {
                cases.push(c);
            }
            let name = rest.split_once(':').map(|(_, n)| n.trim()).unwrap_or(rest.trim());
            cur = Some(RunCase { name: name.to_string(), ..Default::default() });
            continue;
        }
        let Some(c) = cur.as_mut() else { continue };
        if let Some((lhs, rhs)) = line.split_once("->") {
            let var_s = lhs.trim();
            let rhs_parts: Vec<&str> = rhs.split('=').collect();
            if rhs_parts.len() == 2 {
                let con_s = rhs_parts[0].trim();
                if let Ok(val) = rhs_parts[1].trim().split_whitespace().next().unwrap_or("").parse::<f64>() {
                    let var = match var_s.to_ascii_lowercase().as_str() {
                        "alpha" => TrimVar::Alpha,
                        "beta" => TrimVar::Beta,
                        "pb/2v" => TrimVar::Pb2V,
                        "qc/2v" => TrimVar::Qc2V,
                        "rb/2v" => TrimVar::Rb2V,
                        other => TrimVar::Control(other.to_string()),
                    };
                    let con = match con_s.to_ascii_lowercase().as_str() {
                        "alpha" => TrimConstraint::AlphaDeg(val),
                        "beta" => TrimConstraint::BetaDeg(val),
                        "pb/2v" => TrimConstraint::Pb2V(val),
                        "qc/2v" => TrimConstraint::Qc2V(val),
                        "rb/2v" => TrimConstraint::Rb2V(val),
                        "cl" => TrimConstraint::Cl(val),
                        "cy" => TrimConstraint::Cy(val),
                        "cl roll mom" | "cl_mom" | "crm" => TrimConstraint::Crm(val),
                        "cm pitchmom" | "cm" => TrimConstraint::Cm(val),
                        "cn yaw  mom" | "cn yaw mom" | "cn" => TrimConstraint::Cn(val),
                        _ => TrimConstraint::ControlDeg(val),
                    };
                    c.constraints.push((var, con));
                }
            }
        } else if let Some((lhs, rhs)) = line.split_once('=') {
            let key = lhs.trim().to_ascii_lowercase();
            let val = rhs.trim().split_whitespace().next().and_then(|s| s.parse::<f64>().ok());
            let Some(v) = val else { continue };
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
                "elevation" => c.elevation_deg = v,
                "heading" => c.heading_deg = v,
                "cd0" | "cdp" => c.cdp = v,
                "ixx" => c.inertia.get_or_insert_with(Default::default).ixx = v,
                "iyy" => c.inertia.get_or_insert_with(Default::default).iyy = v,
                "izz" => c.inertia.get_or_insert_with(Default::default).izz = v,
                "ixy" => c.inertia.get_or_insert_with(Default::default).ixy = v,
                "ixz" => c.inertia.get_or_insert_with(Default::default).ixz = v,
                "iyz" => c.inertia.get_or_insert_with(Default::default).iyz = v,
                _ => {}
            }
        }
    }
    if let Some(mut c) = cur.take() {
        if let Some(ref mut inr) = c.inertia {
            inr.mass = c.mass;
            inr.cog = c.cog;
        }
        cases.push(c);
    }
    Ok(cases)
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

fn nums(line: &str) -> Vec<f64> {
    line.split_whitespace().filter_map(|t| t.parse::<f64>().ok()).collect()
}

fn is_numeric_line(line: &str) -> bool {
    line.split_whitespace().next().and_then(|t| t.parse::<f64>().ok()).is_some()
}

fn parse_x1_x2(line: &str) -> (f64, f64) {
    let mut it = line.split_whitespace().skip(1);
    let x1 = it.next().and_then(|s| s.parse().ok()).unwrap_or(0.0);
    let x2 = it.next().and_then(|s| s.parse().ok()).unwrap_or(1.0);
    (x1, x2)
}

fn parse_coord_block(text: &str) -> Vec<(f64, f64)> {
    let mut pts = Vec::new();
    for raw in text.lines() {
        let l = strip_comment(raw).trim();
        let n = nums(l);
        if n.len() >= 2 {
            pts.push((n[0], n[1]));
        }
    }
    pts
}

fn after_eq(line: &str) -> Option<f64> {
    let rest = line.split_once('=').map(|(_, r)| r).unwrap_or(line);
    rest.split_whitespace().find_map(|t| t.parse::<f64>().ok())
}

fn strip_prefix_ci<'a>(s: &'a str, prefix: &str) -> Option<&'a str> {
    if s.len() >= prefix.len() && s[..prefix.len()].eq_ignore_ascii_case(prefix) {
        Some(&s[prefix.len()..])
    } else {
        None
    }
}
