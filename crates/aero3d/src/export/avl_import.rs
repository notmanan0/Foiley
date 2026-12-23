use super::{num, spacing_from_avl, ConversionReport};
use crate::analysis::ControlTarget;
use crate::geom::{Plane, Wing, WingKind, WingSection};
use foiley_core::{Vec3, DEG};
use foiley_foil2d::gen::plate::Plate;
use foiley_foil2d::Foil;
use std::collections::HashMap;

// ---------------------------------------------------------------------------
// AVL import
// ---------------------------------------------------------------------------

/// The foil of sections that have none.
const FLAT_PLATE: &str = "flat plate";
const PLATE_THICKNESS: f64 = 0.02;

/// An imported AVL geometry.
#[derive(Clone, Debug)]
pub struct AvlImport {
    pub plane: Plane,
    /// NACA foils the file names, and copies of `AFILE` foils (matched by
    /// name against the foils passed to [`import_avl`]) that needed a hinge,
    /// hinged where a `CONTROL` needs it; add them to the project.
    pub foils: Vec<Foil>,
    /// controls as flap mixing: (AVL control name, flap, gain in degrees per unit)
    pub mixing: Vec<(String, ControlTarget, f64)>,
    pub report: ConversionReport,
}

#[derive(Clone, Debug)]
struct ASec {
    le: Vec3,
    chord: f64,
    ainc: f64,
    nspan: Option<usize>,
    sspace: Option<f64>,
    /// foil name, NACA digits when `naca`
    foil: String,
    naca: bool,
    ctrls: Vec<crate::avl::model::ControlSpec>,
}

#[derive(Clone, Debug)]
struct ASurf {
    title: String,
    nchord: usize,
    cspace: f64,
    nspan: Option<usize>,
    sspace: Option<f64>,
    ydup: Option<f64>,
    secs: Vec<ASec>,
}

/// Read an AVL geometry file (delegating lexing/parsing to `crate::avl::parse_avl`).
/// `foils` are the project's foils: `AFILE` references are matched against their names.
pub fn import_avl(text: &str, foils: &[Foil]) -> Result<AvlImport, String> {
    use crate::avl::model::{SectionFoil, SurfaceTransform, SymFlag};
    let mut rep = ConversionReport::new("AVL geometry");
    let ac = crate::avl::parse::parse_avl(text, None)?;
    for w in &ac.warnings {
        rep.skip("line of the file", w.clone());
    }
    if ac.mach != 0.0 {
        rep.skip(format!("Mach {}", ac.mach), "the Mach number belongs to the analysis definition");
    }
    if ac.iysym != SymFlag::None {
        rep.skip("IYsym (image about y = Ysym)", "the geometry is imported as written; make wings two-sided to model the image");
    }
    if ac.izsym != SymFlag::None {
        rep.skip("IZsym (ground or ceiling image)", "set the ground height in the analysis definition");
    }
    rep.skip("Sref, Cref, Bref", "Foiley derives the reference dimensions from the main wing (or the definition's custom ones)");
    rep.skip("Xref, Yref, Zref", "the moment reference is the plane's centre of gravity");
    if ac.cdp != 0.0 {
        rep.skip("CDp", "profile drag comes from the 2D polars; add an extra drag to the definition if needed");
    }
    for b in &ac.bodies {
        rep.skip(format!("BODY '{}'", b.name), "AVL slender bodies are not imported; add a fuselage and import its shape");
    }

    let mut surfs: Vec<ASurf> = Vec::with_capacity(ac.surfaces.len());
    for surf in &ac.surfaces {
        for (flag, name) in [(surf.no_wake, "NOWAKE"), (surf.no_albe, "NOALBE"), (surf.no_load, "NOLOAD")] {
            if flag {
                rep.skip(format!("{name} on '{}'", surf.name), "an AVL solver flag with no Foiley equivalent");
            }
        }
        if surf.cdcl.is_some() {
            rep.skip("CDCL", "AVL section polar / design data; Foiley uses the 2D polars of the section foils");
        }
        let mut secs = Vec::with_capacity(surf.sections.len());
        for sec in &surf.sections {
            let mut le = Vec3::new(sec.xle, sec.yle, sec.zle);
            let mut chord = sec.chord;
            let mut ainc = sec.ainc_deg;
            for &t in &surf.transforms {
                match t {
                    SurfaceTransform::Scale(sc) => {
                        le = Vec3::new(le.x * sc.x, le.y * sc.y, le.z * sc.z);
                        chord *= sc.x;
                    }
                    SurfaceTransform::Translate(tr) => le += tr,
                    SurfaceTransform::AngleDeg(a) => ainc += a,
                }
            }
            if (sec.claf - 1.0).abs() > 1e-12 {
                rep.skip("CLAF", "AVL section polar / design data; Foiley uses the 2D polars of the section foils");
            }
            if sec.cdcl.is_some() {
                rep.skip("CDCL", "AVL section polar / design data; Foiley uses the 2D polars of the section foils");
            }
            if !sec.designs.is_empty() {
                rep.skip("DESI", "AVL section polar / design data; Foiley uses the 2D polars of the section foils");
            }
            for c in &sec.controls {
                if c.x_hinge < 0.0 {
                    rep.skip(format!("CONTROL '{}' on '{}'", c.name, surf.name), "a leading-edge device; Foiley's flaps are at the trailing edge");
                }
                if c.hinge_vec.norm2() > 0.0 {
                    rep.approx(format!("CONTROL '{}' hinge vector", c.name), "Foiley hinges run along the surface's hinge line");
                }
            }
            let (foil, naca) = match &sec.foil {
                SectionFoil::Flat => {
                    rep.approx(format!("sections of '{}' without an aerofoil", surf.name), format!("AVL takes them as flat plates: the {:.0} % thick foil '{FLAT_PLATE}' stands in for them", 100.0 * PLATE_THICKNESS));
                    (FLAT_PLATE.into(), false)
                }
                SectionFoil::Naca { code, x1, x2 } => {
                    if *x1 != 0.0 || (*x2 - 1.0).abs() > 1e-12 {
                        rep.approx("NACA X1 X2 range", "the whole foil is used");
                    }
                    (code.clone(), true)
                }
                SectionFoil::File { path, .. } => {
                    let stem = std::path::Path::new(path).file_stem().map(|s| s.to_string_lossy().to_string()).unwrap_or_else(|| path.clone());
                    let hit = foils
                        .iter()
                        .find(|x| x.name == stem || x.name.replace(' ', "_") == stem)
                        .or_else(|| foils.iter().find(|x| x.name.replace(' ', "_").eq_ignore_ascii_case(&stem)));
                    let name = match hit {
                        Some(x) => x.name.clone(),
                        None => {
                            rep.approx(format!("AFILE {path}"), format!("the .dat file is not read here: load it as foil '{stem}'"));
                            stem
                        }
                    };
                    (name, false)
                }
                SectionFoil::Coords { .. } => {
                    rep.skip(format!("inline AIRFOIL coordinates on '{}'", surf.name), "load the foil as a .dat file and assign it to the section");
                    (format!("{} airfoil", surf.name), false)
                }
            };
            secs.push(ASec { le, chord, ainc, nspan: sec.nspan, sspace: sec.sspace, foil, naca, ctrls: sec.controls.iter().filter(|c| c.x_hinge >= 0.0).cloned().collect() });
        }
        surfs.push(ASurf {
            title: surf.name.clone(),
            nchord: surf.nchord,
            cspace: surf.cspace,
            nspan: surf.nspan,
            sspace: surf.sspace,
            ydup: surf.y_duplicate,
            secs,
        });
    }

    // surfaces -> wings
    let mut plane = Plane { name: ac.name, description: "imported from AVL".into(), wings: vec![], fuses: vec![], point_masses: vec![] };
    let mut mixing = Vec::new();
    let mut naca_hinge: HashMap<String, Vec<Option<f64>>> = HashMap::new();
    let mut afile_hinge: HashMap<String, Vec<Option<f64>>> = HashMap::new();
    let mut i = 0;
    while i < surfs.len() {
        let s = &surfs[i];
        if s.secs.len() < 2 {
            rep.skip(format!("surface '{}'", s.title), "fewer than 2 sections");
            i += 1;
            continue;
        }
        let pair = if s.ydup.is_none() && i + 1 < surfs.len() && surfs[i + 1].ydup.is_none() {
            mirror_plane(&s.secs, &surfs[i + 1].secs).map(|ym| (&surfs[i + 1], ym))
        } else {
            None
        };
        let iw = plane.wings.len();
        let (wing, ctrl_sides) = match pair {
            Some((l, ym)) => {
                let lsecs: Vec<ASec> = l.secs.iter().rev().cloned().collect();
                let title = strip_side(&s.title);
                let w = make_wing(&title, s, &s.secs, Some(&lsecs), Some(ym), &mut rep);
                rep.map(format!("surfaces '{}' and '{}' -> two-sided wing '{}'", s.title, l.title, w.name));
                i += 2;
                (w, vec![(true, lsecs, false), (false, s.secs.clone(), false)])
            }
            None => {
                let two = s.ydup.is_some();
                let w = make_wing(&s.title, s, &s.secs, None, s.ydup, &mut rep);
                rep.map(format!("surface '{}' -> {} wing '{}'", s.title, if two { "two-sided" } else { "one-sided" }, w.name));
                i += 1;
                let mut sides = vec![(false, s.secs.clone(), false)];
                if two {
                    sides.insert(0, (true, s.secs.clone(), true));
                }
                (w, sides)
            }
        };
        // flaps: wing surfaces whose two sections share a control; numbered
        // like the mesh (left side tip to root, then right side root to tip)
        let mut index = 0usize;
        for (left, secs, dup) in &ctrl_sides {
            let order: Vec<usize> = if *left { (0..secs.len() - 1).rev().collect() } else { (0..secs.len() - 1).collect() };
            for k in order {
                if let Some(c) = secs[k].ctrls.iter().find(|c| secs[k + 1].ctrls.iter().any(|d| d.name == c.name)) {
                    let gain = if *dup { c.gain * c.sgn_dup } else { c.gain };
                    if gain != 1.0 {
                        rep.approx(format!("CONTROL '{}' gain {}", c.name, num(gain)), "gains are not part of the plane: enter them as control gains of the analysis definition");
                    }
                    mixing.push((c.name.clone(), ControlTarget::Flap { wing: iw, index }, gain));
                    rep.map(format!("CONTROL '{}' -> {} flap {} ({} side, gain {})", c.name, wing.name, index + 1, if *left { "left" } else { "right" }, num(gain)));
                    index += 1;
                }
            }
        }
        // the YDUPLICATE image repeats the same sections: count them once
        for (_, secs, _) in ctrl_sides.iter().filter(|c| !c.2) {
            for sec in secs {
                let h = sec.ctrls.first().map(|c| c.x_hinge);
                if sec.naca {
                    naca_hinge.entry(sec.foil.clone()).or_default().push(h);
                } else {
                    afile_hinge.entry(sec.foil.clone()).or_default().push(h);
                }
            }
        }
        plane.wings.push(wing);
    }
    // NACA foils, hinged where their sections carry a control
    let mut names: Vec<&String> = naca_hinge.keys().collect();
    names.sort();
    let mut out_foils = Vec::new();
    for d in names {
        let uses = &naca_hinge[d];
        let mut f = Foil::naca(d).map_err(|e| format!("NACA {d}: {e}"))?;
        let hinges: Vec<f64> = uses.iter().flatten().copied().collect();
        if let Some(&h) = hinges.first() {
            f.hinge = Some((h, 0.5));
            if hinges.iter().any(|x| (x - h).abs() > 1e-9) || hinges.len() != uses.len() {
                rep.approx(format!("foil {}", f.name), format!("one hinge at x/c = {} is used wherever this foil is (the file uses it with different or no controls)", num(h)));
            }
        }
        out_foils.push(f);
    }
    let plate;
    let foils = if afile_hinge.contains_key(FLAT_PLATE) && !foils.iter().any(|f| f.name == FLAT_PLATE) {
        let mut f = Plate { thickness: PLATE_THICKNESS, camber: 0.0, ..Default::default() }.generate(FLAT_PLATE).map_err(|e| e.to_string())?;
        let uses = &afile_hinge[FLAT_PLATE];
        f.hinge = uses.iter().flatten().next().map(|&h| (h, 0.5));
        out_foils.push(f);
        plate = [foils, &out_foils[out_foils.len() - 1..]].concat();
        &plate[..]
    } else {
        foils
    };
    // AFILE foils carrying a control need a hinge at its x/c
    let mut names: Vec<&String> = afile_hinge.keys().collect();
    names.sort();
    for name in names {
        let uses = &afile_hinge[name];
        let hinges: Vec<f64> = uses.iter().flatten().copied().collect();
        let Some(&h) = hinges.first() else { continue };
        let mixed = hinges.iter().any(|x| (x - h).abs() > 1e-9) || hinges.len() != uses.len();
        match foils.iter().find(|f| &f.name == name) {
            Some(f) if f.hinge.map(|g| (g.0 - h).abs() < 1e-6).unwrap_or(false) && !mixed => {}
            Some(f) => {
                let mut f = f.clone();
                f.hinge = Some((h, 0.5));
                rep.approx(format!("foil {}", f.name), format!("hinge set at x/c = {} for its CONTROL (Foiley flaps come from foil hinges){}", num(h), if mixed { "; the file uses this foil with different or no controls too" } else { "" }));
                out_foils.push(f);
            }
            None => rep.approx(format!("foil {name}"), format!("its sections carry a CONTROL: give the foil a hinge at x/c = {} once it is loaded", num(h))),
        }
    }
    if plane.wings.is_empty() {
        return Err("the AVL file has no wing surface".into());
    }
    Ok(AvlImport { plane, foils: out_foils, mixing, report: rep })
}

/// `l` (listed tip to root) is the mirror image of `r` (root to tip) about a
/// plane y = ym: returns ym.
fn mirror_plane(r: &[ASec], l: &[ASec]) -> Option<f64> {
    let n = r.len();
    if n < 2 || l.len() != n {
        return None;
    }
    let ym = 0.5 * (r[0].le.y + l[n - 1].le.y);
    let scale = r.iter().chain(l).map(|s| s.le.norm() + s.chord).fold(1.0, f64::max);
    let tol = 1e-9 * scale;
    let ok = (0..n).all(|k| {
        let (a, b) = (&r[k], &l[n - 1 - k]);
        (a.le.x - b.le.x).abs() < tol && ((2.0 * ym - a.le.y) - b.le.y).abs() < tol && (a.le.z - b.le.z).abs() < tol && (a.chord - b.chord).abs() < tol && (a.ainc - b.ainc).abs() < 1e-9
    });
    (ok && r[n - 1].le.y > ym + tol).then_some(ym)
}

fn strip_side(t: &str) -> String {
    t.strip_suffix(" right").or_else(|| t.strip_suffix(" left")).unwrap_or(t).to_string()
}

/// Wing name and kind from a surface title ("name (Main wing)" as written by
/// the exporter, or a plain AVL name).
fn name_kind(title: &str, vertical: bool, two_sided: bool) -> (String, WingKind) {
    for k in WingKind::ALL {
        if let Some(n) = title.strip_suffix(&format!(" ({})", k.label())) {
            return (n.to_string(), k);
        }
    }
    let l = title.to_lowercase();
    let kind = if vertical {
        WingKind::Fin
    } else if ["elev", "stab", "tail", "htp"].iter().any(|k| l.contains(k)) {
        WingKind::Elevator
    } else if two_sided {
        WingKind::Main
    } else {
        WingKind::Other
    };
    (title.to_string(), kind)
}

fn foil_name(s: &ASec) -> String {
    if s.naca {
        format!("NACA {}", s.foil)
    } else {
        s.foil.clone()
    }
}

/// A Foiley wing through the AVL sections.  AVL places each section at its
/// (rotated) leading edge and turns it about the LE by Ainc; Foiley twists
/// about the quarter chord, so the untwisted leading edges are found by a
/// fixed-point iteration through `Wing::frames`.
fn make_wing(title: &str, s: &ASurf, right: &[ASec], left: Option<&[ASec]>, mirror_y: Option<f64>, rep: &mut ConversionReport) -> Wing {
    let n = right.len();
    let two_sided = mirror_y.is_some();
    let (dy, dz) = (right[n - 1].le.y - right[0].le.y, right[n - 1].le.z - right[0].le.z);
    let (name, kind) = name_kind(title, dz.abs() > dy.abs() && !two_sided, two_sided);
    let (xdist, exact) = spacing_from_avl(s.cspace);
    if !exact {
        rep.approx(format!("Cspace {} of '{name}'", num(s.cspace)), "rounded to the nearest AVL spacing type");
    }
    // spanwise panels: per section, or the surface's Nspan shared by span length
    let len = |k: usize| ((right[k + 1].le.y - right[k].le.y).powi(2) + (right[k + 1].le.z - right[k].le.z).powi(2)).sqrt();
    let total: f64 = (0..n - 1).map(len).sum::<f64>().max(1e-12);
    let mut sections = Vec::with_capacity(n);
    for (k, a) in right.iter().enumerate() {
        let mut sec = WingSection::new(0.0, a.chord, 0.0, &foil_name(a));
        if let Some(l) = left {
            sec.foil_left = foil_name(&l[k]);
        }
        sec.twist = a.ainc;
        sec.nx = s.nchord.clamp(1, 200);
        sec.xdist = xdist;
        let (ny, sp) = match (s.nspan, a.nspan) {
            (Some(ns), _) => (((ns as f64) * if k + 1 < n { len(k) / total } else { 1.0 }).round().max(1.0) as usize, s.sspace.unwrap_or(1.0)),
            (None, Some(ny)) => (ny.max(1), a.sspace.unwrap_or(1.0)),
            (None, None) => (8, 1.0),
        };
        sec.ny = ny.clamp(1, 500);
        sec.ydist = spacing_from_avl(sp).0;
        sections.push(sec);
    }
    let symmetric = sections.iter().all(|x| x.foil_left == x.foil_right);
    let mut w = Wing::new(&name, kind, sections);
    w.two_sided = two_sided;
    w.symmetric = symmetric;
    w.close_inner = !two_sided;
    let target: Vec<Vec3> = right.iter().map(|a| a.le).collect();
    let scale = target.iter().map(|p| p.norm()).fold(1.0, f64::max);
    let mut u = target.clone();
    for _ in 0..200 {
        place_sections(&mut w, &u, mirror_y);
        let fr = w.frames(false);
        let mut err: f64 = 0.0;
        for k in 0..n {
            let d = target[k] - fr[k].le();
            u[k] += d;
            err = err.max(d.norm());
        }
        if err <= 1e-15 * scale {
            break;
        }
    }
    place_sections(&mut w, &u, mirror_y);
    w
}

/// Wing position, developed span stations, dihedrals and offsets through the
/// untwisted leading edges `u` (plane axes, rx = ry = 0).
fn place_sections(w: &mut Wing, u: &[Vec3], mirror_y: Option<f64>) {
    let y0 = mirror_y.unwrap_or(u[0].y);
    w.position = Vec3::new(0.0, y0, u[0].z);
    let mut y = u[0].y - y0;
    let n = u.len();
    for k in 0..n {
        if k > 0 {
            let (dy, dz) = (u[k].y - u[k - 1].y, u[k].z - u[k - 1].z);
            let l = (dy * dy + dz * dz).sqrt();
            w.sections[k - 1].dihedral = if l > 0.0 { dz.atan2(dy) / DEG } else { 0.0 };
            y += l;
        }
        w.sections[k].y = y;
        w.sections[k].offset = u[k].x;
    }
    if n >= 2 {
        w.sections[n - 1].dihedral = w.sections[n - 2].dihedral;
    }
}

