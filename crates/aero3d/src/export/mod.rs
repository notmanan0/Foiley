//! Exchange: AVL geometry (.avl) export and import, AVL mass (.mass) files,
//! STL meshes, and the conversion report every import returns.

use crate::analysis::ControlTarget;
use crate::foildb::FoilDb;
use crate::geom::{Plane, Wing, WingKind};
use crate::mesh::{build, FlapInfo, MeshOptions};
use crate::PlaneError;
use foiley_core::Spacing;
use foiley_foil2d::Foil;
use serde::{Deserialize, Serialize};
use std::collections::{HashMap, HashSet};

fn naca_digits(name: &str) -> Option<String> {
    let l = name.to_lowercase().replace([' ', '-', '_'], "");
    let d = l.strip_prefix("naca")?;
    (d.len() == 4 && d.chars().all(|c| c.is_ascii_digit())).then(|| d.to_string())
}

/// The 4-digit code AVL should generate for a foil: only when the name is
/// "NACA dddd" and the stored geometry (`hash`, if the foil is known) is
/// that section, so a foil reshaped under a NACA name is exported as a file.
fn avl_naca(name: &str, hash: Option<foiley_core::hash::Hash32>) -> Option<String> {
    let d = naca_digits(name)?;
    match hash {
        None => Some(d),
        Some(h) => (Foil::naca(&d).ok()?.geom_hash() == h).then_some(d),
    }
}

/// Shortest text that reads back to the same f64 (no exponent, no "-0").
pub(super) fn num(v: f64) -> String {
    if v == 0.0 {
        "0".into()
    } else {
        format!("{v}")
    }
}

/// AVL spacing parameter (0 equal, 1 cosine, 2 sine = bunched at the first
/// section, -2 = bunched at the last).  `reversed`: the sections are listed
/// tip to root (explicit left halves).
fn avl_space(s: Spacing, reversed: bool) -> f64 {
    match s {
        Spacing::Uniform => 0.0,
        Spacing::Cosine | Spacing::Tanh => 1.0,
        Spacing::Sine => {
            if reversed {
                2.0
            } else {
                -2.0
            }
        }
        Spacing::MinusSine => {
            if reversed {
                -2.0
            } else {
                2.0
            }
        }
    }
}

pub(super) fn spacing_from_avl(v: f64) -> (Spacing, bool) {
    let r = v.round().clamp(-3.0, 3.0);
    let s = match r as i64 {
        1 | -1 => Spacing::Cosine,
        2 => Spacing::MinusSine,
        -2 => Spacing::Sine,
        _ => Spacing::Uniform,
    };
    (s, (v - r).abs() < 1e-9)
}

fn sanitize(s: &str) -> String {
    let t: String = s.chars().map(|c| if c.is_ascii_alphanumeric() { c } else { '_' }).collect();
    let t = t.trim_matches('_').to_string();
    if t.is_empty() {
        "wing".into()
    } else {
        t
    }
}

/// One AVL `CONTROL` line on the sections bounding wing surface `surf`.
struct AvlControl {
    surf: usize,
    name: String,
    gain: f64,
    xhinge: f64,
    sgn_dup: f64,
}

fn flap_gain(gains: &[(ControlTarget, f64)], wing: usize, index: usize) -> f64 {
    gains.iter().find(|(t, _)| *t == ControlTarget::Flap { wing, index }).map(|g| g.1).unwrap_or(1.0)
}

fn control_word(kind: WingKind, aileron: bool) -> &'static str {
    if aileron {
        return "aileron";
    }
    match kind {
        WingKind::Elevator => "elevator",
        WingKind::Fin => "rudder",
        _ => "flap",
    }
}

fn unique(used: &mut HashSet<String>, name: String, iw: usize) -> String {
    let mut n = name.clone();
    let mut k = 0;
    while used.contains(&n) {
        k += 1;
        n = if k == 1 { format!("{name}_w{}", iw + 1) } else { format!("{name}_w{}_{k}", iw + 1) };
    }
    used.insert(n.clone());
    n
}

/// How one wing is written: one surface (mirrored with `YDUPLICATE 0.0`, or
/// one-sided) or an explicit right and left surface.
struct WingPlan {
    mirrored: bool,
    right: Vec<AvlControl>,
    left: Vec<AvlControl>,
}

fn partner<'a>(f: &FlapInfo, other: &[&'a FlapInfo]) -> Option<&'a FlapInfo> {
    other.iter().copied().find(|o| o.surf == f.surf)
}

fn plan_wing(iw: usize, w: &Wing, flaps: &[&FlapInfo], gains: &[(ControlTarget, f64)], used: &mut HashSet<String>) -> WingPlan {
    let side = |left: bool| {
        let mut v: Vec<&FlapInfo> = flaps.iter().copied().filter(|f| f.left == left).collect();
        v.sort_by_key(|f| f.surf);
        v
    };
    let (rf, lf) = (side(false), side(true));
    let g = |f: &FlapInfo| flap_gain(gains, iw, f.index);
    let antisym = |a: &FlapInfo, b: Option<&FlapInfo>| b.map(|b| g(a) != 0.0 && g(b) == -g(a)).unwrap_or(false);
    let controls_mirror = rf.len() == lf.len()
        && rf.iter().all(|r| match partner(r, &lf) {
            Some(l) => g(l).abs() == g(r).abs() && (l.xhinge - r.xhinge).abs() < 1e-12,
            None => false,
        });
    let mirrored = w.halves_mirror() && w.position.y.abs() < 1e-12 && controls_mirror;
    let base = sanitize(&w.name);
    let mut plan = WingPlan { mirrored, right: vec![], left: vec![] };
    for (k, r) in rf.iter().enumerate() {
        let l = partner(r, &lf);
        let aileron = antisym(r, l);
        let word = control_word(w.kind, aileron);
        let suffix = if mirrored || !w.two_sided { "" } else { "_R" };
        let sgn = if mirrored && aileron { -1.0 } else { 1.0 };
        let name = unique(used, format!("{base}_{word}{}{suffix}", k + 1), iw);
        plan.right.push(AvlControl { surf: r.surf, name, gain: g(r), xhinge: r.xhinge, sgn_dup: sgn });
    }
    if !mirrored {
        for (k, l) in lf.iter().enumerate() {
            let aileron = antisym(l, partner(l, &rf));
            let suffix = if w.two_sided { "_L" } else { "" };
            let name = unique(used, format!("{base}_{}{}{suffix}", control_word(w.kind, aileron), k + 1), iw);
            plan.left.push(AvlControl { surf: l.surf, name, gain: g(l), xhinge: l.xhinge, sgn_dup: 1.0 });
        }
    }
    plan
}

/// The AFILE name of each foil in the plane (in `plane.foil_names()`
/// order), unique even when names differ only by characters the file name
/// replaces ("NACA 2412" and "NACA_2412").
fn avl_file_names(plane: &Plane) -> HashMap<String, String> {
    let mut map = HashMap::new();
    let mut used = HashSet::new();
    for n in plane.foil_names() {
        // a flat, portable base name: no path separators or characters
        // Windows or AVL's reader reject, and no device names
        let mut base: String = n.chars().map(|c| if c.is_ascii_alphanumeric() || "._-()+".contains(c) { c } else { '_' }).collect();
        base = base.trim_start_matches('.').to_string();
        let stem = base.split('.').next().unwrap_or("").to_ascii_uppercase();
        let device = matches!(stem.as_str(), "CON" | "PRN" | "AUX" | "NUL") || ((stem.starts_with("COM") || stem.starts_with("LPT")) && stem.len() == 4 && stem.as_bytes()[3].is_ascii_digit());
        if base.is_empty() || device {
            base = format!("foil_{base}");
        }
        let mut file = format!("{base}.dat");
        let mut k = 2;
        while !used.insert(file.to_lowercase()) {
            file = format!("{base}_{k}.dat");
            k += 1;
        }
        map.insert(n, file);
    }
    map
}

#[allow(clippy::too_many_arguments)]
fn write_surface(o: &mut String, title: &str, w: &Wing, left: bool, ydup: bool, component: Option<usize>, ctrls: &[AvlControl], db: &FoilDb, files: &HashMap<String, String>) {
    let nx = w.sections.first().map(|s| s.nx).unwrap_or(8);
    let cspace = avl_space(w.sections.first().map(|s| s.xdist).unwrap_or_default(), false);
    o.push_str(&format!("#{}\nSURFACE\n{title}\n#Nchord Cspace\n{nx} {}\n", "=".repeat(60), num(cspace)));
    if ydup {
        o.push_str("YDUPLICATE\n0.0\n");
    }
    if let Some(c) = component {
        o.push_str(&format!("COMPONENT\n{c}\n"));
    }
    if w.kind == WingKind::Fin && !w.two_sided {
        o.push_str("#vertical surface\n");
    }
    let fr = w.frames(left);
    let n = w.sections.len();
    let order: Vec<usize> = if left { (0..n).rev().collect() } else { (0..n).collect() };
    for &k in &order {
        let sec = &w.sections[k];
        let le = fr[k].le();
        // strips from this section to the next one listed
        let seg = if left { &w.sections[k.saturating_sub(1)] } else { sec };
        o.push_str(&format!(
            "SECTION\n#Xle Yle Zle Chord Ainc Nspan Sspace\n{} {} {} {} {} {} {}\n",
            num(le.x),
            num(le.y),
            num(le.z),
            num(sec.chord),
            num(w.incidence(k, &fr[k])),
            seg.ny,
            num(avl_space(seg.ydist, left))
        ));
        let foil = w.foil(k, left);
        match avl_naca(foil, db.foil_hash(foil)) {
            Some(d) => o.push_str(&format!("NACA\n{d}\n")),
            None => o.push_str(&format!("AFILE\n{}\n", files.get(foil).cloned().unwrap_or_else(|| format!("{}.dat", foil.replace(' ', "_"))))),
        }
        for c in ctrls.iter().filter(|c| c.surf == k || c.surf + 1 == k) {
            o.push_str(&format!("CONTROL\n#name gain Xhinge XYZhvec SgnDup\n{} {} {} 0 0 0 {}\n", c.name, num(c.gain), num(c.xhinge), num(c.sgn_dup)));
        }
    }
}

/// AVL geometry file, every flap with unit gain.  See [`avl_with_gains`].
pub fn avl(plane: &Plane, db: &FoilDb, mach: f64) -> String {
    avl_with_gains(plane, db, mach, &[])
}

/// AVL geometry file.  Foils that are not NACA 4-digit are referenced as
/// `AFILE <name>.dat`; write those files next to the .avl (see
/// [`avl_foil_files`]).
///
/// * A wing is written as one surface with `YDUPLICATE 0.0` only when it is
///   two-sided, centred, unrotated about x, and mirror-identical in foils,
///   twist and controls.  Otherwise each side is its own `SURFACE` (the left
///   one listed tip to root), so offset two-sided wings always get an
///   explicit left half.
/// * Every flap (a wing surface whose two foils have hinges) is one
///   `CONTROL`, with a unique name.  `gains` is the definition's mixing (T7
///   gains, degrees per unit control); flaps it does not list get gain 1.
///   A mirrored pair with opposite gains is an aileron (`SgnDup -1`); other
///   pairs (flaps, elevators) get `SgnDup +1`.
/// * Numbers are written in full (shortest round-trip form).
pub fn avl_with_gains(plane: &Plane, db: &FoilDb, mach: f64, gains: &[(ControlTarget, f64)]) -> String {
    let (s, b, c) = plane.reference(true);
    let i = plane.inertia(db);
    let mut o = String::new();
    o.push_str(&format!("{}\n#Mach\n{mach:.3}\n#IYsym IZsym Zsym\n0 0 0.0\n#Sref Cref Bref\n{s:.6} {c:.6} {b:.6}\n#Xref Yref Zref\n{:.6} {:.6} {:.6}\n#CDp\n0.0\n", avl_title(&plane.name), i.cog.x, i.cog.y, i.cog.z));
    let flaps = build(plane, db, &MeshOptions { allow_missing_foils: true, ..Default::default() }).map(|m| m.flaps).unwrap_or_default();
    let mut used = HashSet::new();
    let files = avl_file_names(plane);
    let plans: Vec<WingPlan> = plane
        .wings
        .iter()
        .enumerate()
        .map(|(iw, w)| plan_wing(iw, w, &flaps.iter().filter(|f| f.wing == iw).collect::<Vec<_>>(), gains, &mut used))
        .collect();
    // AVL rounds off the vortices one component puts on another.  The halves
    // of a wing written as two surfaces are one component, or they would not
    // join at the root; then every surface needs its number.
    let split = |w: &Wing, plan: &WingPlan| w.two_sided && !plan.mirrored;
    let numbered = plane.wings.iter().zip(&plans).any(|(w, plan)| split(w, plan));
    for (iw, (w, plan)) in plane.wings.iter().zip(&plans).enumerate() {
        let title = avl_title(&format!("{} ({})", w.name, w.kind.label()));
        let component = numbered.then_some(iw + 1);
        if split(w, plan) {
            write_surface(&mut o, &format!("{title} right"), w, false, false, component, &plan.right, db, &files);
            write_surface(&mut o, &format!("{title} left"), w, true, false, component, &plan.left, db, &files);
        } else if w.left_half && !w.two_sided {
            write_surface(&mut o, &title, w, true, false, component, &plan.left, db, &files);
        } else {
            write_surface(&mut o, &title, w, false, plan.mirrored, component, &plan.right, db, &files);
        }
    }
    o
}

/// A name as an AVL title line: not empty, on one line, and not starting
/// with a character that makes the line a comment.
fn avl_title(name: &str) -> String {
    let line = name.replace(['\r', '\n'], " ");
    let title = line.trim_start_matches(|c: char| c == '#' || c == '!' || c.is_whitespace()).trim_end();
    if title.is_empty() {
        "plane".into()
    } else {
        title.into()
    }
}

/// What the AVL geometry file leaves out of `plane`.
pub fn avl_omissions(plane: &Plane) -> Vec<String> {
    plane.fuses.iter().map(|f| format!("fuselage '{}' is not in the AVL file (its lift, moment and drag are missing there)", f.name)).collect()
}

/// Foil files referenced by `AFILE` entries: (file name, .dat text).
/// Uses the same NACA-or-file decision as [`avl_with_gains`].
pub fn avl_foil_files(plane: &Plane, foils: &[foiley_foil2d::Foil]) -> Vec<(String, String)> {
    let mut out = Vec::new();
    let files = avl_file_names(plane);
    for n in plane.foil_names() {
        let foil = foils.iter().find(|f| f.name == n);
        if avl_naca(&n, foil.map(|f| f.geom_hash())).is_some() {
            continue;
        }
        if let Some(f) = foil {
            out.push((files[&n].clone(), f.to_dat()));
        }
    }
    out
}

// ---------------------------------------------------------------------------
// Conversion report
// ---------------------------------------------------------------------------

/// One item of a conversion report and why it was approximated or skipped.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct ReportEntry {
    pub item: String,
    pub reason: String,
}

/// Add an entry that is not in the list yet (every section of a wing may give the same one).
fn push_once(list: &mut Vec<ReportEntry>, e: ReportEntry) {
    if !list.contains(&e) {
        list.push(e);
    }
}

/// What an import (AVL, xflr5 `.xfl`, flow5 `.fl5`) mapped, approximated
/// and skipped, with reasons.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct ConversionReport {
    /// the file or format the report is about
    pub source: String,
    pub mapped: Vec<String>,
    pub approximated: Vec<ReportEntry>,
    pub skipped: Vec<ReportEntry>,
}

impl ConversionReport {
    pub fn new(source: impl Into<String>) -> Self {
        ConversionReport { source: source.into(), ..Default::default() }
    }
    pub fn map(&mut self, item: impl Into<String>) {
        self.mapped.push(item.into());
    }
    pub fn approx(&mut self, item: impl Into<String>, reason: impl Into<String>) {
        push_once(&mut self.approximated, ReportEntry { item: item.into(), reason: reason.into() });
    }
    pub fn skip(&mut self, item: impl Into<String>, reason: impl Into<String>) {
        push_once(&mut self.skipped, ReportEntry { item: item.into(), reason: reason.into() });
    }
    /// Append another report's entries.
    pub fn merge(&mut self, o: ConversionReport) {
        self.mapped.extend(o.mapped);
        self.approximated.extend(o.approximated);
        self.skipped.extend(o.skipped);
    }
    /// Nothing approximated or skipped.
    pub fn is_lossless(&self) -> bool {
        self.approximated.is_empty() && self.skipped.is_empty()
    }
    /// Plain-text report for the CLI and the GUI.
    pub fn text(&self) -> String {
        let mut o = format!("Conversion report: {}\n  mapped: {}, approximated: {}, skipped: {}\n", self.source, self.mapped.len(), self.approximated.len(), self.skipped.len());
        for m in &self.mapped {
            o.push_str(&format!("  mapped       {m}\n"));
        }
        for e in &self.approximated {
            o.push_str(&format!("  approximated {}: {}\n", e.item, e.reason));
        }
        for e in &self.skipped {
            o.push_str(&format!("  skipped      {}: {}\n", e.item, e.reason));
        }
        o
    }
}


mod avl_import;
pub use avl_import::{import_avl, AvlImport};

/// AVL mass file: one lumped line per point mass plus distributed masses
/// as their equivalent lumped inertia.
pub fn avl_mass(plane: &Plane, db: &FoilDb) -> String {
    let i = plane.inertia(db);
    let mut o = String::from("# AVL mass file written by Foiley\nLunit = 1.0 m\nMunit = 1.0 kg\nTunit = 1.0 s\ng = 9.81\nrho = 1.225\n#  mass   x   y   z   Ixx   Iyy   Izz  Ixy  Ixz  Iyz\n");
    o.push_str(&format!(
        "{:.6} {:.6} {:.6} {:.6} {:.6e} {:.6e} {:.6e} {:.6e} {:.6e} {:.6e}  ! whole aircraft (about its CoG)\n",
        i.mass, i.cog.x, i.cog.y, i.cog.z, i.ixx, i.iyy, i.izz, i.ixy, i.ixz, i.iyz
    ));
    o
}

/// The panel mesh (thick surfaces + fuselage) as binary STL.
pub fn stl_mesh(plane: &Plane, db: &FoilDb, thick: bool) -> Result<Vec<u8>, PlaneError> {
    let m = build(plane, db, &MeshOptions { thick, include_fuse: true, allow_missing_foils: true, ..Default::default() })?;
    let mut tris = Vec::with_capacity(m.panels.len() * 2);
    for p in &m.panels {
        let [a, b, c, d] = p.nodes;
        tris.push([a, b, c]);
        if !p.is_tri() {
            tris.push([a, c, d]);
        }
    }
    if !thick {
        // thin surfaces: also show the fuselage
        for f in &plane.fuses {
            tris.extend(f.world_triangles(f.nx.max(8), f.nh.max(6)));
        }
    }
    Ok(crate::cad::write_stl(&tris, &plane.name))
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn avl_has_surfaces() {
        let mut db = FoilDb::new();
        db.add_foil(&foiley_foil2d::Foil::naca("2412").unwrap());
        db.add_foil(&foiley_foil2d::Foil::naca("0009").unwrap());
        let p = Plane::default_plane("NACA 2412", "NACA 0009");
        let t = avl(&p, &db, 0.0);
        assert_eq!(t.matches("SURFACE").count(), 3);
        assert!(t.contains("NACA\n2412") && t.contains("YDUPLICATE"));
        assert!(avl_mass(&p, &db).contains("whole aircraft"));
        let stl = stl_mesh(&p, &db, true).unwrap();
        assert!(crate::cad::read_stl(&stl).unwrap().len() > 500);
    }

    #[test]
    fn a_foil_reshaped_under_a_naca_name_is_exported_as_a_file() {
        // Studio's "Replace selected" keeps the name "NACA 2412" on a CST shape
        let mut cst = foiley_foil2d::Foil::from_recipe(&foiley_foil2d::Recipe::Cst(Default::default()), Some("NACA 2412")).unwrap();
        cst.name = "NACA 2412".into();
        let tail = foiley_foil2d::Foil::naca("0009").unwrap();
        let mut db = FoilDb::new();
        db.add_foil(&cst);
        db.add_foil(&tail);
        let p = Plane::default_plane("NACA 2412", "NACA 0009");
        let t = avl(&p, &db, 0.0);
        assert!(!t.contains("NACA\n2412") && t.contains("AFILE\nNACA_2412.dat"), "{t}");
        assert!(t.contains("NACA\n0009"));
        let files = avl_foil_files(&p, &[cst.clone(), tail]);
        assert_eq!(files.len(), 1);
        assert_eq!(files[0], ("NACA_2412.dat".to_string(), cst.to_dat()));
    }

    #[test]
    fn foils_whose_file_names_collide_get_their_own_files() {
        let mk = |name: &str, w: f64| {
            let mut c = foiley_foil2d::gen::cst::Cst::default();
            c.upper[0] = w;
            let mut f = foiley_foil2d::Foil::from_recipe(&foiley_foil2d::Recipe::Cst(c), Some(name)).unwrap();
            f.name = name.into();
            f
        };
        for (n1, n2) in [("NACA 2412", "NACA_2412"), ("Root/Upper", "Root\\Upper"), ("CON", "c:on")] {
            let (a, b) = (mk(n1, 0.15), mk(n2, 0.2));
            let mut db = FoilDb::new();
            db.add_foil(&a);
            db.add_foil(&b);
            let p = Plane::default_plane(n1, n2);
            let t = avl(&p, &db, 0.0);
            let files = avl_foil_files(&p, &[a.clone(), b.clone()]);
            assert_eq!(files.len(), 2);
            assert_ne!(files[0].0.to_lowercase(), files[1].0.to_lowercase());
            for (file, text) in &files {
                assert!(!file.contains(['/', '\\', ':']) && !file.to_uppercase().starts_with("CON."), "{file}");
                assert!(t.contains(&format!("AFILE\n{file}\n")), "{file}");
                assert!(*text == a.to_dat() || *text == b.to_dat());
            }
        }
    }
}
