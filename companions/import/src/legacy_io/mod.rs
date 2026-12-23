//! Import of the legacy binary files of xflr5 v6 and flow5:
//!
//! * xflr5 v6 project files (`.xfl`, archive formats 200001 / 200002);
//! * flow5 project files (`.fl5`, archive formats 500001 ..= 501000);
//! * xflr5 / flow5 2D polar files (`.plr`: xflr5 "v1.99+" format 100000+ and
//!   the flow5 v7 format 500001);
//! * AVL geometry files (`.avl`, through `foiley_aero3d::export::import_avl`).
//!
//! Plane polar *definitions* are imported where they map onto Foiley's
//! (xflr5 `WPolar`, flow5 v7.50+ `PlanePolar`); their computed points are not.
//! Every reader fills a [`ConversionReport`]: what was mapped, approximated
//! and skipped, with reasons.  [`import_into`] merges a file into a project.
//!
//! All of them are Qt `QDataStream`s.  The project files use the default
//! stream settings (big-endian, Qt >= 4.6 version, so `float`s are written as
//! 8-byte doubles); the `.plr` files are little-endian with the Qt 4.5
//! version (4-byte floats).  QString = u32 byte length (0xFFFFFFFF = null) +
//! UTF-16 in the stream's byte order; bool = 1 byte; int = i32; QColor = 11
//! bytes.
//!
//! The readers follow the C++ loading code of xflr5 v6.61 (`MainFrame::
//! serializeProjectXFL`, `Plane::serializePlaneXFL`, ...) and flow5
//! (`FileIO::serializeProjectFl5`, `serial::serialize*Fl5`) statement by
//! statement, so that every object preceding the ones we keep (plane polars,
//! plane operating points, foil operating points with boundary-layer data,
//! splines, STL planes, CAD fuselages...) is parsed and skipped exactly.
//! Reading stops once the foils, foil polars and planes have been read (the
//! trailing operating points, boats and sails are never needed).
//!
//! The reader is bounds-checked everywhere: malformed input gives an `Err`
//! naming the byte offset and the item being read, never a panic, and element
//! counts are checked against the remaining data before anything is allocated.

mod fl5;
mod plr;
mod stream;
mod xfl;

use fl5::*;
use stream::*;
use xfl::*;

pub use foiley_app::interchange::{is_interchange, merge_into, read_avl, LegacyImport};
pub use fl5::read_fl5;
pub use plr::read_plr;
pub use xfl::read_xfl;

use std::path::Path;

use foiley_core::atmosphere::Fluid;
use foiley_core::{Spacing, Vec3};
use foiley_foil2d::{Foil, FoilPoint, FoilPolar};
use foiley_aero3d::analysis::{ExtraDrag, Method, PlanePolar, PlanePolarDef, PolarKind, RefDims};
pub use foiley_aero3d::export::{ConversionReport, ReportEntry};
use foiley_aero3d::geom::{FuseFrame, Inertia, NurbsBody, NurbsFrame};
use foiley_aero3d::xml::{xflr5_fin, XflrFin};
use foiley_aero3d::{Fuse, Plane, PointMass, Wing, WingKind, WingSection};

// ---------------------------------------------------------------------------
// intermediate objects and conversions
// ---------------------------------------------------------------------------

struct RawFoil {
    name: String,
    desc: String,
    /// deflection of the leading-edge flap, deg
    le_angle: f64,
    te_flap: bool,
    te_angle: f64,
    /// hinge x/c, y/t as fractions
    hinge: (f64, f64),
    x: Vec<f64>,
    y: Vec<f64>,
}

#[derive(Clone, Copy, Default)]
struct RawPt {
    alpha: f64,
    cd: f64,
    cdp: f64,
    cl: f64,
    cm: f64,
    xtr1: f64,
    xtr2: f64,
    cpmn: f64,
    re: f64,
    ctrl: f64,
}

struct RawPolar {
    foil: String,
    name: String,
    ptype: u8,
    re: f64,
    mach: f64,
    ncrit: f64,
    xtop: f64,
    xbot: f64,
    viscous: bool,
    te_flap: f64,
    pts: Vec<RawPt>,
}

fn push_foil(imp: &mut LegacyImport, f: RawFoil) {
    let name = if f.name.trim().is_empty() { format!("Foil {}", imp.foils.len() + 1) } else { f.name.trim().to_string() };
    let foil = Foil { name: name.clone(), x: f.x, y: f.y, hinge: if f.te_flap { Some(f.hinge) } else { None }, note: f.desc, recipe: None };
    if let Err(e) = foil.validate() {
        imp.warnings.push(format!("foil '{name}' skipped: {e}"));
        return;
    }
    if f.te_flap && f.te_angle.abs() > 1e-6 {
        imp.warnings.push(format!("foil '{name}': the trailing-edge flap deflection of {:.2} deg is not applied (base geometry imported, hinge kept)", f.te_angle));
    }
    if f.le_angle.abs() > 1e-6 {
        imp.warnings.push(format!("foil '{name}': the leading-edge flap deflection of {:.2} deg is not applied (base geometry imported)", f.le_angle));
    }
    // a later foil with the same name replaces the former one (as in xflr5)
    imp.foils.retain(|g| g.name != foil.name);
    imp.foils.push(foil);
}

fn push_polar(imp: &mut LegacyImport, p: RawPolar) {
    let mut polar = FoilPolar { name: p.name.trim().to_string(), foil: p.foil.trim().to_string(), polar_type: p.ptype, re: p.re, mach: p.mach, ncrit: p.ncrit, xtr_top: p.xtop, xtr_bot: p.xbot, viscous: p.viscous, ..Default::default() };
    let mut bad = 0;
    for q in &p.pts {
        let vals = [q.alpha, q.cl, q.cd, q.cdp, q.cm, q.xtr1, q.xtr2, q.cpmn, q.re, q.ctrl];
        if vals.iter().any(|v| !v.is_finite()) {
            bad += 1;
            continue;
        }
        let mach = if p.ptype == 2 && q.cl > 1e-9 { p.mach / q.cl.sqrt() } else { p.mach };
        let re = if q.re > 0.0 { q.re } else { p.re };
        polar.insert(FoilPoint {
            alpha: q.alpha,
            cl: q.cl,
            cd: q.cd,
            cdp: q.cdp,
            cdf: q.cd - q.cdp,
            cm: q.cm,
            xtr_top: q.xtr1,
            xtr_bot: q.xtr2,
            cpmin: q.cpmn,
            re,
            mach,
            flap: if p.ptype == 6 { q.ctrl } else { p.te_flap },
            ..Default::default()
        });
    }
    if bad > 0 {
        imp.warnings.push(format!("polar '{}' / '{}': {bad} point(s) with non-finite values skipped", polar.foil, polar.name));
    }
    imp.polars.retain(|q| !(q.foil == polar.foil && q.name == polar.name));
    imp.polars.push(polar);
}

fn xflr5_dist(k: i32) -> Spacing {
    match k {
        1 => Spacing::Cosine,
        2 => Spacing::MinusSine,
        -2 => Spacing::Sine,
        _ => Spacing::Uniform,
    }
}

fn flow5_dist(k: i32) -> Spacing {
    match k {
        1 => Spacing::Cosine,
        2 | 5 => Spacing::MinusSine,
        -2 | 6 => Spacing::Sine,
        3 | 4 => Spacing::Tanh,
        _ => Spacing::Uniform,
    }
}

fn panels(n: i32, lo: usize) -> usize {
    (n.max(0) as usize).max(lo)
}

/// Elliptic-frame approximation of control-point frames (x, points relative
/// to the fuse position): half width = max |y|, centre / half height from the
/// z extent.
fn ellipse_frames(frames: &[NurbsFrame]) -> Vec<FuseFrame> {
    let mut out: Vec<FuseFrame> = frames
        .iter()
        .filter(|f| !f.points.is_empty())
        .map(|f| {
            let hw = f.points.iter().map(|p| p.y.abs()).fold(0.0, f64::max);
            let zmax = f.points.iter().map(|p| p.z).fold(f64::MIN, f64::max);
            let zmin = f.points.iter().map(|p| p.z).fold(f64::MAX, f64::min);
            FuseFrame { x: f.x, z: 0.5 * (zmax + zmin), half_width: hw, half_height: 0.5 * (zmax - zmin) }
        })
        .filter(|f| f.x.is_finite() && f.z.is_finite() && f.half_width.is_finite() && f.half_height.is_finite())
        .collect();
    out.sort_by(|a, b| a.x.total_cmp(&b.x));
    out.dedup_by(|a, b| (a.x - b.x).abs() < 1e-9);
    out
}

/// Orient frames as our NURBS bodies expect: right half (y >= 0), points
/// ordered from the top of the section to the bottom.
fn normalize_nurbs_frames(frames: &mut [NurbsFrame]) {
    let flip_y = frames.iter().flat_map(|f| f.points.iter()).map(|p| p.y).fold(0.0, f64::max) <= 0.0;
    for f in frames.iter_mut() {
        if flip_y {
            for p in &mut f.points {
                p.y = -p.y;
            }
        }
        if let (Some(a), Some(b)) = (f.points.first(), f.points.last()) {
            if a.z < b.z {
                f.points.reverse();
            }
        }
    }
}

struct FuseSpec {
    name: String,
    position: Vec3,
    frames: Vec<NurbsFrame>,
    flat: bool,
    degree_u: i32,
    degree_v: i32,
    nx: usize,
    nh: usize,
    mass: f64,
}

fn make_fuse(s: FuseSpec, warnings: &mut Vec<String>) -> Option<Fuse> {
    let mut frames: Vec<NurbsFrame> = s.frames.into_iter().filter(|f| f.points.len() >= 2 && f.x.is_finite() && f.points.iter().all(|p| p.is_finite())).collect();
    frames.sort_by(|a, b| a.x.total_cmp(&b.x));
    normalize_nurbs_frames(&mut frames);
    if frames.len() < 2 {
        warnings.push(format!("fuselage '{}' skipped: fewer than 2 usable frames", s.name));
        return None;
    }
    // all frames must have the same number of control points for a tensor-product surface
    let np = frames.iter().map(|f| f.points.len()).min().unwrap_or(0);
    if frames.iter().any(|f| f.points.len() != np) {
        warnings.push(format!("fuselage '{}': frames have different point counts; truncated to {np} points", s.name));
        for f in &mut frames {
            f.points.truncate(np);
        }
    }
    let (du, dv) = if s.flat { (1, 1) } else { (s.degree_u, s.degree_v) };
    let du = if (1..=5).contains(&du) { du as usize } else { 3 };
    let dv = if (1..=5).contains(&dv) { dv as usize } else { 3 };
    let ell = ellipse_frames(&frames);
    Some(Fuse {
        name: if s.name.trim().is_empty() { "Fuselage".into() } else { s.name.trim().to_string() },
        position: s.position,
        frames: ell,
        exponent: if s.flat { 4.0 } else { 2.0 },
        nx: s.nx.max(2),
        nh: s.nh.max(4),
        mass: s.mass,
        nurbs: Some(NurbsBody { frames, degree_u: du, degree_v: dv }),
        ..Fuse::default_pod()
    })
}

fn finish_plane(mut plane: Plane, warnings: &mut Vec<String>) -> Option<Plane> {
    if plane.name.trim().is_empty() {
        plane.name = "Imported plane".into();
    }
    if plane.wings.is_empty() {
        warnings.push(format!("plane '{}' skipped: no usable wing", plane.name));
        return None;
    }
    if let Err(e) = plane.validate() {
        warnings.push(format!("plane '{}': {e}", plane.name));
    }
    Some(plane)
}

fn empty_plane(name: String, description: String) -> Plane {
    Plane { name, description, wings: vec![], fuses: vec![], point_masses: vec![] }
}

fn pm(tag: String, mass: f64, position: Vec3) -> PointMass {
    PointMass { tag, mass, position }
}

// ---------------------------------------------------------------------------
// plane polar definitions and the conversion report
// ---------------------------------------------------------------------------

/// A plane polar definition as stored by xflr5 (`WPolar`) or flow5
/// (`PlanePolar`), before mapping.
#[derive(Default)]
struct RawWPolar {
    source: &'static str,
    plane: String,
    name: String,
    method: Option<Method>,
    kind: Option<PolarKind>,
    kind_code: i32,
    /// xflr5's and flow5's lifting-line method
    lifting_line: bool,
    /// the reference area includes that of the second wing
    second_wing_area: bool,
    thin: bool,
    tilted: bool,
    neumann: bool,
    viscous: bool,
    on_the_fly: bool,
    visc_from_cl: Option<bool>,
    ignore_body: bool,
    ground: bool,
    free_surface: bool,
    height: f64,
    density: f64,
    /// kinematic viscosity, m^2/s
    kin_visc: f64,
    refdim: i32,
    ref_area: f64,
    ref_chord: f64,
    ref_span: f64,
    auto_inertia: bool,
    mass: f64,
    cog: Vec3,
    ixx: f64,
    iyy: f64,
    izz: f64,
    ixz: f64,
    /// xflr5 stability-polar control gains
    gains: Vec<f64>,
    inertia_gains: bool,
    nx_wake: i32,
    wake_len: f64,
    wake_factor: f64,
    qinf: f64,
    alpha: f64,
    beta: f64,
    phi: f64,
    extra: Vec<(String, f64, f64)>,
    /// flow5 preset flap angles, per wing then per flap
    flaps: Vec<Vec<f64>>,
    avl_controls: usize,
    ranges: usize,
    fuse_drag: bool,
    vorton: bool,
    npts: usize,
}

/// Map a stored plane polar onto a Foiley definition, reporting what does
/// not map.  `plane` is the imported plane.
fn map_wpolar(p: RawWPolar, plane: &Plane, rep: &mut ConversionReport) -> PlanePolar {
    let id = format!("plane polar '{}' / '{}'", p.plane, p.name);
    let src = p.source;
    let mut d = PlanePolarDef { name: p.name.trim().to_string(), ..Default::default() };
    match p.kind {
        Some(k) => d.kind = k,
        None => rep.approx(format!("{id}: polar type {}", p.kind_code), format!("unknown {src} polar type; imported as T1 (fixed speed)")),
    }
    match p.method {
        Some(m) => d.method = m,
        None => rep.approx(format!("{id}: analysis method"), format!("unknown {src} method; imported as VLM2")),
    }
    if p.lifting_line {
        rep.approx(format!("{id}: lifting-line method"), "Foiley has no lifting-line method; imported as VLM2");
    }
    if p.thin && d.method == Method::PanelP1 {
        rep.approx(format!("{id}: thin-surface panels"), "Foiley's panel methods model thick wing surfaces");
    }
    if p.qinf > 0.0 && p.qinf.is_finite() {
        d.velocity = p.qinf;
    }
    d.alpha = p.alpha;
    d.beta = p.beta;
    d.viscous = p.viscous;
    if let Some(v) = p.visc_from_cl {
        d.viscous_from_cl = v;
    }
    d.include_fuse = !p.ignore_body;
    d.ground_height = p.ground.then_some(p.height);
    if p.density > 0.0 && p.kin_visc > 0.0 {
        d.fluid = Fluid { rho: p.density, mu: p.density * p.kin_visc, ..Fluid::default() };
    } else {
        rep.approx(format!("{id}: fluid"), "density or viscosity missing; sea-level ISA used");
    }
    d.reference = match p.refdim {
        2 => RefDims::Projected,
        3 => RefDims::Custom { area: p.ref_area, span: p.ref_span, chord: p.ref_chord },
        _ => RefDims::Planform,
    };
    if p.second_wing_area && p.refdim != 3 && plane.wings.iter().any(|w| w.kind == WingKind::Other) {
        if p.ref_area > 0.0 && p.ref_span > 0.0 && p.ref_chord > 0.0 {
            d.reference = RefDims::Custom { area: p.ref_area, span: p.ref_span, chord: p.ref_chord };
            rep.approx(format!("{id}: reference area that includes the second wing"), format!("the stored area of {} m2 is used as a fixed reference; it does not follow later changes of the wings", p.ref_area));
        } else {
            rep.skip(format!("{id}: reference area that includes the second wing"), "the file has no reference dimensions; the main wing's area is used");
        }
    }
    if !p.auto_inertia {
        d.inertia = Some(Inertia { mass: p.mass, cog: p.cog, ixx: p.ixx, iyy: p.iyy, izz: p.izz, ixz: p.ixz, ..Default::default() });
    }
    if p.nx_wake > 0 {
        d.wake_panels = p.nx_wake as usize;
    }
    if p.wake_len > 0.0 && p.wake_len.is_finite() {
        d.wake_length = p.wake_len;
    }
    if p.wake_factor > 0.0 && p.wake_factor.is_finite() {
        d.wake_ratio = p.wake_factor;
    }
    d.extra_drag = p.extra.iter().filter(|e| e.1 * e.2 != 0.0).map(|e| ExtraDrag { name: e.0.clone(), area: e.1, cd: e.2 }).collect();
    d.fuse_drag = p.fuse_drag;
    if p.fuse_drag {
        rep.approx(format!("{id}: fuselage friction drag"), "Foiley's own estimate (turbulent flat plate x form factor) replaces the stored method");
    }
    for (iw, vals) in p.flaps.iter().enumerate() {
        for (k, v) in vals.iter().enumerate() {
            if *v != 0.0 {
                if iw < plane.wings.len() {
                    d.flaps.push(((iw, k), *v));
                } else {
                    rep.skip(format!("{id}: flap angle {v} deg on wing {}", iw + 1), "the plane has no such wing");
                }
            }
        }
    }
    if !d.flaps.is_empty() {
        rep.map(format!("{id}: {} preset flap angle(s) (flaps numbered from the left tip, as in {src})", d.flaps.len()));
    }
    if p.tilted {
        rep.skip(format!("{id}: tilted geometry"), "Foiley turns the freestream, not the geometry");
    }
    if p.neumann {
        rep.skip(format!("{id}: Neumann boundary condition"), "Foiley's panel methods have their own boundary condition");
    }
    if p.gains.iter().any(|g| *g != 0.0) {
        rep.skip(format!("{id}: {} control gain(s)", p.gains.len()), "xflr5 orders stability-polar gains by wing tilt and flap; set the T7 gains in the definition");
    }
    if p.inertia_gains {
        rep.skip(format!("{id}: inertia gains"), "mass and CoG control gains have no T7 equivalent; use a T6 range");
    }
    if p.avl_controls > 0 {
        rep.skip(format!("{id}: {} AVL-type control(s)", p.avl_controls), "set the T7 gains in the definition");
    }
    if p.ranges > 0 {
        rep.skip(format!("{id}: {} control range(s)", p.ranges), "set the T6 ranges in the definition");
    }
    if p.on_the_fly {
        rep.approx(format!("{id}: viscous data computed on the fly"), "Foiley interpolates the project's 2D polars (generate them with the auto-polar tool)");
    }
    if p.vorton {
        rep.skip(format!("{id}: vorton wake"), "use the free-wake relaxation instead");
    }
    if p.free_surface {
        rep.skip(format!("{id}: free-surface effect"), "no free-surface model");
    }
    if p.phi != 0.0 {
        rep.skip(format!("{id}: bank angle {} deg", p.phi), "no bank angle in Foiley definitions");
    }
    if d.kind == PolarKind::List {
        rep.approx(format!("{id}: T8 point list"), "the list is not stored in the definition; add the points in Foiley");
    }
    if p.npts > 0 {
        rep.skip(format!("{id}: {} computed point(s)", p.npts), "results are not imported; run the polar in Foiley");
    }
    rep.approx(format!("{id}: sweep range"), format!("{src} does not store the sweep with the definition; the default range is used"));
    rep.map(format!("{id} -> T{} {} definition", d.kind.number(), d.method.short()));
    PlanePolar { name: d.name.clone(), plane: p.plane.trim().to_string(), def: Some(d), ..Default::default() }
}

/// Attach a polar definition to its plane, or report it skipped.
fn push_wpolar(imp: &mut LegacyImport, p: RawWPolar) {
    let plane = p.plane.trim().to_string();
    match imp.planes.iter().find(|pl| pl.name == plane) {
        Some(owner) => {
            let mut rep = std::mem::take(&mut imp.report);
            let pp = map_wpolar(p, owner, &mut rep);
            imp.report = rep;
            imp.plane_polars.retain(|q| !(q.plane == pp.plane && q.name == pp.name));
            imp.plane_polars.push(pp);
        }
        None => imp.report.skip(format!("plane polar '{plane}' / '{}'", p.name), "its plane was not imported"),
    }
}

/// Fill the report with the objects kept and the reader's remarks.
fn finish_report(imp: &mut LegacyImport) {
    let mut mapped: Vec<String> = imp.foils.iter().map(|f| format!("foil '{}'", f.name)).collect();
    mapped.extend(imp.polars.iter().map(|p| format!("2D polar '{}' / '{}' ({} points)", p.foil, p.name, p.points.len())));
    mapped.extend(imp.planes.iter().map(|p| format!("plane '{}' ({} wing(s), {} body(ies), {} point mass(es))", p.name, p.wings.len(), p.fuses.len(), p.point_masses.len())));
    mapped.append(&mut imp.report.mapped);
    imp.report.mapped = mapped;
    for w in &imp.warnings {
        let (item, reason) = match w.split_once(": ") {
            Some((a, b)) => (a.to_string(), b.to_string()),
            None => (w.clone(), String::new()),
        };
        let l = w.to_lowercase();
        if l.contains("skipped") || l.contains("ignored") {
            let reason = if reason.is_empty() { "not supported".to_string() } else { reason };
            imp.report.skip(item, reason);
        } else {
            imp.report.approx(item, reason);
        }
    }
}

// ---------------------------------------------------------------------------
// dispatch
// ---------------------------------------------------------------------------

/// Read any supported legacy file, choosing the reader from the extension
/// (`.xfl`, `.fl5`, `.plr`) or, failing that, from the file header.
pub fn read_any(path: &Path) -> Result<LegacyImport, String> {
    let bytes = std::fs::read(path).map_err(|e| format!("cannot read {}: {e}", path.display()))?;
    let ext = path.extension().and_then(|e| e.to_str()).unwrap_or("").to_ascii_lowercase();
    match ext.as_str() {
        "avl" => read_avl(&String::from_utf8_lossy(&bytes), path.parent()),
        "xfl" => read_xfl(&bytes),
        "fl5" => read_fl5(&bytes),
        "plr" => read_plr(&bytes),
        "wpa" => Err("old xflr5 .wpa projects are not supported; open the file in xflr5 v6 and save it as .xfl".into()),
        _ => {
            if bytes.len() < 4 {
                return Err(format!("{}: file too short", path.display()));
            }
            let be = i32::from_be_bytes([bytes[0], bytes[1], bytes[2], bytes[3]]);
            let le = i32::from_le_bytes([bytes[0], bytes[1], bytes[2], bytes[3]]);
            if (200001..=210000).contains(&be) {
                read_xfl(&bytes)
            } else if (500001..=501000).contains(&be) {
                read_fl5(&bytes)
            } else if (100000..600000).contains(&le) {
                read_plr(&bytes)
            } else {
                Err(format!("{}: not an xflr5 / flow5 .xfl, .fl5 or .plr file", path.display()))
            }
        }
    }
}

/// Import an `.xfl`, `.fl5`, `.plr` or `.avl` file into a project (in
/// process; `foiley_app::interchange::import_into` runs this binary).
pub fn import_into(proj: &mut foiley_app::Project, path: &Path) -> Result<ConversionReport, String> {
    let imp = read_any(path)?;
    Ok(merge_into(proj, imp, path))
}

// ---------------------------------------------------------------------------
// tests
// ---------------------------------------------------------------------------

#[cfg(test)]
mod tests {
    use super::*;

    /// QDataStream-style writer mirroring the C++ store code.
    struct W {
        b: Vec<u8>,
        le: bool,
        dbl: bool,
    }

    impl W {
        fn new(le: bool, dbl: bool) -> W {
            W { b: Vec::new(), le, dbl }
        }
        fn i(&mut self, v: i32) -> &mut Self {
            let a = if self.le { v.to_le_bytes() } else { v.to_be_bytes() };
            self.b.extend_from_slice(&a);
            self
        }
        fn is(&mut self, n: usize, v: i32) -> &mut Self {
            for _ in 0..n {
                self.i(v);
            }
            self
        }
        fn bo(&mut self, v: bool) -> &mut Self {
            self.b.push(v as u8);
            self
        }
        fn bos(&mut self, n: usize, v: bool) -> &mut Self {
            for _ in 0..n {
                self.bo(v);
            }
            self
        }
        fn f(&mut self, v: f64) -> &mut Self {
            let a = if self.le { v.to_le_bytes() } else { v.to_be_bytes() };
            self.b.extend_from_slice(&a);
            self
        }
        fn fs(&mut self, n: usize, v: f64) -> &mut Self {
            for _ in 0..n {
                self.f(v);
            }
            self
        }
        /// C++ float
        fn fl(&mut self, v: f64) -> &mut Self {
            if self.dbl {
                return self.f(v);
            }
            let a = if self.le { (v as f32).to_le_bytes() } else { (v as f32).to_be_bytes() };
            self.b.extend_from_slice(&a);
            self
        }
        fn s(&mut self, v: &str) -> &mut Self {
            let u: Vec<u16> = v.encode_utf16().collect();
            let n = (u.len() * 2) as u32;
            let a = if self.le { n.to_le_bytes() } else { n.to_be_bytes() };
            self.b.extend_from_slice(&a);
            for c in u {
                let a = if self.le { c.to_le_bytes() } else { c.to_be_bytes() };
                self.b.extend_from_slice(&a);
            }
            self
        }
        fn cs(&mut self, v: &str) -> &mut Self {
            self.b.push(v.len() as u8);
            self.b.extend_from_slice(v.as_bytes());
            self
        }
        fn color(&mut self) -> &mut Self {
            self.b.push(1);
            for c in [255u16, 10, 20, 30, 0] {
                let a = if self.le { c.to_le_bytes() } else { c.to_be_bytes() };
                self.b.extend_from_slice(&a);
            }
            self
        }
    }

    /// 21-point symmetric test foil in Selig order.
    fn test_foil() -> (Vec<f64>, Vec<f64>) {
        let mut x = Vec::new();
        let mut y = Vec::new();
        for k in 0..21 {
            let t = std::f64::consts::PI * k as f64 / 20.0;
            let xc = 0.5 * (1.0 + t.cos());
            let yt = 0.6 * (0.2969 * xc.sqrt() - 0.126 * xc - 0.3516 * xc * xc + 0.2843 * xc.powi(3) - 0.1036 * xc.powi(4)) * 0.2;
            x.push(xc);
            y.push(if k <= 10 { yt } else { -yt });
        }
        (x, y)
    }

    const PTS: [[f64; 4]; 3] = [[-2.0, 0.1, 0.009, 0.004], [0.0, 0.3, 0.008, 0.003], [2.0, 0.5, 0.0085, 0.0035]]; // alpha, cl, cd, cdp

    // ---------------- xflr5 .xfl writers ----------------

    fn x_style_xfl(w: &mut W) {
        w.i(0).i(1).i(0).color().bo(true);
    }
    fn x_style_fl5(w: &mut W) {
        w.i(500001).i(0).i(1).i(0).color().bo(true).s("");
    }
    fn x_foil(w: &mut W, name: &str, flap: bool) {
        let (x, y) = test_foil();
        w.i(100007).s(name).s("test foil");
        x_style_xfl(w);
        w.bo(false).bo(false).bo(flap);
        w.f(0.0).f(20.0).f(50.0);
        w.f(5.0).f(75.0).f(50.0);
        w.i(x.len() as i32);
        for k in 0..x.len() {
            w.f(x[k]).f(y[k]);
        }
    }
    fn x_polar(w: &mut W, foil: &str, name: &str) {
        w.i(100005).s(foil).s(name);
        x_style_xfl(w);
        w.i(1).i(1).i(1);
        w.f(200000.0).f(0.1).f(0.0).f(1.0).f(1.0).f(9.0);
        w.i(PTS.len() as i32);
        for p in PTS {
            w.fl(p[0]).fl(p[2]).fl(p[3]).fl(p[1]).fl(-0.05);
            w.fl(0.6).fl(0.9).fl(0.0).fl(-0.8).fl(200000.0).fl(0.25);
        }
        w.is(19, 0).fs(50, 0.0);
    }
    /// sections: (y, chord, offset, dihedral, twist, foil)
    fn x_wing(w: &mut W, name: &str, secs: &[(f64, f64, f64, f64, f64, &str)], mass: f64, ty: i32) {
        w.i(100001).s(name).s("").color().bo(true);
        w.i(secs.len() as i32);
        for s in secs {
            w.s(s.5).s(s.5).f(s.1).f(s.0).f(s.2).f(s.3).f(s.4).i(7).i(9).i(1).i(-2);
        }
        w.f(mass);
        w.i(1).f(0.05).f(0.1).f(0.2).f(0.0).s("servo");
        w.i(1).is(18, 0).i(ty).fs(50, 0.0);
    }
    fn x_body(w: &mut W) {
        w.i(100006).s("Pod").s("").color().i(2).i(0).i(19).i(11).f(0.0);
        w.i(3).is(3, 4);
        let frames = [(0.0, 0.01), (0.3, 0.05), (0.9, 0.02)];
        w.i(frames.len() as i32);
        for (x, r) in frames {
            w.i(5).f(x).i(1000).i(3);
            w.fl(x).fl(0.0).fl(r);
            w.fl(x).fl(r).fl(0.0);
            w.fl(x).fl(0.0).fl(-r);
        }
        w.f(0.3);
        w.i(1).f(0.2).f(0.1).f(0.0).f(0.0).s("battery");
        w.i(1).is(17, 0).i(3).i(3).fs(50, 0.0);
    }
    fn x_plane(w: &mut W) {
        w.i(100002).s("Glider").s("an xfl plane");
        x_style_fl5(w);
        x_wing(w, "Main", &[(0.0, 0.25, 0.0, 2.0, 0.0, "F1"), (1.0, 0.15, 0.05, 0.0, -1.0, "F1")], 0.5, 0);
        x_wing(w, "", &[(0.0, 0.2, 0.0, 0.0, 0.0, "F1"), (0.5, 0.1, 0.0, 0.0, 0.0, "F1")], 0.0, 1);
        x_wing(w, "Stab", &[(0.0, 0.12, 0.0, 0.0, 0.0, "F1"), (0.3, 0.08, 0.02, 0.0, 0.0, "F1")], 0.05, 2);
        x_wing(w, "Fin", &[(0.0, 0.15, 0.0, 0.0, 0.0, "F1"), (0.2, 0.1, 0.05, 0.0, 0.0, "F1")], 0.03, 3);
        // biplane, stab, fin, double fin, sym fin, -
        w.bo(false).bo(true).bo(true).bo(true).bo(false).bo(false);
        for (p, t) in [([0.0, 0.0, 0.0], 1.5), ([0.0, 0.0, 0.0], 0.0), ([0.9, 0.0, 0.02], -1.0), ([0.95, 0.15, 0.0], 0.0)] {
            w.f(p[0]).f(p[1]).f(p[2]).f(t);
        }
        w.bo(true).f(-0.2).f(-0.01).s("Pod");
        x_body(w);
        w.i(1).f(0.4).f(-0.1).f(0.0).f(0.0).s("ballast");
        w.is(20, 0).fs(50, 0.0);
    }
    fn x_wpolar(w: &mut W) {
        w.i(200014).s("Glider").s("T1").f(0.5).f(0.2).f(2.0);
        x_style_xfl(w);
        w.i(2).i(1).bos(7, false).f(0.0).f(1.225).f(1.5e-5).i(1).bo(true).f(1.0).f(0.1).f(0.0).f(0.0).fs(4, 0.0);
        w.i(1).f(0.0).i(1).f(100.0).f(1.1).f(10.0).f(0.0).f(0.0);
        w.i(2).fs(2 * 36, 0.5);
        w.is(19, 0).i(0).fs(35, 0.0).fs(4, 0.0).fs(4, 0.0).fs(7, 0.0);
    }
    fn x_popp(w: &mut W) {
        w.i(200002).s("Glider").s("T1");
        x_style_xfl(w);
        w.bo(false).bo(false).bo(true).bo(false).i(1).i(2).i(2).i(2).fs(5, 1.0);
        w.fl(0.1).fl(0.2).fl(0.3).fl(0.1).fl(0.2).fl(0.3);
        w.i(1);
        // WingOpp
        w.i(200001).s("Main").s("T1").i(2).bo(false).i(2).i(2).i(0).i(1).f(0.0).f(1.1).fs(19, 0.0);
        w.fs(2 * 22, 0.3).i(1).f(0.0).is(20, 0).fs(50, 0.0);
        w.i(0).i(0).i(0);
        w.fs(14 + 18, 0.0).i(0).fs(6 + 8 + 32 + 1 + 80, 0.0).is(20, 0).fs(2 + 4 + 44, 0.0);
    }
    fn xfl_bytes() -> Vec<u8> {
        let mut w = W::new(false, true);
        w.i(200002).is(6, 0);
        x_wpolar(&mut w);
        w.i(1);
        x_plane(&mut w);
        w.i(1);
        x_wpolar(&mut w);
        w.i(1);
        x_popp(&mut w);
        w.i(2);
        x_foil(&mut w, "F1", false);
        x_foil(&mut w, "F2 flap", true);
        w.i(1);
        x_polar(&mut w, "F1", "T1_Re0.200_M0.10_N9.0");
        w.b
    }

    #[test]
    fn xfl_project() {
        let imp = read_xfl(&xfl_bytes()).unwrap();
        assert_eq!(imp.foils.len(), 2);
        assert_eq!(imp.foils[0].name, "F1");
        assert_eq!(imp.foils[0].x.len(), 21);
        assert_eq!(imp.foils[0].hinge, None);
        let h = imp.foils[1].hinge.unwrap();
        assert!((h.0 - 0.75).abs() < 1e-12 && (h.1 - 0.5).abs() < 1e-12);
        assert!(imp.warnings.iter().any(|w| w.contains("flap deflection")));

        assert_eq!(imp.polars.len(), 1);
        let p = &imp.polars[0];
        assert_eq!((p.foil.as_str(), p.polar_type), ("F1", 1));
        assert!((p.re - 2e5).abs() < 1e-6 && (p.ncrit - 9.0).abs() < 1e-12);
        assert_eq!(p.points.len(), 3);
        assert!((p.points[1].cl - 0.3).abs() < 1e-12);
        assert!((p.points[1].cdf - 0.005).abs() < 1e-12);

        assert_eq!(imp.planes.len(), 1);
        let pl = &imp.planes[0];
        assert_eq!(pl.name, "Glider");
        // main + elevator + double fin (2)
        assert_eq!(pl.wings.len(), 4, "{:?}", pl.wings.iter().map(|w| &w.name).collect::<Vec<_>>());
        let m = &pl.wings[0];
        assert_eq!(m.kind, WingKind::Main);
        assert!((m.ry - 1.5).abs() < 1e-12);
        assert!((m.sections[1].y - 1.0).abs() < 1e-12 && (m.sections[0].dihedral - 2.0).abs() < 1e-12);
        assert_eq!((m.sections[0].nx, m.sections[0].ny), (7, 9));
        assert_eq!((m.sections[0].xdist, m.sections[0].ydist), (Spacing::Cosine, Spacing::Sine));
        assert!((m.mass - 0.5).abs() < 1e-12 && m.point_masses.len() == 1);
        let e = &pl.wings[1];
        assert_eq!(e.kind, WingKind::Elevator);
        assert!((e.position.x - 0.9).abs() < 1e-12 && (e.ry + 1.0).abs() < 1e-12);
        let (fl, fr) = (&pl.wings[2], &pl.wings[3]);
        assert_eq!(fl.kind, WingKind::Fin);
        // the left half turned up, and its mirror image
        assert!((fl.rx + 90.0).abs() < 1e-12 && !fl.two_sided && fl.left_half && fl.close_inner);
        assert!((fr.rx - 90.0).abs() < 1e-12 && !fr.two_sided && !fr.left_half && fr.rz == -fl.rz);
        for (a, b) in fl.frames(true).iter().zip(fr.frames(false)) {
            let (a, b) = (a.te(), b.te());
            assert!((a.x - b.x).abs() < 1e-12 && (a.y + b.y).abs() < 1e-12 && (a.z - b.z).abs() < 1e-12 && a.z >= fl.position.z);
        }
        assert!((fl.position.y + 0.15).abs() < 1e-12 && (fr.position.y - 0.15).abs() < 1e-12);
        assert_eq!(pl.fuses.len(), 1);
        let f = &pl.fuses[0];
        assert!((f.position.x + 0.2).abs() < 1e-12 && (f.position.z + 0.01).abs() < 1e-12);
        let nb = f.nurbs.as_ref().unwrap();
        assert_eq!(nb.frames.len(), 3);
        assert_eq!(nb.frames[1].points.len(), 3);
        assert_eq!(f.frames.len(), 3);
        assert!((f.frames[1].half_width - 0.05).abs() < 1e-12 && (f.frames[1].half_height - 0.05).abs() < 1e-12);
        assert_eq!((f.nx, f.nh), (19, 11));
        assert!((f.mass - 0.3).abs() < 1e-12);
        // plane mass + body mass (offset by the body position)
        assert_eq!(pl.point_masses.len(), 2);
        let bm = pl.point_masses[1].position;
        assert!((bm.x + 0.1).abs() < 1e-12 && bm.y.abs() < 1e-12 && (bm.z + 0.01).abs() < 1e-12, "{bm:?}");
        pl.validate().unwrap();
    }

    #[test]
    fn xfl_format_200001() {
        let mut w = W::new(false, true);
        w.i(200001).is(6, 0);
        w.i(1).i(2).f(1.0).f(10.0).f(0.0).f(0.0).f(0.0).fl(1.225).fl(1.5e-5).f(0.0).f(0.0).bo(false).bo(false);
        w.i(0).i(0).i(0).i(1);
        x_foil(&mut w, "F1", false);
        w.i(0);
        let imp = read_xfl(&w.b).unwrap();
        assert_eq!(imp.foils.len(), 1);
    }

    // ---------------- flow5 .fl5 writers ----------------

    fn f_style(w: &mut W) {
        w.i(500756).i(0).i(1).i(0).color().bo(true).s("tag");
    }
    fn f_foil(w: &mut W, name: &str, flap: bool) {
        let (x, y) = test_foil();
        w.i(500753).s(name).s("fl5 foil").i(0).i(10).i(0).color().bo(true);
        w.bo(false).bo(false).bo(flap);
        w.f(0.0).f(0.2).f(0.5).f(0.0).f(0.7).f(0.5);
        w.f(0.0).i(3);
        w.i(x.len() as i32);
        for k in 0..x.len() {
            w.f(x[k]).f(y[k]);
        }
    }
    fn f_polar(w: &mut W, foil: &str, name: &str, ty: i32) {
        w.i(500750).s(foil).s(name);
        f_style(w);
        w.i(ty).i(0).i(1).i(1);
        w.f(300000.0).f(0.0).f(0.0).f(1.0).f(1.0).f(9.0);
        w.i(0).i(12).i(PTS.len() as i32);
        for (k, p) in PTS.iter().enumerate() {
            w.fl(p[0]).fl(p[2]).fl(p[3]).fl(p[1]).fl(-0.05).fl(0.0).fl(-0.8).fl(300000.0).fl(0.25).fl(k as f64 * 5.0);
            w.fl(0.6).fl(0.9).fl(0.5).fl(0.6).fl(1.0).fl(1.0);
        }
        w.i(0).i(1).f(0.0);
    }
    fn f_spline(w: &mut W) {
        w.i(500001);
        f_style(w);
        w.bo(false).i(79).i(2).f(0.0).f(0.0).f(1.0).f(0.0).i(2).f(1.0).f(1.0).bo(false).bo(false).f(0.0).i(0).i(0).i(0).i(0);
    }
    fn f_bspline(w: &mut W) {
        f_spline(w);
        w.i(3).i(0).i(0);
    }
    fn f_planepolar(w: &mut W) {
        // Polar3d v750
        w.i(500750).s("T1");
        f_style(w);
        w.i(5).bo(true).bo(true).bo(false).i(1).i(1).s("wheels").f(0.01).f(0.5);
        w.bo(false).bo(false).f(0.0).f(0.0).f(1.225).f(1.5e-5).f(0.0).f(0.0).bo(true).f(1.0).fs(3, 0.0).fs(6, 0.0);
        w.bo(true).bo(false).f(9.0).f(1.0).f(1.0).bo(false).i(1).f(100.0).f(1.1).bo(false).fs(4, 0.0).i(10).bo(false);
        w.bos(9, false).is(20, 0).fs(20, 0.0);
        // PlanePolar v750
        w.s("Plane").f(10.0).f(0.0).bo(false).bo(true).i(1).f(0.5).f(0.2).f(2.0);
        w.i(1).i(500750).s("flaps").i(2).f(0.0).f(5.0);
        w.i(0).bo(false);
        w.i(1).i(1).s("a").f(0.0).f(1.0);
        w.i(4);
        for n in ["Vinf", "alpha", "beta", "phi"] {
            w.s(n).f(0.0).f(1.0);
        }
        w.i(0).bo(true).bo(false).i(1).i(0);
        w.i(1).i(500750).fs(27, 0.1).fs(7, 0.2).fs(16, 0.0);
        w.bo(false);
        f_bspline(w);
        w.bo(true).bo(true).f(0.0).bos(10, false).is(20, 0).fs(20, 0.0);
    }
    fn f_inertia(w: &mut W, mass: f64, pm: Option<(&str, f64, [f64; 3])>) {
        w.i(500001).f(mass).fs(3, 0.0).fs(6, 0.0);
        match pm {
            Some((t, m, p)) => {
                w.i(1).f(m).f(p[0]).f(p[1]).f(p[2]).s(t);
            }
            None => {
                w.i(0);
            }
        }
        w.i(5).is(5, 0).i(5).fs(5, 0.0);
    }
    fn f_part(w: &mut W, name: &str, mass: f64, pm: Option<(&str, f64, [f64; 3])>) {
        w.i(500757).s(name).s("");
        f_style(w);
        f_inertia(w, mass, pm);
        w.bo(true).bo(false).f(0.01).f(0.1).i(23).f(0.01).f(0.1).i(23).i(0).i(1).f(1.0);
    }
    fn f_wing(w: &mut W, name: &str, secs: &[(f64, f64, f64, &str)], two_sided: bool, ty: i32, pos: [f64; 3], rot: [f64; 3]) {
        f_part(w, name, 0.4, Some(("lead", 0.01, [0.1, 0.0, 0.0])));
        w.i(500001).bo(true).i(secs.len() as i32);
        for s in secs {
            w.i(500001).s(s.3).s(s.3).f(s.1).f(s.0).f(s.2).f(1.0).f(0.0).i(13).i(11).i(4).i(6).i(0);
        }
        w.bo(two_sided).bo(!two_sided).bo(false).i(ty);
        w.f(pos[0]).f(pos[1]).f(pos[2]).f(rot[0]).f(rot[1]).f(rot[2]);
        w.i(2).i(1).i(0).i(0);
    }
    fn f_fuse_nurbs(w: &mut W) {
        f_part(w, "Body", 0.25, Some(("rx", 0.1, [0.3, 0.0, 0.0])));
        w.i(500003).f(-0.25).f(0.0).f(0.0).fs(3, 0.0);
        w.i(500001).bo(false).fs(6, 0.1).is(4, 0);
        w.f(0.05).i(0).i(0);
        w.i(500001).i(2);
        // NURBS
        w.i(500001).color().i(3).i(2).f(0.0).f(0.0).f(1.0).f(1.0).i(0).i(1).i(0);
        let frames = [(0.0, 0.01), (0.4, 0.05), (1.0, 0.01)];
        w.i(frames.len() as i32);
        for (x, r) in frames {
            w.i(500001).f(x).f(0.0).f(0.0).f(0.0).i(4);
            w.f(x).f(0.0).f(r).f(x).f(r * 0.9).f(r * 0.5).f(x).f(r).f(-r * 0.3).f(x).f(0.0).f(-r);
            w.i(0).i(0);
        }
        w.i(0).i(0);
        w.i(25).i(9);
        w.is(4, 3).is(3, 8).i(0).i(0);
    }
    fn f_panels(w: &mut W, n: usize) {
        w.i(500001).i(n as i32);
        for k in 0..n {
            w.fl(k as f64).fl(0.0).fl(0.0).fl(0.0).fl(1.0).fl(0.0).fl(0.0).fl(0.0).fl(1.0).bo(true);
        }
        w.i(0).i(0);
    }
    fn f_plane(w: &mut W) {
        w.i(500003).i(2).s(" Flow plane ").s("desc").i(0).i(1).i(0).color();
        f_wing(w, "Wing", &[(0.0, 0.3, 0.0, "N1"), (1.5, 0.2, 0.05, "N1")], true, 0, [0.0, 0.0, 0.0], [0.0, 2.0, 0.0]);
        f_wing(w, "Fin", &[(0.0, 0.2, 0.0, "N1"), (0.3, 0.1, 0.05, "N1")], false, 3, [1.0, 0.0, 0.0], [-90.0, 0.0, 0.0]);
        w.i(1).i(100005);
        f_fuse_nurbs(w);
        f_panels(w, 2);
        w.bo(true);
        f_inertia(w, 0.0, Some(("nose", 0.2, [-0.2, 0.0, 0.0])));
        w.i(1).i(1).i(0);
    }
    fn f_plane_stl(w: &mut W) {
        w.i(500005).s("STL thing").s("").color();
        f_style(w);
        w.bo(false).fs(3, 1.0).f(2.0).fs(3, 1.0);
        f_inertia(w, 1.0, None);
        // mesh
        w.i(500002).i(3);
        for k in 0..3 {
            w.i(k).fl(0.0).fl(0.0).fl(0.0).fl(0.0).fl(0.0).fl(1.0).bo(false).i(1).i(0).i(1).i(0);
        }
        w.i(1).i(0).i(0).i(1).i(2).i(-1).i(-1).i(-1).bo(true).bo(false).i(-1).i(4);
        w.i(500002).i(1).fs(9, 0.0);
        w.i(0).i(0);
    }
    fn f_opp(w: &mut W) {
        w.i(0);
        w.i(500750).s("N1").s("T1");
        f_style(w);
        w.i(0).f(1e5).f(0.0).f(2.0).f(0.0).bo(true).bo(true).fs(10, 0.1);
        w.i(1).i(0).bo(false).fl(1.0).fl(0.0).fl(0.0).fl(1.0);
        w.i(2).fs(4, 0.2).fs(4, 0.3);
        w.i(500001).i(10).i(10).i(1).i(1).i(0).fs(4, 0.0).fs(2, 0.0).i(0).i(0);
        w.i(0).i(0);
    }
    fn fl5_bytes(with_stl: bool) -> Vec<u8> {
        let mut w = W::new(false, true);
        w.i(500754);
        f_polar(&mut w, "", "", 1);
        f_planepolar(&mut w);
        w.s("");
        // spline foil
        w.i(500001);
        f_style(&mut w);
        f_bspline(&mut w);
        f_bspline(&mut w);
        w.bos(5, false).i(0).i(0);
        f_bspline(&mut w);
        f_bspline(&mut w);
        f_bspline(&mut w);
        f_spline(&mut w);
        w.i(0).i(0);
        w.i(0).i(0);
        // 2d objects
        w.i(500750).i(2);
        f_foil(&mut w, "N1", false);
        f_foil(&mut w, "N1 flap", true);
        w.i(2);
        f_polar(&mut w, "N1", "T1", 1);
        f_polar(&mut w, "N1 flap", "T6", 6);
        w.i(1);
        f_opp(&mut w);
        // planes
        w.i(if with_stl { 2 } else { 1 });
        if with_stl {
            w.i(1);
            f_plane_stl(&mut w);
        }
        w.i(0);
        f_plane(&mut w);
        w.b
    }

    #[test]
    fn fl5_project() {
        let imp = read_fl5(&fl5_bytes(true)).unwrap();
        assert_eq!(imp.foils.len(), 2);
        assert_eq!(imp.foils[1].hinge, Some((0.7, 0.5)));
        assert_eq!(imp.polars.len(), 2);
        assert_eq!(imp.polars[0].points.len(), 3);
        assert!((imp.polars[0].re - 3e5).abs() < 1e-6 && imp.polars[0].viscous);
        let t6 = &imp.polars[1];
        assert_eq!(t6.polar_type, 6);
        assert_eq!(t6.points.iter().map(|p| p.flap).collect::<Vec<_>>(), vec![0.0, 5.0, 10.0]);
        assert!(imp.warnings.iter().any(|w| w.contains("STL")));
        assert_eq!(imp.planes.len(), 1);
        let pl = &imp.planes[0];
        assert_eq!(pl.name, "Flow plane");
        assert_eq!(pl.wings.len(), 2);
        let (m, f) = (&pl.wings[0], &pl.wings[1]);
        assert!(m.two_sided && (m.ry - 2.0).abs() < 1e-12 && (m.mass - 0.4).abs() < 1e-12);
        assert_eq!(m.point_masses.len(), 1);
        assert_eq!((m.sections[0].nx, m.sections[0].ny, m.sections[0].xdist, m.sections[0].ydist), (13, 11, Spacing::Tanh, Spacing::Sine));
        assert_eq!(f.kind, WingKind::Fin);
        assert!(!f.two_sided && f.left_half && f.close_inner && (f.rx + 90.0).abs() < 1e-12);
        assert_eq!(pl.fuses.len(), 1);
        let fu = &pl.fuses[0];
        assert!((fu.position.x + 0.25).abs() < 1e-12 && (fu.mass - 0.25).abs() < 1e-12);
        let nb = fu.nurbs.as_ref().unwrap();
        assert_eq!((nb.frames.len(), nb.frames[0].points.len(), nb.degree_u, nb.degree_v), (3, 4, 3, 2));
        assert!((fu.frames[1].half_width - 0.05).abs() < 1e-12);
        assert_eq!((fu.nx, fu.nh), (25, 9));
        // fuse point mass + plane point mass
        assert_eq!(pl.point_masses.len(), 2);
        assert!((pl.point_masses[0].position.x - 0.05).abs() < 1e-12);
        pl.validate().unwrap();
    }

    // ---------------- .plr writers ----------------

    fn plr_v6_bytes() -> Vec<u8> {
        let (x, y) = test_foil();
        let mut w = W::new(true, false);
        w.i(100002).i(1);
        w.i(1006).cs("P1").cs("legacy").i(0).i(1).i(0x123456).i(1).i(0).i(0);
        w.i(0).fl(0.0).fl(20.0).fl(50.0);
        w.i(1).fl(3.0).fl(80.0).fl(40.0).fl(1.0).fl(1.0).fl(9.0);
        w.i(x.len() as i32);
        for k in 0..x.len() {
            w.fl(x[k]).fl(y[k]);
        }
        w.i(0);
        w.i(1);
        w.i(1005).cs("P1").cs("T2 polar").i(2).i(2).i(2).i(150000).fl(0.0).fl(0.0).i(PTS.len() as i32 + 1).fl(7.0).fl(1.0).fl(0.5);
        x_style_xfl(&mut w);
        for p in PTS.iter().chain(std::iter::once(&PTS[0])) {
            w.fl(p[0]).fl(p[2]).fl(p[3]).fl(p[1]).fl(0.0).fl(0.6).fl(0.9).fl(0.0).fl(-0.8).fl(150000.0).fl(0.25);
        }
        w.f(7.0).f(1.0).f(0.5);
        w.b
    }

    fn plr_v7_bytes() -> Vec<u8> {
        let mut w = W::new(true, false);
        w.i(500001).i(1);
        f_foil(&mut w, "Q1", true);
        w.i(1);
        f_polar(&mut w, "Q1", "T1", 1);
        w.b
    }

    #[test]
    fn plr_files() {
        let imp = read_plr(&plr_v6_bytes()).unwrap();
        assert_eq!(imp.foils.len(), 1);
        assert_eq!(imp.foils[0].note, "legacy");
        let h = imp.foils[0].hinge.unwrap();
        assert!((h.0 - 0.8).abs() < 1e-6 && (h.1 - 0.4).abs() < 1e-6);
        let p = &imp.polars[0];
        assert_eq!((p.polar_type, p.points.len()), (2, 3)); // duplicate alpha dropped
        assert!((p.ncrit - 7.0).abs() < 1e-12 && (p.xtr_bot - 0.5).abs() < 1e-12 && (p.re - 150000.0).abs() < 1e-9);
        assert!((p.points[2].cl - 0.5).abs() < 1e-6);
        assert!((p.points[2].mach - 0.0).abs() < 1e-12);

        let v7 = plr_v7_bytes();
        let imp = read_plr(&v7).unwrap();
        assert_eq!(imp.foils.len(), 1);
        assert_eq!(imp.foils[0].hinge, Some((0.7, 0.5)));
        assert_eq!(imp.polars[0].points.len(), 3);
        assert!(imp.warnings.is_empty());

        // flow5 on Windows writes .plr files in text mode: \n -> \r\n
        assert!(v7.contains(&b'\n'));
        let mut crlf = Vec::new();
        for &c in &v7 {
            if c == b'\n' {
                crlf.push(b'\r');
            }
            crlf.push(c);
        }
        let imp = read_plr(&crlf).unwrap();
        assert_eq!(imp.polars[0].points.len(), 3);
        assert!(!imp.warnings.is_empty());
    }

    #[test]
    fn read_any_dispatch() {
        let dir = std::env::temp_dir().join(format!("foiley_legacy_io_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let cases: Vec<(&str, Vec<u8>)> = vec![("a.xfl", xfl_bytes()), ("b.fl5", fl5_bytes(false)), ("c.plr", plr_v6_bytes()), ("d.bin", fl5_bytes(false)), ("e", plr_v7_bytes())];
        for (name, b) in &cases {
            let p = dir.join(name);
            std::fs::write(&p, b).unwrap();
            let imp = read_any(&p).unwrap_or_else(|e| panic!("{name}: {e}"));
            assert!(!imp.foils.is_empty(), "{name}");
        }
        assert!(read_any(&dir.join("missing.xfl")).is_err());
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn malformed_input_never_panics() {
        type Reader = fn(&[u8]) -> Result<LegacyImport, String>;
        let streams: Vec<(Reader, Vec<u8>)> = vec![(read_xfl, xfl_bytes()), (read_fl5, fl5_bytes(true)), (read_plr, plr_v6_bytes()), (read_plr, plr_v7_bytes())];
        for (f, b) in &streams {
            assert!(f(b).is_ok());
            // every strict prefix is truncated data: must be an error, not a panic
            for len in 0..b.len() {
                assert!(f(&b[..len]).is_err(), "prefix of {len} / {} bytes accepted", b.len());
            }
            // single-byte corruptions: any result is fine, a panic is not
            let mut seed = 0x9E3779B97F4A7C15u64;
            let mut rnd = || {
                seed ^= seed << 13;
                seed ^= seed >> 7;
                seed ^= seed << 17;
                seed
            };
            for _ in 0..3000 {
                let mut c = b.clone();
                let i = (rnd() as usize) % c.len();
                c[i] = (rnd() & 0xFF) as u8;
                if rnd() % 4 == 0 {
                    let j = (rnd() as usize) % c.len();
                    c[j] = 0xFF;
                }
                let _ = f(&c);
            }
        }
        // pure garbage
        let mut seed = 12345u64;
        for len in [0usize, 1, 3, 4, 7, 64, 1000, 10000] {
            let g: Vec<u8> = (0..len)
                .map(|_| {
                    seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                    (seed >> 33) as u8
                })
                .collect();
            assert!(read_xfl(&g).is_err());
            assert!(read_fl5(&g).is_err());
            assert!(read_plr(&g).is_err());
        }
        // huge counts must be rejected before allocating
        let mut w = W::new(false, true);
        w.i(200002).is(6, 0);
        x_wpolar(&mut w);
        w.i(i32::MAX);
        assert!(read_xfl(&w.b).unwrap_err().contains("count"));
        let mut w = W::new(true, false);
        w.i(500001).i(1).i(500753).i(0x7FFF_FFF0);
        assert!(read_plr(&w.b).is_err());
    }
}
