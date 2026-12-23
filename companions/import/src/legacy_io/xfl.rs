//! xflr5 v6 project files (`.xfl`, archive formats 200001 / 200002).

use super::*;

// ---------------------------------------------------------------------------
// shared pieces
// ---------------------------------------------------------------------------

/// `LineStyle::serializeXfl` / `serial::serializeLineStyleXfl`.
pub(crate) fn style_xfl(r: &mut Rd) -> Res<()> {
    let w = "line style";
    r.skip_i32s(3, w)?;
    r.pass("cb", w)?;
    Ok(())
}

// ---------------------------------------------------------------------------
// xflr5 v6 .xfl
// ---------------------------------------------------------------------------

/// Read an xflr5 v6 project file (`.xfl`).
pub fn read_xfl(bytes: &[u8]) -> Result<LegacyImport, String> {
    let mut r = Rd::new(bytes, false, true);
    let mut imp = LegacyImport::default();
    let fmt = r.fmt("xfl project header", 200001, 210000)?;
    r.skip_i32s(6, "unit indices")?;
    if fmt == 200001 {
        let w = "default plane polar";
        r.skip_i32s(2, w)?;
        r.skip_f64s(5, w)?; // mass, QInf, CoG
        r.skip_flts(2, w)?; // density, viscosity
        r.skip_f64s(2, w)?; // alpha, beta
        r.skip_bools(2, w)?;
    } else {
        xfl_wpolar(&mut r)?; // the polar dialog's defaults
    }
    let n = r.count("number of planes", 1)?;
    for _ in 0..n {
        let (plane, w) = xfl_plane(&mut r)?;
        imp.warnings.extend(w);
        if let Some(p) = plane {
            imp.planes.push(p);
        }
    }
    let n = r.count("number of plane polars", 1)?;
    for _ in 0..n {
        let p = xfl_wpolar(&mut r)?;
        push_wpolar(&mut imp, p);
    }
    let n = r.count("number of plane operating points", 1)?;
    for _ in 0..n {
        xfl_popp(&mut r)?;
    }
    if n > 0 {
        imp.report.skip(format!("{n} plane operating point(s)"), "results are not imported; run the polars in Foiley");
    }
    let n = r.count("number of foils", 1)?;
    for _ in 0..n {
        let f = xfl_foil(&mut r)?;
        push_foil(&mut imp, f);
    }
    let n = r.count("number of foil polars", 1)?;
    for _ in 0..n {
        let p = xfl_polar(&mut r)?;
        push_polar(&mut imp, p);
    }
    // foil operating points, the spline foil and the unit provisions follow:
    // nothing we need.
    if r.remaining() > 0 {
        imp.report.skip("foil operating points", "results are not imported; rerun the 2D analyses in Foiley");
    }
    imp.report.source = "xflr5 v6 project".into();
    finish_report(&mut imp);
    Ok(imp)
}

/// `MainFrame::serializeFoilXFL`.
pub(crate) fn xfl_foil(r: &mut Rd) -> Res<RawFoil> {
    let w = "xfl foil";
    let fmt = r.fmt(w, 100000, 110000)?;
    let name = r.qstr(w)?;
    let desc = r.qstr(w)?;
    if fmt < 100007 {
        r.skip_i32s(2, w)?;
        r.pass("cb", w)?;
        r.i8(w)?;
    } else {
        style_xfl(r)?;
    }
    r.bool(w)?; // centre line
    let le_flap = r.bool(w)?;
    let te_flap = r.bool(w)?;
    let le_angle = r.f64(w)?; // stored with or without a flap
    let le_angle = if le_flap { le_angle } else { 0.0 };
    r.skip_f64s(2, w)?; // LE hinge
    let te_angle = r.f64(w)?;
    let xh = r.f64(w)?;
    let yh = r.f64(w)?;
    let n = r.count("xfl foil point count", 16)?;
    let (mut x, mut y) = (Vec::with_capacity(n), Vec::with_capacity(n));
    for _ in 0..n {
        x.push(r.f64(w)?);
        y.push(r.f64(w)?);
    }
    Ok(RawFoil { name, desc, le_angle, te_flap, te_angle, hinge: (xh / 100.0, yh / 100.0), x, y })
}

/// `MainFrame::serializePolarXFL`.
pub(crate) fn xfl_polar(r: &mut Rd) -> Res<RawPolar> {
    let w = "xfl foil polar";
    let fmt = r.fmt(w, 100000, 110000)?;
    let foil = r.qstr(w)?;
    let name = r.qstr(w)?;
    if fmt < 100005 {
        r.skip_i32s(2, w)?;
        r.color(w)?;
        r.skip_bools(2, w)?;
    } else {
        style_xfl(r)?;
    }
    let ptype = match r.i32(w)? {
        2 => 2,
        3 => 3,
        4 => 4,
        5 => 6, // flow5-written control polars
        _ => 1,
    };
    r.skip_i32s(2, w)?; // MaType, ReType
    let re = r.f64(w)?;
    let mach = r.f64(w)?;
    r.f64(w)?; // alpha spec
    let xtop = r.f64(w)?;
    let xbot = r.f64(w)?;
    let ncrit = r.f64(w)?;
    let n = r.count("xfl polar point count", 11 * r.flt_size())?;
    let mut pts = Vec::with_capacity(n);
    for _ in 0..n {
        let alpha = r.flt(w)?;
        let cd = r.flt(w)?;
        let cdp = r.flt(w)?;
        let cl = r.flt(w)?;
        let cm = r.flt(w)?;
        let xtr1 = r.flt(w)?;
        let xtr2 = r.flt(w)?;
        r.flt(w)?; // HMom
        let cpmn = r.flt(w)?;
        let pre = r.flt(w)?;
        r.flt(w)?; // XCp
        pts.push(RawPt { alpha, cd, cdp, cl, cm, xtr1, xtr2, cpmn, re: pre, ctrl: 0.0 });
    }
    if fmt < 100005 {
        r.i32(w)?;
    }
    r.skip_i32s(19, w)?;
    r.skip_f64s(50, w)?;
    Ok(RawPolar { foil, name, ptype, re, mach, ncrit, xtop, xbot, viscous: true, te_flap: 0.0, pts })
}

/// `WPolar::serializeWPlrXFL`.
pub(crate) fn xfl_wpolar(r: &mut Rd) -> Res<RawWPolar> {
    let w = "xfl plane polar";
    let fmt = r.fmt(w, 200000, 205000)?;
    let mut p = RawWPolar { source: "xflr5", plane: r.qstr(w)?, name: r.qstr(w)?, ..Default::default() };
    p.ref_area = r.f64(w)?;
    p.ref_chord = r.f64(w)?;
    p.ref_span = r.f64(w)?;
    if fmt < 200014 {
        r.skip_i32s(2, w)?;
        r.color(w)?;
        r.skip_bools(2, w)?;
    } else {
        style_xfl(r)?;
    }
    let method = r.i32(w)?;
    let ty = r.i32(w)?;
    let vlm1 = r.bool(w)?;
    p.thin = r.bool(w)?;
    p.tilted = r.bool(w)?;
    p.neumann = !r.bool(w)?;
    p.viscous = r.bool(w)?;
    p.ignore_body = r.bool(w)?;
    p.ground = r.bool(w)?;
    p.height = r.f64(w)?;
    p.density = r.f64(w)?;
    p.kin_visc = r.f64(w)?;
    p.refdim = r.i32(w)?;
    p.auto_inertia = r.bool(w)?;
    p.mass = r.f64(w)?;
    p.cog = r.v3(w)?;
    p.ixx = r.f64(w)?;
    p.iyy = r.f64(w)?;
    p.izz = r.f64(w)?;
    p.ixz = r.f64(w)?;
    let at = r.p;
    let nc = r.loose_count("plane polar control count", 8)?;
    if nc > 100 {
        return r.fail(at, w, format_args!("{nc} controls (max 100)"));
    }
    for _ in 0..nc {
        p.gains.push(r.f64(w)?);
    }
    p.nx_wake = r.i32(w)?;
    p.wake_len = r.f64(w)?;
    p.wake_factor = r.f64(w)?;
    p.qinf = r.f64(w)?;
    p.alpha = r.f64(w)?;
    p.beta = r.f64(w)?;
    let at = r.p;
    let n = r.i32(w)?;
    if n.abs() > 10000 {
        return r.fail(at, w, format_args!("{n} data points"));
    }
    p.npts = n.max(0) as usize;
    r.skip_f64s(p.npts * 36, w)?;
    r.skip_i32s(19, w)?;
    p.second_wing_area = r.i32(w)? == 1;
    r.skip_f64s(35, w)?;
    let mut extra = [(0.0, 0.0); 4];
    for e in extra.iter_mut() {
        e.0 = r.f64(w)?;
    }
    for e in extra.iter_mut() {
        e.1 = r.f64(w)?;
    }
    if fmt >= 200013 {
        p.extra = extra.iter().enumerate().filter(|(_, e)| e.0 * e.1 != 0.0).map(|(k, e)| (format!("extra drag {}", k + 1), e.0, e.1)).collect();
    }
    for _ in 0..7 {
        let g = r.f64(w)?;
        if g != 0.0 && !(g > 42.0 && g < 51.0) {
            p.inertia_gains = true;
        }
    }
    p.lifting_line = method == 1;
    p.method = match method {
        1 => Some(Method::Vlm2),
        3 => Some(Method::PanelP1),
        2 => Some(if vlm1 { Method::Vlm1 } else { Method::Vlm2 }),
        _ => None,
    };
    p.kind_code = ty;
    p.kind = match ty {
        1 => Some(PolarKind::FixedSpeed),
        2 => Some(PolarKind::FixedLift),
        4 => Some(PolarKind::FixedAlpha),
        5 => Some(PolarKind::Sideslip),
        7 => Some(PolarKind::Stability),
        _ => None,
    };
    Ok(p)
}

/// `PlaneOpp::serializePOppXFL` (parsed and discarded).
pub(crate) fn xfl_popp(r: &mut Rd) -> Res<()> {
    let w = "xfl plane operating point";
    let fmt = r.fmt(w, 200000, 200100)?;
    r.pass("ss", w)?;
    if fmt < 200002 {
        r.skip_i32s(2, w)?;
        r.color(w)?;
        r.skip_bools(2, w)?;
    } else {
        style_xfl(r)?;
    }
    r.skip_bools(4, w)?;
    r.i32(w)?; // polar type
    let method = r.i32(w)?;
    let np = r.loose_count("plane operating point panel count", 0)?;
    r.i32(w)?; // NStation
    r.skip_f64s(5, w)?;
    if method != 1 {
        r.skip_flts(np.saturating_mul(3), w)?;
    }
    for _ in 0..4 {
        if r.i32(w)? != 0 {
            xfl_wingopp(r)?;
        }
    }
    r.skip_f64s(14 + 18, w)?;
    r.i32(w)?; // nControls
    r.skip_f64s(6 + 8 + 32 + 1 + 80, w)?;
    r.skip_i32s(20, w)?;
    r.skip_f64s(2 + 4 + 44, w)?;
    Ok(())
}

/// `WingOpp::serializeWingOppXFL` (parsed and discarded).
pub(crate) fn xfl_wingopp(r: &mut Rd) -> Res<()> {
    let w = "xfl wing operating point";
    r.pass("issib", w)?;
    let ns = r.loose_count("wing operating point station count", 22 * 8)?;
    r.skip_i32s(3, w)?; // VLM panels, wake nodes, wake panels
    r.skip_f64s(2 + 6 + 3 + 2 + 3 + 2 + 3, w)?;
    r.skip_f64s(ns * 22, w)?;
    let nf = r.loose_count("wing operating point flap count", 8)?;
    r.skip_f64s(nf, w)?;
    r.skip_i32s(20, w)?;
    r.skip_f64s(50, w)?;
    Ok(())
}

pub(crate) struct XflWing {
    pub(crate) fmt: i32,
    pub(crate) name: String,
    pub(crate) symmetric: bool,
    pub(crate) sections: Vec<WingSection>,
    pub(crate) mass: f64,
    pub(crate) pms: Vec<PointMass>,
    pub(crate) ints: [i32; 20],
}

/// `Wing::serializeWingXFL`.
pub(crate) fn xfl_wing(r: &mut Rd) -> Res<XflWing> {
    let w = "xfl wing";
    let fmt = r.fmt(w, 100000, 100003)?;
    let name = r.qstr(w)?;
    r.pass("sc", w)?; // description
    let symmetric = r.bool(w)?;
    let n = r.count("xfl wing section count", 64)?;
    let mut sections = Vec::with_capacity(n);
    for _ in 0..n {
        let right = r.qstr(w)?;
        let left = r.qstr(w)?;
        let chord = r.f64(w)?;
        let y = r.f64(w)?;
        let offset = r.f64(w)?;
        let dihedral = r.f64(w)?;
        let twist = r.f64(w)?;
        let nx = r.i32(w)?;
        let ny = r.i32(w)?;
        let xd = r.i32(w)?;
        let yd = r.i32(w)?;
        let mut s = WingSection::new(y, chord, offset, &right);
        s.foil_left = left;
        s.dihedral = dihedral;
        s.twist = twist;
        s.nx = panels(nx, 1);
        s.ny = panels(ny, 1);
        s.xdist = xflr5_dist(xd);
        s.ydist = xflr5_dist(yd);
        sections.push(s);
    }
    let mass = r.f64(w)?;
    let n = r.count("xfl wing point mass count", 36)?;
    let mut pms = Vec::with_capacity(n);
    for _ in 0..n {
        let m = r.f64(w)?;
        let p = r.v3(w)?;
        let tag = r.qstr(w)?;
        pms.push(pm(tag, m, p));
    }
    let mut ints = [0i32; 20];
    for v in ints.iter_mut() {
        *v = r.i32(w)?;
    }
    r.skip_f64s(50, w)?;
    Ok(XflWing { fmt, name, symmetric, sections, mass, pms, ints })
}

pub(crate) struct XflBody {
    pub(crate) name: String,
    pub(crate) flat: bool,
    pub(crate) nx: i32,
    pub(crate) nh: i32,
    pub(crate) hpanels: Vec<i32>,
    pub(crate) xpanels: Vec<i32>,
    pub(crate) frames: Vec<NurbsFrame>,
    pub(crate) mass: f64,
    pub(crate) pms: Vec<PointMass>,
    pub(crate) udeg: i32,
    pub(crate) vdeg: i32,
}

/// `Body::serializeBodyXFL` with `Frame::serializeFrame`.
pub(crate) fn xfl_body(r: &mut Rd) -> Res<XflBody> {
    let w = "xfl body";
    r.fmt(w, 100000, 200000)?;
    let name = r.qstr(w)?;
    r.pass("sc", w)?;
    let flat = r.i32(w)? == 1;
    r.i32(w)?; // iRes
    let nx = r.i32(w)?;
    let nh = r.i32(w)?;
    r.f64(w)?; // bunch
    let n = r.count("xfl body side line count", 4)?;
    let mut hpanels = Vec::with_capacity(n);
    for _ in 0..n {
        hpanels.push(r.i32(w)?);
    }
    let n = r.count("xfl body frame count", 16)?;
    let mut frames = Vec::with_capacity(n);
    let mut xpanels = Vec::with_capacity(n);
    for _ in 0..n {
        xpanels.push(r.i32(w)?);
        let u = r.f64(w)?;
        r.fmt("xfl body frame", 1000, 1100)?;
        let np = r.count("xfl body frame point count", 3 * r.flt_size())?;
        let mut points = Vec::with_capacity(np);
        for _ in 0..np {
            let p = r.v3f(w)?;
            points.push(Vec3::new(u, p.y, p.z));
        }
        frames.push(NurbsFrame { x: u, points });
    }
    let mass = r.f64(w)?;
    let n = r.count("xfl body point mass count", 36)?;
    let mut pms = Vec::with_capacity(n);
    for _ in 0..n {
        let m = r.f64(w)?;
        let p = r.v3(w)?;
        let tag = r.qstr(w)?;
        pms.push(pm(tag, m, p));
    }
    r.skip_i32s(18, w)?;
    let udeg = r.i32(w)?;
    let vdeg = r.i32(w)?;
    r.skip_f64s(50, w)?;
    Ok(XflBody { name, flat, nx, nh, hpanels, xpanels, frames, mass, pms, udeg, vdeg })
}

/// `Plane::serializePlaneXFL`.  Returns the plane (None if unusable) and warnings.
pub(crate) fn xfl_plane(r: &mut Rd) -> Res<(Option<Plane>, Vec<String>)> {
    let w = "xfl plane";
    let fmt = r.fmt(w, 100001, 110000)?;
    let name = r.qstr(w)?.trim().to_string();
    let desc = r.qstr(w)?;
    if fmt >= 100002 {
        style_fl5(r)?;
    }
    let mut wings = Vec::with_capacity(4);
    for _ in 0..4 {
        wings.push(xfl_wing(r)?);
    }
    let biplane = r.bool(w)?;
    let stab = r.bool(w)?;
    let fin = r.bool(w)?;
    let double_fin = r.bool(w)?;
    let sym_fin = r.bool(w)?;
    r.bool(w)?;
    let fix = |v: f64| if v.is_nan() || v.abs() < 1e-6 || v.abs() > 1000.0 { 0.0 } else { v };
    let mut le = [(Vec3::ZERO, 0.0); 4];
    for l in le.iter_mut() {
        let p = r.v3(w)?;
        let tilt = r.f64(w)?;
        *l = (Vec3::new(fix(p.x), fix(p.y), fix(p.z)), fix(tilt));
    }
    let has_body = r.bool(w)?;
    let bx = r.f64(w)?;
    let bz = r.f64(w)?;
    let mut body = None;
    if has_body {
        let bname = r.qstr(w)?;
        let mut b = xfl_body(r)?;
        if b.name.trim().is_empty() {
            b.name = bname;
        }
        body = Some(b);
    }
    let n = r.count("xfl plane point mass count", 36)?;
    let mut pms = Vec::with_capacity(n);
    for _ in 0..n {
        let m = r.f64(w)?;
        let p = r.v3(w)?;
        let tag = r.qstr(w)?;
        pms.push(pm(tag, m, p));
    }
    r.skip_i32s(20, w)?;
    r.skip_f64s(50, w)?;

    // --- assemble ---
    let mut warnings = Vec::new();
    let mut plane = empty_plane(name, desc);
    plane.point_masses = pms;
    let present = [true, biplane, stab, fin];
    let slot_kinds = [WingKind::Main, WingKind::Other, WingKind::Elevator, WingKind::Fin];
    let slot_names = ["Main wing", "Second wing", "Elevator", "Fin"];
    for (iw, xw) in wings.into_iter().enumerate() {
        if !present[iw] {
            continue;
        }
        // plane format 100003+ (later xflr5 builds) keeps the wing's own type
        let own_type = if xw.fmt >= 100002 { xw.ints[18] } else { xw.ints[19] };
        let kind = if fmt >= 100003 {
            match own_type {
                0 => WingKind::Main,
                2 => WingKind::Elevator,
                3 => WingKind::Fin,
                1 | 4 => WingKind::Other,
                _ => slot_kinds[iw],
            }
        } else {
            slot_kinds[iw]
        };
        let wname = if xw.name.trim().is_empty() { slot_names[iw].to_string() } else { xw.name.trim().to_string() };
        if xw.sections.len() < 2 {
            warnings.push(format!("plane '{}': wing '{wname}' skipped (fewer than 2 sections)", plane.name));
            continue;
        }
        let mut wing = Wing::new(&wname, kind, xw.sections);
        wing.position = le[iw].0;
        wing.ry = le[iw].1;
        wing.symmetric = xw.symmetric;
        wing.mass = xw.mass;
        wing.point_masses = xw.pms; // relative to the wing position, as in xflr5
        let layout = match (double_fin, sym_fin) {
            (_, true) => XflrFin::Symmetric,
            (true, false) => XflrFin::Double,
            _ => XflrFin::Single,
        };
        if wing.position.y != 0.0 && !(kind == WingKind::Fin && layout == XflrFin::Double) {
            warnings.push(format!("plane '{}': '{wname}' is kept at y = {} m; xflr5 itself puts it at y = 0", plane.name, wing.position.y));
        }
        if kind == WingKind::Fin {
            plane.wings.extend(xflr5_fin(wing, layout));
        } else {
            plane.wings.push(wing);
        }
    }
    if let Some(b) = body {
        let bpos = Vec3::new(bx, 0.0, bz);
        for m in &b.pms {
            plane.point_masses.push(pm(m.tag.clone(), m.mass, m.position + bpos));
        }
        let (nx, nh) = if b.flat { (b.xpanels.iter().map(|&k| k.max(0) as usize).sum(), b.hpanels.iter().map(|&k| k.max(0) as usize).sum()) } else { (panels(b.nx, 0), panels(b.nh, 0)) };
        let spec = FuseSpec { name: b.name, position: bpos, frames: b.frames, flat: b.flat, degree_u: b.udeg, degree_v: b.vdeg, nx, nh, mass: b.mass };
        if let Some(f) = make_fuse(spec, &mut warnings) {
            plane.fuses.push(f);
        }
    }
    Ok((finish_plane(plane, &mut warnings), warnings))
}
