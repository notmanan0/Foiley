//! flow5 project files (`.fl5`, archive formats 500001 ..= 501000).

use super::*;

/// `LineStyle::serializeFl5` (xflr5) / `serial::serializeLineStyleFl5` (flow5).
pub(crate) fn style_fl5(r: &mut Rd) -> Res<()> {
    let w = "line style";
    let k = r.i32(w)?;
    if k >= 500001 {
        r.i32(w)?; // stipple
    }
    r.pass("iicbs", w)?; // width, symbol, tag
    Ok(())
}

// ---------------------------------------------------------------------------
// flow5 .fl5
// ---------------------------------------------------------------------------

/// Read a flow5 project file (`.fl5`).
pub fn read_fl5(bytes: &[u8]) -> Result<LegacyImport, String> {
    let mut r = Rd::new(bytes, false, true);
    let mut imp = LegacyImport::default();

    // --- project meta data ---
    let fmt = r.fmt("fl5 project header", 500001, 501000)?;
    fl5_polar(&mut r)?;
    if fmt <= 500006 {
        fl5_planepolar_v726(&mut r)?;
    } else {
        fl5_planepolar_v750(&mut r)?;
    }
    if fmt >= 500002 {
        r.qstr("project meta data")?;
    }
    if fmt >= 500003 {
        fl5_splinefoil(&mut r)?;
        fl5_bspline(&mut r)?;
        fl5_bspline(&mut r)?;
    }
    if fmt >= 500006 {
        fl5_bspline(&mut r)?;
        fl5_cubicspline(&mut r)?;
    }
    let n = r.loose_count("project meta data spares", 4)?;
    r.skip_i32s(n, "project meta data spares")?;
    if fmt >= 500002 {
        let n = r.loose_count("project meta data spares", 8)?;
        r.skip_f64s(n, "project meta data spares")?;
    }

    // --- 2D objects ---
    if fmt >= 500750 {
        r.i32("2d objects format")?;
    }
    let n = r.count("number of foils", 1)?;
    for _ in 0..n {
        let f = fl5_foil(&mut r)?;
        push_foil(&mut imp, f);
    }
    let n = r.count("number of foil polars", 1)?;
    for _ in 0..n {
        let p = fl5_polar(&mut r)?;
        push_polar(&mut imp, p);
    }
    let n = r.count("number of foil operating points", 1)?;
    for _ in 0..n {
        r.i32("foil operating point")?;
        fl5_opp(&mut r)?;
    }

    // --- planes ---
    let n = r.count("number of planes", 1)?;
    for _ in 0..n {
        let kind = if fmt >= 500004 { r.i32("plane type")? } else { 0 };
        match kind {
            0 => {
                let mut warnings = Vec::new();
                let plane = fl5_plane_xfl(&mut r, &mut warnings)?;
                imp.warnings.extend(warnings);
                if let Some(p) = plane {
                    imp.planes.push(p);
                }
            }
            1 => {
                let name = fl5_plane_stl(&mut r)?;
                imp.warnings.push(format!("plane '{name}' is an STL (triangulated) plane and was skipped"));
            }
            k => return r.fail(r.p - 4, "plane type", format_args!("unknown plane type {k}")),
        }
    }
    // plane polars: v7.50+ definitions are imported; a polar that does not
    // parse is reported and ends the import of polars (the planes are kept)
    if r.remaining() > 0 {
        match fl5_plane_polars(&mut r, fmt) {
            Ok(list) => {
                for p in list {
                    push_wpolar(&mut imp, p);
                }
            }
            Err(e) => imp.report.skip("plane polars", format!("could not be read ({e})")),
        }
        if r.remaining() > 0 {
            imp.report.skip("plane operating points and boats", "results and boats are not imported");
        }
    }
    imp.report.source = "flow5 project".into();
    finish_report(&mut imp);
    Ok(imp)
}

/// The project's plane polars (`FileIO::serializeProjectFl5`, after the planes).
pub(crate) fn fl5_plane_polars(r: &mut Rd, fmt: i32) -> Res<Vec<RawWPolar>> {
    let n = r.count("number of plane polars", 1)?;
    let mut out = Vec::with_capacity(n);
    for _ in 0..n {
        if fmt < 500750 {
            fl5_planepolar_v726(r)?;
        } else {
            out.push(fl5_planepolar_v750(r)?);
        }
    }
    if fmt < 500750 && n > 0 {
        return Err(format!("{n} plane polar(s) in the flow5 v7.26 format are not imported"));
    }
    Ok(out)
}

/// `serial::serializeFoilFl5`.
pub(crate) fn fl5_foil(r: &mut Rd) -> Res<RawFoil> {
    let w = "fl5 foil";
    let fmt = r.fmt(w, 500000, 550000)?;
    let name = r.qstr(w)?;
    let desc = r.qstr(w)?;
    r.skip_i32s(3, w)?;
    r.pass("cb", w)?; // visible
    r.bool(w)?; // camber line
    let le_flap = r.bool(w)?;
    let te_flap = r.bool(w)?;
    let le_angle = r.f64(w)?; // stored with or without a flap
    let le_angle = if le_flap { le_angle } else { 0.0 };
    r.skip_f64s(2, w)?;
    let te_angle = r.f64(w)?;
    let xh = r.f64(w)?;
    let yh = r.f64(w)?;
    if fmt >= 500753 {
        r.pass("di", w)?;
    }
    let n = r.count("fl5 foil point count", 16)?;
    let (mut x, mut y) = (Vec::with_capacity(n), Vec::with_capacity(n));
    for _ in 0..n {
        x.push(r.f64(w)?);
        y.push(r.f64(w)?);
    }
    // flow5 >= 7.50 stores flaps made permanent (deflection reset to 0)
    let (le_angle, te_angle) = if fmt >= 500750 { (0.0, 0.0) } else { (le_angle, te_angle) };
    Ok(RawFoil { name, desc, le_angle, te_flap, te_angle, hinge: (xh, yh), x, y })
}

/// `serial::serializePolarFl5`.
pub(crate) fn fl5_polar(r: &mut Rd) -> Res<RawPolar> {
    let w = "fl5 foil polar";
    let fmt = r.fmt(w, 500000, 501000)?;
    let foil = r.qstr(w)?;
    let name = r.qstr(w)?;
    style_fl5(r)?;
    let ptype = match r.i32(w)? {
        2 => 2,
        3 => 3,
        4 => 4,
        5 | 6 => 6,
        _ => 1,
    };
    let viscous = r.i32(w)? == 0;
    r.skip_i32s(2, w)?; // MaType, ReType
    let re = if fmt < 500750 {
        let _rho = r.f64(w)?;
        let nu = r.f64(w)?;
        let qinf = r.f64(w)?;
        let chord = r.f64(w)?;
        if nu.abs() > 0.0 {
            qinf * chord / nu
        } else {
            0.0
        }
    } else {
        r.f64(w)?
    };
    let mach = r.f64(w)?;
    r.f64(w)?; // aoa spec
    let xtop = r.f64(w)?;
    let xbot = r.f64(w)?;
    let ncrit = r.f64(w)?;
    let nc = r.loose_count("fl5 polar control count", 16)?;
    r.skip_f64s(2 * nc, w)?;
    r.i32(w)?; // nVariables
    let n = r.loose_count("fl5 polar point count", 16 * r.flt_size())?;
    let mut pts = Vec::with_capacity(n);
    for _ in 0..n {
        let mut v = [0.0; 16];
        for x in v.iter_mut() {
            *x = r.flt(w)?;
        }
        // Alpha Cd Cdp Cl Cm HMom Cpmn Re XCp Ctrl XTr1 XTr2 ...
        pts.push(RawPt { alpha: v[0], cd: v[1], cdp: v[2], cl: v[3], cm: v[4], cpmn: v[6], re: v[7], ctrl: v[9], xtr1: v[10], xtr2: v[11] });
    }
    let n = r.loose_count("fl5 polar spares", 4)?;
    r.skip_i32s(n, w)?;
    let nd = r.i32(w)?;
    let mut te_flap = if nd > 0 { r.f64(w)? } else { 0.0 };
    if ptype == 6 || !te_flap.is_finite() {
        te_flap = 0.0;
    }
    Ok(RawPolar { foil, name, ptype, re, mach, ncrit, xtop, xbot, viscous, te_flap, pts })
}

/// `serial::serializeOppFl5` (parsed and discarded).
pub(crate) fn fl5_opp(r: &mut Rd) -> Res<()> {
    let w = "fl5 foil operating point";
    let fmt = r.fmt(w, 500000, 550000)?;
    r.pass("ss", w)?;
    style_fl5(r)?;
    r.i32(w)?; // BL method
    r.skip_f64s(3, w)?;
    if fmt >= 500750 {
        r.f64(w)?;
    }
    r.skip_bools(2, w)?;
    r.skip_f64s(10, w)?;
    let fs = r.flt_size();
    if fmt >= 500003 {
        let n = r.loose_count("fl5 operating point node count", 5 + 4 * fs)?;
        for _ in 0..n {
            r.pass("ib", w)?;
            r.skip_flts(4, w)?;
        }
    }
    let n = r.loose_count("fl5 operating point surface point count", 2 * fs)?;
    if fmt >= 500002 {
        r.skip_flts(2 * n, w)?;
    }
    r.skip_flts(2 * n, w)?;
    if fmt >= 500004 {
        fl5_blxfoil(r)?;
    } else {
        fl5_bldata(r)?;
        fl5_bldata(r)?;
    }
    r.spares(w)
}

/// `serial::serializeBLXFoil`.
pub(crate) fn fl5_blxfoil(r: &mut Rd) -> Res<()> {
    let w = "fl5 XFoil boundary layer";
    r.i32(w)?;
    r.skip_i32s(2, w)?; // nside1, nside2
    let nd1 = r.i32(w)?;
    let nd2 = r.i32(w)?;
    let nd3 = r.i32(w)?;
    let fs = r.flt_size();
    for n in [nd1.saturating_add(1), nd2, nd3] {
        let n = n.max(0) as usize;
        if n.saturating_mul(2 * fs) > r.remaining() {
            return r.fail(r.p, w, format_args!("point count {n} exceeds the data size"));
        }
        r.skip_flts(2 * n, w)?;
    }
    r.spares(w)
}

/// `serial::serializeBLDataFl5`.
pub(crate) fn fl5_bldata(r: &mut Rd) -> Res<()> {
    let w = "fl5 boundary layer data";
    r.skip_i32s(5, w)?; // format, method, side, iLE, nTE
    r.bool(w)?;
    r.skip_f64s(8, w)?;
    let n = r.loose_count("fl5 boundary layer point count", 0)?;
    let nv = r.loose_count("fl5 boundary layer variable count", 0)?;
    let total = n.saturating_mul(nv);
    if total.saturating_mul(r.flt_size()) > r.remaining() {
        return r.fail(r.p, w, format_args!("{n} x {nv} values exceed the data size"));
    }
    r.skip_flts(total, w)?;
    r.spares(w)
}

/// `serial::serializeSplineFl5`.
pub(crate) fn fl5_spline(r: &mut Rd) -> Res<()> {
    let w = "fl5 spline";
    r.fmt(w, 500001, 500001)?;
    style_fl5(r)?;
    r.pass("bi", w)?; // output size
    let n = r.loose_count("fl5 spline control point count", 16)?;
    r.skip_f64s(2 * n, w)?;
    let n = r.loose_count("fl5 spline weight count", 8)?;
    r.skip_f64s(n, w)?;
    r.skip_bools(2, w)?;
    r.f64(w)?;
    r.skip_i32s(2, w)?;
    r.spares(w)
}

pub(crate) fn fl5_bspline(r: &mut Rd) -> Res<()> {
    fl5_spline(r)?;
    r.skip_i32s(3, "fl5 B-spline")
}

pub(crate) fn fl5_cubicspline(r: &mut Rd) -> Res<()> {
    fl5_spline(r)?;
    r.spares("fl5 cubic spline")
}

/// `serial::serializeSplineFoilFl5`.
pub(crate) fn fl5_splinefoil(r: &mut Rd) -> Res<()> {
    let w = "fl5 spline foil";
    r.fmt(w, 500000, 510000)?;
    style_fl5(r)?;
    fl5_bspline(r)?;
    fl5_bspline(r)?;
    r.skip_bools(5, w)?;
    r.spares(w)
}

/// `serial::serializeAngleControlFl5`: the values (one per flap or control).
pub(crate) fn fl5_angle_control(r: &mut Rd) -> Res<Vec<f64>> {
    let w = "fl5 angle control";
    r.pass("is", w)?;
    let n = r.loose_count("fl5 angle control value count", 8)?;
    let mut v = Vec::with_capacity(n);
    for _ in 0..n {
        v.push(r.f64(w)?);
    }
    Ok(v)
}

/// A list of (name, min, max) control ranges; returns the number of ranges
/// with a nonzero span.
pub(crate) fn fl5_ranges(r: &mut Rd, w: &str) -> Res<usize> {
    let n = r.loose_count(w, 20)?;
    let mut active = 0;
    for _ in 0..n {
        r.qstr(w)?;
        let (a, b) = (r.f64(w)?, r.f64(w)?);
        if a != b {
            active += 1;
        }
    }
    Ok(active)
}

/// `serial::serializeAeroForcesFl5`.
pub(crate) fn fl5_aeroforces(r: &mut Rd) -> Res<()> {
    let w = "fl5 aero forces";
    let fmt = r.fmt(w, 500000, 510000)?;
    r.skip_f64s(24, w)?;
    if fmt >= 500750 {
        r.skip_f64s(3, w)?;
    }
    Ok(())
}

/// `serial::serializePolar3dFl5v726`; returns the polar format.
pub(crate) fn fl5_polar3d_v726(r: &mut Rd) -> Res<i32> {
    let w = "fl5 3D polar (v7.26)";
    let fmt = r.fmt(w, 500000, 500100)?;
    r.qstr(w)?;
    style_fl5(r)?;
    r.i32(w)?; // method
    r.skip_bools(4, w)?;
    r.i32(w)?; // type
    let n = r.loose_count("fl5 extra drag count", 20)?;
    for _ in 0..n {
        r.qstr(w)?;
        r.skip_f64s(2, w)?;
    }
    r.bool(w)?;
    if fmt >= 500029 {
        r.bool(w)?;
    }
    r.skip_f64s(6, w)?; // height, ?, density, viscosity, beta, phi
    r.bool(w)?;
    r.skip_f64s(1 + 3 + 6, w)?; // mass, CoG, inertia
    r.skip_bools(2, w)?;
    r.skip_f64s(3, w)?;
    r.skip_i32s(2, w)?;
    r.skip_f64s(2, w)?;
    r.i32(w)?;
    let n_int = r.i32(w)?;
    if n_int >= 1 {
        r.i32(w)?;
    }
    if n_int >= 2 {
        r.i32(w)?;
    }
    // C++: for(int n=2; n<nIntExtra; n++) ar >> n;  (reads into the loop counter)
    let mut k = 2i32;
    while k < n_int {
        k = r.i32(w)?;
        k = k.saturating_add(1);
    }
    let n_dbl = r.i32(w)?;
    if n_dbl >= 2 {
        r.skip_f64s(2, w)?;
    }
    if n_dbl >= 4 {
        r.skip_f64s(2, w)?;
    }
    if fmt >= 500015 {
        r.f64(w)?;
    }
    if fmt >= 500016 {
        r.f64(w)?;
    }
    if fmt >= 500019 {
        r.i32(w)?;
    }
    Ok(fmt)
}

/// `serial::serializePolar3dFl5v750`.
pub(crate) fn fl5_polar3d_v750(r: &mut Rd) -> Res<RawWPolar> {
    let w = "fl5 3D polar";
    r.fmt(w, 500750, 501000)?;
    let mut p = RawWPolar { source: "flow5", name: r.qstr(w)?, ..Default::default() };
    style_fl5(r)?;
    let method = r.i32(w)?;
    r.bool(w)?; // Trefftz-plane drag
    p.neumann = !r.bool(w)?;
    p.ignore_body = r.bool(w)?;
    let ty = r.i32(w)?;
    let n = r.loose_count("fl5 extra drag count", 20)?;
    for _ in 0..n {
        let tag = r.qstr(w)?;
        let (a, c) = (r.f64(w)?, r.f64(w)?);
        p.extra.push((tag, a, c));
    }
    p.ground = r.bool(w)?;
    p.free_surface = r.bool(w)?;
    p.height = r.f64(w)?;
    r.f64(w)?;
    p.density = r.f64(w)?;
    p.kin_visc = r.f64(w)?;
    p.beta = r.f64(w)?;
    p.phi = r.f64(w)?;
    p.auto_inertia = r.bool(w)?;
    p.mass = r.f64(w)?;
    p.cog = r.v3(w)?;
    p.ixx = r.f64(w)?;
    p.iyy = r.f64(w)?;
    p.izz = r.f64(w)?;
    r.f64(w)?;
    p.ixz = r.f64(w)?;
    r.f64(w)?;
    p.viscous = r.bool(w)?;
    p.on_the_fly = r.bool(w)?;
    r.skip_f64s(3, w)?; // NCrit, XTrTop, XTrBot (on-the-fly analyses only)
    p.vorton = r.bool(w)?;
    p.nx_wake = r.i32(w)?;
    p.wake_len = r.f64(w)?;
    p.wake_factor = r.f64(w)?;
    p.visc_from_cl = Some(r.bool(w)?);
    r.skip_f64s(4, w)?;
    r.i32(w)?;
    r.skip_bools(10, w)?;
    r.skip_i32s(20, w)?;
    r.skip_f64s(20, w)?;
    p.lifting_line = method == 1;
    p.method = match method {
        1 | 3 => Some(Method::Vlm2),
        2 => Some(Method::Vlm1),
        4..=6 => Some(Method::PanelP1),
        _ => None,
    };
    p.kind_code = ty;
    p.kind = match ty {
        1 => Some(PolarKind::FixedSpeed),
        2 => Some(PolarKind::FixedLift),
        3 => Some(PolarKind::Glide),
        4 => Some(PolarKind::FixedAlpha),
        5 => Some(PolarKind::Sideslip),
        6 => Some(PolarKind::Control),
        7 => Some(PolarKind::Stability),
        8 => Some(PolarKind::List),
        _ => None,
    };
    Ok(p)
}

/// `serial::serializePlanePolarFl5v726` (parsed and discarded).
pub(crate) fn fl5_planepolar_v726(r: &mut Rd) -> Res<()> {
    let w = "fl5 plane polar (v7.26)";
    let at = r.p;
    let fmt = fl5_polar3d_v726(r)?;
    if fmt < 500001 {
        return r.fail(at, w, format_args!("unsupported format number {fmt}"));
    }
    r.qstr(w)?;
    r.skip_f64s(2, w)?;
    r.pass("bi", w)?;
    r.skip_f64s(3, w)?;
    if fmt >= 500021 {
        let n = r.loose_count("fl5 AVL control count", 12)?;
        for _ in 0..n {
            fl5_angle_control(r)?;
        }
    }
    let nc = r.count("fl5 deprecated control count", 4)?;
    for _ in 0..nc {
        let k = r.loose_count("fl5 deprecated control gain count", 8)?;
        let per = if fmt >= 500007 { 2 } else { 1 };
        r.skip_f64s(k * per, w)?;
    }
    r.skip_f64s(7, w)?;
    r.i32(w)?;
    let n = r.loose_count("fl5 angle range count", 4)?;
    for _ in 0..n {
        fl5_ranges(r, w)?;
    }
    if fmt >= 500002 {
        fl5_ranges(r, w)?;
    }
    if fmt >= 500003 {
        let n = r.loose_count("fl5 range group count", 4)?;
        for _ in 0..n {
            fl5_ranges(r, w)?;
        }
    }
    fl5_ranges(r, w)?; // operating range
    fl5_ranges(r, w)?; // inertia range
    if fmt >= 500004 {
        r.i32(w)?;
    }
    r.skip_i32s(2, w)?;
    let n_spares = r.i32(w)?.max(0) as usize;
    let at = r.p;
    let n = r.i32(w)?;
    if n.abs() > 10000 {
        return r.fail(at, w, format_args!("{n} data points"));
    }
    for _ in 0..n.max(0) {
        if fmt < 500022 {
            r.skip_f64s(18, w)?;
        } else {
            fl5_aeroforces(r)?;
        }
        r.skip_f64s(6 + 16, w)?;
        r.skip_f64s(n_spares, w)?;
    }
    if fmt >= 500017 {
        r.bool(w)?;
        fl5_bspline(r)?;
    }
    let ni = r.i32(w)?;
    if ni >= 1 {
        r.i32(w)?;
    }
    if ni >= 2 {
        r.i32(w)?;
    }
    if r.i32(w)? >= 1 {
        r.f64(w)?;
    }
    Ok(())
}

/// `serial::serializePlanePolarFl5v750`.
pub(crate) fn fl5_planepolar_v750(r: &mut Rd) -> Res<RawWPolar> {
    let w = "fl5 plane polar";
    let mut p = fl5_polar3d_v750(r)?;
    p.plane = r.qstr(w)?;
    p.qinf = r.f64(w)?;
    p.alpha = r.f64(w)?;
    p.thin = r.bool(w)?;
    r.bool(w)?; // viscous loop
    p.refdim = r.i32(w)?;
    p.ref_area = r.f64(w)?;
    p.ref_chord = r.f64(w)?;
    p.ref_span = r.f64(w)?;
    let n = r.loose_count("fl5 control count", 12)?;
    for _ in 0..n {
        p.flaps.push(fl5_angle_control(r)?);
    }
    let n = r.loose_count("fl5 control count", 12)?;
    for _ in 0..n {
        if fl5_angle_control(r)?.iter().any(|v| *v != 0.0) {
            p.avl_controls += 1;
        }
    }
    r.bool(w)?; // adjusted velocity
    let n = r.loose_count("fl5 angle range count", 4)?;
    for _ in 0..n {
        p.ranges += fl5_ranges(r, w)?;
    }
    p.ranges += fl5_ranges(r, w)?;
    p.ranges += fl5_ranges(r, w)?;
    r.bool(w)?; // fuselage inertia
    p.fuse_drag = r.bool(w)?;
    r.i32(w)?; // fuselage drag method
    let n_spares = r.i32(w)?.max(0) as usize;
    let at = r.p;
    let n = r.i32(w)?;
    if n.abs() > 10000 {
        return r.fail(at, w, format_args!("{n} data points"));
    }
    p.npts = n.max(0) as usize;
    for _ in 0..p.npts {
        fl5_aeroforces(r)?;
        r.skip_f64s(7 + 16, w)?;
        r.skip_f64s(n_spares, w)?;
    }
    r.bool(w)?;
    fl5_bspline(r)?;
    p.second_wing_area = r.bool(w)?;
    r.bool(w)?; // wing tip mass
    r.f64(w)?;
    r.skip_bools(10, w)?;
    r.skip_i32s(20, w)?;
    r.skip_f64s(20, w)?;
    Ok(p)
}

pub(crate) struct RawInertia {
    pub(crate) mass: f64,
    pub(crate) pms: Vec<PointMass>,
}

/// `serial::serializeInertiaFl5`.
pub(crate) fn fl5_inertia(r: &mut Rd) -> Res<RawInertia> {
    let w = "fl5 inertia";
    r.fmt(w, 500001, 500001)?;
    let mass = r.f64(w)?;
    r.skip_f64s(9, w)?;
    let n = r.count("fl5 point mass count", 36)?;
    let mut pms = Vec::with_capacity(n);
    for _ in 0..n {
        let m = r.f64(w)?;
        let p = r.v3(w)?;
        let tag = r.qstr(w)?;
        pms.push(pm(tag, m, p));
    }
    r.spares(w)?;
    Ok(RawInertia { mass, pms })
}

pub(crate) struct RawPart {
    pub(crate) name: String,
    pub(crate) inertia: RawInertia,
}

/// `serial::serializePartFl5`.
pub(crate) fn fl5_part(r: &mut Rd) -> Res<RawPart> {
    let w = "fl5 part";
    let fmt = r.fmt(w, 500000, 501000)?;
    let name = r.qstr(w)?;
    r.qstr(w)?;
    style_fl5(r)?;
    let inertia = fl5_inertia(r)?;
    r.bool(w)?;
    if fmt >= 500002 {
        r.bool(w)?;
    }
    if fmt >= 500754 {
        for _ in 0..2 {
            r.skip_f64s(2, w)?;
            r.i32(w)?;
        }
    }
    let at = r.p;
    let n = r.i32(w)?;
    if !(0..=100).contains(&n) {
        return r.fail(at, w, format_args!("invalid spare count {n}"));
    }
    r.skip_i32s(n as usize, w)?;
    let at = r.p;
    let n = r.i32(w)?;
    if !(0..=100).contains(&n) {
        return r.fail(at, w, format_args!("invalid spare count {n}"));
    }
    r.skip_f64s(n as usize, w)?;
    Ok(RawPart { name, inertia })
}

/// `serial::serializeWingSectionFl5`.
pub(crate) fn fl5_wing_section(r: &mut Rd) -> Res<WingSection> {
    let w = "fl5 wing section";
    r.fmt(w, 500001, 500001)?;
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
    let n = r.loose_count("fl5 wing section spares", 12)?;
    r.skip_i32s(n, w)?;
    r.skip_f64s(n, w)?;
    let mut s = WingSection::new(y, chord, offset, &right);
    s.foil_left = left;
    s.dihedral = dihedral;
    s.twist = twist;
    s.nx = panels(nx, 1);
    s.ny = panels(ny, 1);
    s.xdist = flow5_dist(xd);
    s.ydist = flow5_dist(yd);
    Ok(s)
}

/// `serial::serializeWingXflFl5`; returns the wing (None if unusable).
pub(crate) fn fl5_wing(r: &mut Rd, plane: &str, warnings: &mut Vec<String>) -> Res<Option<Wing>> {
    let w = "fl5 wing";
    let part = fl5_part(r)?;
    r.fmt(w, 500001, 500002)?;
    let symmetric = r.bool(w)?;
    let n = r.count("fl5 wing section count", 60)?;
    let mut sections = Vec::with_capacity(n);
    for _ in 0..n {
        sections.push(fl5_wing_section(r)?);
    }
    let two_sided = r.bool(w)?;
    let close_inner = r.bool(w)?;
    r.bool(w)?; // reversed (deprecated)
    let kind = match r.i32(w)? {
        0 => WingKind::Main,
        2 => WingKind::Elevator,
        3 => WingKind::Fin,
        _ => WingKind::Other,
    };
    let pos = r.v3(w)?;
    let rot = r.v3(w)?;
    let n = r.loose_count("fl5 wing spares", 4)?;
    r.skip_i32s(n, w)?;
    let n = r.loose_count("fl5 wing spares", 8)?;
    r.skip_f64s(n, w)?;

    let name = if part.name.trim().is_empty() { kind.label().to_string() } else { part.name.trim().to_string() };
    if sections.len() < 2 {
        warnings.push(format!("plane '{plane}': wing '{name}' skipped (fewer than 2 sections)"));
        return Ok(None);
    }
    if rot.z.abs() > 1e-9 {
        warnings.push(format!("plane '{plane}': wing '{name}': rotation about z ({:.2} deg) ignored", rot.z));
    }
    let mut wing = Wing::new(&name, kind, sections);
    wing.position = pos;
    wing.symmetric = symmetric;
    wing.two_sided = two_sided;
    wing.close_inner = close_inner;
    wing.rx = rot.x;
    wing.ry = rot.y;
    if !two_sided {
        wing.make_left_half();
    }
    wing.mass = part.inertia.mass;
    wing.point_masses = part.inertia.pms; // relative to the wing position, as in flow5
    Ok(Some(wing))
}

pub(crate) struct Fl5FuseBase {
    pub(crate) part: RawPart,
    pub(crate) pos: Vec3,
    pub(crate) rot: Vec3,
}

/// `serial::serializeFuseFl5` (incl. the part).
pub(crate) fn fl5_fuse_base(r: &mut Rd) -> Res<Fl5FuseBase> {
    let w = "fl5 fuselage";
    let part = fl5_part(r)?;
    let fmt = r.fmt(w, 500001, 500003)?;
    let pos = r.v3(w)?;
    let rot = r.v3(w)?;
    if fmt >= 500002 {
        // serializeOccParams
        r.pass("ib", w)?;
        r.skip_f64s(6, w)?;
        r.skip_i32s(4, w)?;
    }
    if fmt >= 500003 {
        r.f64(w)?;
    }
    r.skip_i32s(2, w)?;
    Ok(Fl5FuseBase { part, pos, rot })
}

pub(crate) enum Fl5Fuse {
    Xfl { base: Fl5FuseBase, flat: bool, frames: Vec<NurbsFrame>, udeg: i32, vdeg: i32, nx: i32, nh: i32, hpanels: Vec<i32>, xpanels: Vec<i32> },
    Tris { base: Fl5FuseBase, tris: Vec<[Vec3; 3]>, kind: &'static str },
}

/// `serial::serializeFuseXflFl5` with `serializeNURBSFl5` / `serializeFrameFl5`.
pub(crate) fn fl5_fuse_xfl(r: &mut Rd) -> Res<Fl5Fuse> {
    let w = "fl5 xfl fuselage";
    let base = fl5_fuse_base(r)?;
    r.fmt(w, 500001, 500001)?;
    let ftype = r.i32(w)?;
    // NURBS surface
    r.fmt("fl5 NURBS surface", 500001, 500001)?;
    r.color(w)?;
    let udeg = r.i32(w)?;
    let vdeg = r.i32(w)?;
    r.skip_f64s(4, w)?;
    let uaxis = r.i32(w)?;
    r.pass("ii", w)?; // vaxis, output
    let nf = r.count("fl5 NURBS frame count", 48)?;
    let mut frames = Vec::with_capacity(nf);
    let ui = if (0..=2).contains(&uaxis) { uaxis } else { 0 };
    let comp = |v: Vec3, i: i32| match i {
        1 => v.y,
        2 => v.z,
        _ => v.x,
    };
    for _ in 0..nf {
        r.fmt("fl5 frame", 500001, 500001)?;
        let fpos = r.v3(w)?;
        r.f64(w)?; // angle
        let np = r.count("fl5 frame point count", 24)?;
        let mut points = Vec::with_capacity(np);
        for _ in 0..np {
            points.push(r.v3(w)?);
        }
        r.spares(w)?;
        let x = comp(fpos, ui);
        for p in &mut points {
            // Frame::setuPosition: the frame's u coordinate is its position
            match ui {
                1 => p.y = x,
                2 => p.z = x,
                _ => p.x = x,
            }
        }
        frames.push(NurbsFrame { x, points });
    }
    r.spares(w)?;
    let nx = r.i32(w)?;
    let nh = r.i32(w)?;
    let side_lines = frames.first().map(|f| f.points.len()).unwrap_or(0);
    let mut hpanels = Vec::with_capacity(side_lines);
    for _ in 0..side_lines {
        hpanels.push(r.i32(w)?);
    }
    let mut xpanels = Vec::with_capacity(frames.len());
    for _ in 0..frames.len() {
        xpanels.push(r.i32(w)?);
    }
    r.spares(w)?;
    if ui != 0 {
        // a body built along another axis: keep x as the frame station
        for f in &mut frames {
            for p in &mut f.points {
                *p = Vec3::new(f.x, p.y, p.z);
            }
        }
    }
    Ok(Fl5Fuse::Xfl { base, flat: ftype == 1, frames, udeg, vdeg, nx, nh, hpanels, xpanels })
}

/// `serial::serializeFuseStlFl5`.
pub(crate) fn fl5_fuse_stl(r: &mut Rd) -> Res<Fl5Fuse> {
    let w = "fl5 STL fuselage";
    let base = fl5_fuse_base(r)?;
    let fmt = r.fmt(w, 500001, 500010)?;
    let dbl = fmt < 500002;
    let vs = if dbl { 8 } else { r.flt_size() };
    let n = r.count("fl5 STL triangle count", 9 * vs)?;
    let mut tris = Vec::with_capacity(n);
    for _ in 0..n {
        let mut t = [Vec3::ZERO; 3];
        for v in t.iter_mut() {
            *v = if dbl { r.v3(w)? } else { r.v3f(w)? };
        }
        tris.push(t);
    }
    r.spares(w)?;
    Ok(Fl5Fuse::Tris { base, tris, kind: "STL" })
}

/// `serial::serializeFuseOccFl5` (the BREP shapes are skipped; the panel
/// mesh stored after the fuse is used instead).
pub(crate) fn fl5_fuse_occ(r: &mut Rd) -> Res<Fl5Fuse> {
    let w = "fl5 CAD fuselage";
    let base = fl5_fuse_base(r)?;
    r.fmt(w, 500001, 500100)?;
    let n = r.count("fl5 CAD shape count", 4)?;
    for _ in 0..n {
        r.qstr(w)?;
    }
    r.spares(w)?;
    Ok(Fl5Fuse::Tris { base, tris: vec![], kind: "CAD" })
}

/// `serial::serializePanelsFl5`: triangles in fuse axes.
pub(crate) fn fl5_panels(r: &mut Rd) -> Res<Vec<[Vec3; 3]>> {
    let w = "fl5 fuselage panels";
    r.i32(w)?;
    let n = r.count("fl5 panel count", 9 * r.flt_size() + 1)?;
    let mut tris = Vec::with_capacity(n);
    for _ in 0..n {
        let t = [r.v3f(w)?, r.v3f(w)?, r.v3f(w)?];
        r.bool(w)?;
        tris.push(t);
    }
    r.spares(w)?;
    Ok(tris)
}

/// `serial::serializePlaneXflFl5`.
pub(crate) fn fl5_plane_xfl(r: &mut Rd, warnings: &mut Vec<String>) -> Res<Option<Plane>> {
    let w = "fl5 plane";
    let fmt = r.fmt(w, 500000, 500010)?;
    let nw = r.count("fl5 plane wing count", 100)?;
    let name = r.qstr(w)?.trim().to_string();
    let desc = r.qstr(w)?;
    r.skip_i32s(3, w)?;
    r.color(w)?;
    let pname = if name.is_empty() { "Imported plane".to_string() } else { name.clone() };
    let mut plane = empty_plane(name, desc);
    for _ in 0..nw {
        if let Some(wing) = fl5_wing(r, &pname, warnings)? {
            plane.wings.push(wing);
        }
    }
    let at = r.p;
    let nf = r.i32(w)?;
    if !(0..=10000).contains(&nf) {
        return r.fail(at, w, format_args!("invalid fuselage count {nf}"));
    }
    for _ in 0..nf {
        let at = r.p;
        let f = match r.i32("fl5 fuselage type")? {
            100001 | 100004 | 100005 | 100006 => fl5_fuse_xfl(r)?,
            100002 => fl5_fuse_occ(r)?,
            100003 => fl5_fuse_stl(r)?,
            k => return r.fail(at, "fl5 fuselage type", format_args!("unknown fuselage type {k}")),
        };
        let mesh = fl5_panels(r)?;
        match f {
            Fl5Fuse::Xfl { base, flat, frames, udeg, vdeg, nx, nh, hpanels, xpanels } => {
                let fname = base.part.name.clone();
                if base.rot.norm() > 1e-9 {
                    warnings.push(format!("plane '{pname}': fuselage '{fname}': rotations ignored"));
                }
                for m in &base.part.inertia.pms {
                    plane.point_masses.push(pm(m.tag.clone(), m.mass, m.position + base.pos));
                }
                let (nx, nh) = if flat { (xpanels.iter().map(|&k| k.max(0) as usize).sum(), hpanels.iter().map(|&k| k.max(0) as usize).sum()) } else { (panels(nx, 0), panels(nh, 0)) };
                let spec = FuseSpec { name: fname, position: base.pos, frames, flat, degree_u: udeg, degree_v: vdeg, nx, nh, mass: base.part.inertia.mass };
                if let Some(f) = make_fuse(spec, warnings) {
                    plane.fuses.push(f);
                }
            }
            Fl5Fuse::Tris { base, tris, kind } => {
                let fname = if base.part.name.trim().is_empty() { "Fuselage".to_string() } else { base.part.name.trim().to_string() };
                if base.rot.norm() > 1e-9 {
                    warnings.push(format!("plane '{pname}': fuselage '{fname}': rotations ignored"));
                }
                for m in &base.part.inertia.pms {
                    plane.point_masses.push(pm(m.tag.clone(), m.mass, m.position + base.pos));
                }
                let src = if tris.len() >= 4 { tris } else { mesh };
                let world: Vec<[Vec3; 3]> = src.into_iter().filter(|t| t.iter().all(|v| v.is_finite())).map(|t| [t[0] + base.pos, t[1] + base.pos, t[2] + base.pos]).collect();
                if world.len() < 4 {
                    warnings.push(format!("plane '{pname}': {kind} fuselage '{fname}' skipped (no usable triangulation)"));
                } else {
                    if kind == "CAD" {
                        warnings.push(format!("plane '{pname}': CAD fuselage '{fname}' imported as its stored triangle mesh"));
                    }
                    plane.fuses.push(Fuse::from_triangles(&fname, world, base.part.inertia.mass));
                }
            }
        }
    }
    if fmt >= 500002 {
        r.bool(w)?;
        let i = fl5_inertia(r)?;
        plane.point_masses.extend(i.pms);
    } else {
        let n = r.count("fl5 plane point mass count", 36)?;
        for _ in 0..n {
            let m = r.f64(w)?;
            let p = r.v3(w)?;
            let tag = r.qstr(w)?;
            plane.point_masses.push(pm(tag, m, p));
        }
    }
    let n = r.loose_count("fl5 plane spares", 4)?;
    r.skip_i32s(n, w)?;
    let n = r.loose_count("fl5 plane spares", 8)?;
    r.skip_f64s(n, w)?;
    Ok(finish_plane(plane, warnings))
}

/// `serial::serializeMeshFl5` (parsed and discarded).
pub(crate) fn fl5_mesh(r: &mut Rd) -> Res<()> {
    let w = "fl5 mesh";
    let fmt = r.i32(w)?;
    let fs = r.flt_size();
    let n = r.loose_count("fl5 mesh node count", 4 + 6 * fs + 9)?;
    for _ in 0..n {
        r.i32(w)?;
        r.skip_flts(6, w)?;
        r.bool(w)?;
        for _ in 0..2 {
            let k = r.loose_count("fl5 mesh node neighbour count", 4)?;
            r.skip_i32s(k, w)?;
        }
    }
    let per = 4 * 7 + 2 + if fmt >= 500002 { 4 } else { 0 } + 4;
    let n = r.loose_count("fl5 mesh panel count", per)?;
    r.skip(n * per, w)
}

/// `serial::serializePlaneStlFl5` (parsed and discarded); returns the name.
pub(crate) fn fl5_plane_stl(r: &mut Rd) -> Res<String> {
    let w = "fl5 STL plane";
    let fmt = r.fmt(w, 500000, 500100)?;
    let name = r.qstr(w)?.trim().to_string();
    r.qstr(w)?;
    if fmt >= 500004 {
        r.color(w)?;
    }
    if fmt < 500002 {
        r.skip_i32s(3, w)?;
        r.color(w)?;
    } else {
        style_fl5(r)?;
        r.bool(w)?;
        r.skip_f64s(7, w)?;
        fl5_inertia(r)?;
    }
    if fmt <= 500002 {
        let n = r.loose_count("fl5 STL plane triangle count", 9 * r.flt_size())?;
        r.skip_flts(9 * n, w)?;
        r.spares(w)?;
    } else {
        fl5_mesh(r)?;
        if fmt >= 500005 {
            r.fmt("fl5 triangulation", 500001, 500010)?;
            let n = r.loose_count("fl5 triangulation triangle count", 9 * r.flt_size())?;
            r.skip_flts(9 * n, w)?;
        }
        r.skip_i32s(2, w)?;
    }
    Ok(if name.is_empty() { "STL plane".into() } else { name })
}
