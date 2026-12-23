//! xflr5 / flow5 2D polar files (`.plr`).

use super::*;

// ---------------------------------------------------------------------------
// .plr polar files
// ---------------------------------------------------------------------------

/// Read a `.plr` polar file (xflr5 v1.99+ / v6 format, or flow5 v7 format).
pub fn read_plr(bytes: &[u8]) -> Result<LegacyImport, String> {
    let mut imp = read_plr_raw(bytes)?;
    imp.report.source = "xflr5 / flow5 polar file".into();
    finish_report(&mut imp);
    Ok(imp)
}

pub(crate) fn read_plr_raw(bytes: &[u8]) -> Result<LegacyImport, String> {
    match read_plr_stream(bytes) {
        Ok(r) => Ok(r),
        Err(e) => {
            // flow5 opens .plr files in text mode for writing: on Windows every
            // 0x0A byte then gets a 0x0D inserted before it.  Undo and retry.
            if bytes.windows(2).any(|w| w == b"\r\n") {
                let mut fixed = Vec::with_capacity(bytes.len());
                let mut i = 0;
                while i < bytes.len() {
                    if bytes[i] == b'\r' && bytes.get(i + 1) == Some(&b'\n') {
                        i += 1;
                        continue;
                    }
                    fixed.push(bytes[i]);
                    i += 1;
                }
                if let Ok(mut r) = read_plr_stream(&fixed) {
                    r.warnings.push("the file had Windows text-mode line-end translation (CR LF); it was undone".into());
                    return Ok(r);
                }
            }
            Err(e)
        }
    }
}

pub(crate) fn read_plr_stream(bytes: &[u8]) -> Res<LegacyImport> {
    let mut r = Rd::new(bytes, true, false);
    let mut imp = LegacyImport::default();
    let at = r.p;
    let n = r.i32("plr header")?;
    if n < 100000 {
        return r.fail(at, "plr header", format_args!("obsolete or unknown .plr format {n} (only xflr5 v1.99+ and flow5 files are supported)"));
    }
    if (500000..600000).contains(&n) {
        let nf = r.count("number of foils", 1)?;
        for _ in 0..nf {
            let f = fl5_foil(&mut r)?;
            push_foil(&mut imp, f);
        }
        let np = r.count("number of polars", 1)?;
        for _ in 0..np {
            let p = fl5_polar(&mut r)?;
            push_polar(&mut imp, p);
        }
    } else {
        let nf = r.count("number of foils", 1)?;
        for _ in 0..nf {
            let f = plr_foil(&mut r)?;
            push_foil(&mut imp, f);
        }
        let np = r.count("number of polars", 1)?;
        for _ in 0..np {
            let p = plr_polar(&mut r)?;
            push_polar(&mut imp, p);
        }
    }
    Ok(imp)
}

/// `xfl::serializeFoil` (xflr5) / `serial::serializeFoil` (flow5).
pub(crate) fn plr_foil(r: &mut Rd) -> Res<RawFoil> {
    let w = "plr foil";
    let fmt = r.fmt(w, 1000, 1010)?;
    let name = r.cstr(w)?;
    let desc = if fmt >= 1006 { r.cstr(w)? } else { String::new() };
    if fmt >= 1002 {
        r.skip_i32s(3, w)?; // stipple, width, color
    }
    if fmt >= 1003 {
        r.i32(w)?;
    }
    if fmt >= 1004 {
        r.skip_i32s(2, w)?;
    }
    let mut le_angle = 0.0;
    if fmt >= 1005 {
        let le_flap = r.i32(w)? != 0;
        let angle = r.flt(w)?;
        r.skip_flts(2, w)?; // its hinge
        if le_flap {
            le_angle = angle;
        }
    }
    let te_flap = r.i32(w)? != 0;
    let te_angle = r.flt(w)?;
    let xh = r.flt(w)?;
    let yh = r.flt(w)?;
    r.skip_flts(3, w)?; // formerly transition parameters
    let n = r.count("plr foil point count", 2 * r.flt_size())?;
    let (mut x, mut y) = (Vec::with_capacity(n), Vec::with_capacity(n));
    for _ in 0..n {
        x.push(r.flt(w)?);
        y.push(r.flt(w)?);
    }
    if fmt >= 1001 {
        let n = r.loose_count("plr foil current point count", 2 * r.flt_size())?;
        r.skip_flts(2 * n, w)?;
    }
    // format 1007 (flow5) stores the hinge as fractions, older ones in %
    let k = if fmt >= 1007 { 1.0 } else { 0.01 };
    Ok(RawFoil { name, desc, le_angle, te_flap, te_angle, hinge: (xh * k, yh * k), x, y })
}

/// `xfl::serializePolar` (xflr5) / `serial::serializePolarv6` (flow5).
pub(crate) fn plr_polar(r: &mut Rd) -> Res<RawPolar> {
    let w = "plr polar";
    let fmt = r.fmt(w, 1001, 1100)?;
    let at = r.p;
    let foil = r.cstr(w)?;
    let name = r.cstr(w)?;
    if foil.is_empty() || name.is_empty() {
        return r.fail(at, w, "empty foil or polar name");
    }
    let ptype = match r.i32(w)? {
        2 => 2,
        3 => 3,
        4 => 4,
        _ => 1,
    };
    r.skip_i32s(2, w)?;
    let re = r.i32(w)? as f64;
    let mach = r.flt(w)?;
    r.flt(w)?; // alpha spec
    let n = r.loose_count("plr polar point count", 10 * r.flt_size())?;
    let mut ncrit = r.flt(w)?;
    let mut xtop = r.flt(w)?;
    let mut xbot = r.flt(w)?;
    if fmt < 1005 {
        r.skip_i32s(3, w)?; // color, stipple, width
        if fmt >= 1002 {
            let at = r.p;
            let l = r.i32(w)?;
            if l != 0 && l != 1 {
                return r.fail(at, w, format_args!("invalid visibility flag {l}"));
            }
        }
        r.i32(w)?;
    } else {
        style_xfl(r)?;
    }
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
        if fmt >= 1004 {
            r.flt(w)?; // XCp
        }
        // xflr5 ignores duplicate points (same alpha, or same Re for type 4)
        let dup = pts.iter().any(|q: &RawPt| if ptype == 4 { (q.re - pre).abs() < 0.1 } else { (q.alpha - alpha).abs() < 0.001 });
        if !dup {
            pts.push(RawPt { alpha, cd, cdp, cl, cm, xtr1, xtr2, cpmn, re: pre, ctrl: 0.0 });
        }
    }
    if fmt >= 1003 {
        ncrit = r.f64(w)?;
        xtop = r.f64(w)?;
        xbot = r.f64(w)?;
    }
    Ok(RawPolar { foil, name, ptype, re, mach, ncrit, xtop, xbot, viscous: true, te_flap: 0.0, pts })
}
