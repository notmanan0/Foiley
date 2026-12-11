//! Geometry routines: NACA generation, paneling, LE finding, geometric
//! parameters, airfoil file reading (ports of naca.f, xgeom.f, PANGEN,
//! ABCOPY, LOAD, AREAD).

mod buffer;
mod pangen;

use crate::panel::ncalc;
use crate::spline::{curv, d2val, deval, scalc, segspl, seval, trisol};
use crate::xfoil::{XFoil, IBX, IQX};

/// ATAN2 with branch-cut continuity relative to THOLD (ATANC).
pub fn atanc(y: f64, x: f64, thold: f64) -> f64 {
    let pi = std::f64::consts::PI;
    let tpi = 2.0 * pi;
    let thnew = y.atan2(x);
    let dthet = thnew - thold;
    let s = if dthet >= 0.0 { pi } else { -pi };
    let dtcorr = dthet - tpi * ((dthet + s) / tpi).trunc();
    thold + dtcorr
}

/// NACA 4-digit. Returns (xb, yb, nb, name) with 1-based arrays.
pub fn naca4(ides: i32, nside: usize) -> (Vec<f64>, Vec<f64>, usize, String) {
    let an = 1.5;
    let n4 = ides / 1000;
    let n3 = (ides - n4 * 1000) / 100;
    let n2 = (ides - n4 * 1000 - n3 * 100) / 10;
    let n1 = ides - n4 * 1000 - n3 * 100 - n2 * 10;
    let m = n4 as f64 / 100.0;
    let p = n3 as f64 / 10.0;
    let t = (n2 * 10 + n1) as f64 / 100.0;
    let anp = an + 1.0;
    let mut xx = vec![0.0; nside + 1];
    let mut yt = vec![0.0; nside + 1];
    let mut yc = vec![0.0; nside + 1];
    for i in 1..=nside {
        let frac = (i - 1) as f64 / (nside - 1) as f64;
        xx[i] = if i == nside { 1.0 } else { 1.0 - anp * frac * (1.0 - frac).powf(an) - (1.0 - frac).powf(anp) };
        let x = xx[i];
        yt[i] = (0.29690 * x.sqrt() - 0.12600 * x - 0.35160 * x * x + 0.28430 * x * x * x - 0.10150 * x.powi(4)) * t / 0.20;
        yc[i] = if x < p {
            m / (p * p) * (2.0 * p * x - x * x)
        } else {
            m / ((1.0 - p) * (1.0 - p)) * ((1.0 - 2.0 * p) + 2.0 * p * x - x * x)
        };
    }
    let (xb, yb, nb) = assemble(&xx, &yt, &yc, nside);
    (xb, yb, nb, format!("NACA {}{}{}{}", n4, n3, n2, n1))
}

fn assemble(xx: &[f64], yt: &[f64], yc: &[f64], nside: usize) -> (Vec<f64>, Vec<f64>, usize) {
    let mut xb = vec![0.0; 2 * nside + 1];
    let mut yb = vec![0.0; 2 * nside + 1];
    let mut ib = 0;
    for i in (1..=nside).rev() {
        ib += 1;
        xb[ib] = xx[i];
        yb[ib] = yc[i] + yt[i];
    }
    for i in 2..=nside {
        ib += 1;
        xb[ib] = xx[i];
        yb[ib] = yc[i] - yt[i];
    }
    (xb, yb, ib)
}

/// NACA 5-digit. Returns None for illegal designation.
pub fn naca5(ides: i32, nside: usize) -> Option<(Vec<f64>, Vec<f64>, usize, String)> {
    let an = 1.5;
    let n5 = ides / 10000;
    let n4 = (ides - n5 * 10000) / 1000;
    let n3 = (ides - n5 * 10000 - n4 * 1000) / 100;
    let n2 = (ides - n5 * 10000 - n4 * 1000 - n3 * 100) / 10;
    let n1 = ides - n5 * 10000 - n4 * 1000 - n3 * 100 - n2 * 10;
    let n543 = 100 * n5 + 10 * n4 + n3;
    let (m, c) = match n543 {
        210 => (0.0580, 361.4),
        220 => (0.1260, 51.64),
        230 => (0.2025, 15.957),
        240 => (0.2900, 6.643),
        250 => (0.3910, 3.230),
        _ => {
            crate::outln!(" Illegal 5-digit designation");
            crate::outln!(" First three digits must be 210, 220, ... 250");
            return None;
        }
    };
    let t = (n2 * 10 + n1) as f64 / 100.0;
    let anp = an + 1.0;
    let mut xx = vec![0.0; nside + 1];
    let mut yt = vec![0.0; nside + 1];
    let mut yc = vec![0.0; nside + 1];
    for i in 1..=nside {
        let frac = (i - 1) as f64 / (nside - 1) as f64;
        xx[i] = if i == nside { 1.0 } else { 1.0 - anp * frac * (1.0 - frac).powf(an) - (1.0 - frac).powf(anp) };
        let x = xx[i];
        yt[i] = (0.29690 * x.sqrt() - 0.12600 * x - 0.35160 * x * x + 0.28430 * x * x * x - 0.10150 * x.powi(4)) * t / 0.20;
        yc[i] = if x < m {
            (c / 6.0) * (x * x * x - 3.0 * m * x * x + m * m * (3.0 - m) * x)
        } else {
            (c / 6.0) * m * m * m * (1.0 - x)
        };
    }
    let (xb, yb, nb) = assemble(&xx, &yt, &yc, nside);
    Some((xb, yb, nb, format!("NACA {}{}{}{}{}", n5, n4, n3, n2, n1)))
}

/// Leading edge spline parameter (LEFIND).
pub fn lefind(x: &[f64], xp: &[f64], y: &[f64], yp: &[f64], s: &[f64], n: usize) -> f64 {
    let dseps = (s[n] - s[1]) * 1.0e-5;
    let xte = 0.5 * (x[1] + x[n]);
    let yte = 0.5 * (y[1] + y[n]);
    let mut i = 3;
    while i <= n - 2 {
        let dxte = x[i] - xte;
        let dyte = y[i] - yte;
        let dx = x[i + 1] - x[i];
        let dy = y[i + 1] - y[i];
        if dxte * dx + dyte * dy < 0.0 {
            break;
        }
        i += 1;
    }
    let mut sle = s[i];
    if s[i] == s[i - 1] {
        return sle;
    }
    for _ in 0..50 {
        let xle = seval(sle, x, xp, s, n);
        let yle = seval(sle, y, yp, s, n);
        let dxds = deval(sle, x, xp, s, n);
        let dyds = deval(sle, y, yp, s, n);
        let dxdd = d2val(sle, x, xp, s, n);
        let dydd = d2val(sle, y, yp, s, n);
        let xchord = xle - xte;
        let ychord = yle - yte;
        let res = xchord * dxds + ychord * dyds;
        let ress = dxds * dxds + dyds * dyds + xchord * dxdd + ychord * dydd;
        let mut dsle = -res / ress;
        dsle = dsle.max(-0.02 * (xchord + ychord).abs());
        dsle = dsle.min(0.02 * (xchord + ychord).abs());
        sle += dsle;
        if dsle.abs() < dseps {
            return sle;
        }
    }
    crate::outln!(" LEFIND:  LE point not found.  Continuing...");
    s[i]
}

/// Opposite point on airfoil with same chordwise x (SOPPS).
#[allow(clippy::too_many_arguments)]
pub fn sopps(si: f64, x: &[f64], xp: &[f64], y: &[f64], yp: &[f64], s: &[f64], n: usize, sle: f64) -> f64 {
    let slen = s[n] - s[1];
    let xle = seval(sle, x, xp, s, n);
    let yle = seval(sle, y, yp, s, n);
    let xte = 0.5 * (x[1] + x[n]);
    let yte = 0.5 * (y[1] + y[n]);
    let chord = ((xte - xle).powi(2) + (yte - yle).powi(2)).sqrt();
    let dxc = (xte - xle) / chord;
    let dyc = (yte - yle) / chord;
    let (inn, inopp) = if si < sle { (1, n) } else { (n, 1) };
    let sfrac = (si - sle) / (s[inn] - sle);
    let mut sopp = sle + sfrac * (s[inopp] - sle);
    if sfrac.abs() <= 1.0e-5 {
        return sle;
    }
    let xi = seval(si, x, xp, s, n);
    let yi = seval(si, y, yp, s, n);
    let xbar = (xi - xle) * dxc + (yi - yle) * dyc;
    for _ in 0..12 {
        let xopp = seval(sopp, x, xp, s, n);
        let yopp = seval(sopp, y, yp, s, n);
        let xoppd = deval(sopp, x, xp, s, n);
        let yoppd = deval(sopp, y, yp, s, n);
        let res = (xopp - xle) * dxc + (yopp - yle) * dyc - xbar;
        let resd = xoppd * dxc + yoppd * dyc;
        if res.abs() / slen < 1.0e-5 {
            return sopp;
        }
        if resd == 0.0 {
            break;
        }
        let dsopp = -res / resd;
        sopp += dsopp;
        if dsopp.abs() / slen < 1.0e-5 {
            return sopp;
        }
    }
    crate::outln!(" SOPPS: Opposite-point location failed. Continuing...");
    sle + sfrac * (s[inopp] - sle)
}

/// Scale coordinates to unit chord (NORM).
pub fn norm(x: &mut [f64], xp: &mut [f64], y: &mut [f64], yp: &mut [f64], s: &mut [f64], n: usize) {
    scalc(x, y, s, n);
    segspl(x, xp, s, n);
    segspl(y, yp, s, n);
    let sle = lefind(x, xp, y, yp, s, n);
    let xmax = 0.5 * (x[1] + x[n]);
    let xmin = seval(sle, x, xp, s, n);
    let ymin = seval(sle, y, yp, s, n);
    let fudge = 1.0 / (xmax - xmin);
    for i in 1..=n {
        x[i] = (x[i] - xmin) * fudge;
        y[i] = (y[i] - ymin) * fudge;
        s[i] *= fudge;
    }
}

/// Section properties (AECALC). Returns (area, xcen, ycen, ei11, ei22, apx1, apx2).
pub fn aecalc(n: usize, x: &[f64], y: &[f64], t: &[f64], itype: i32) -> (f64, f64, f64, f64, f64, f64, f64) {
    let pi = std::f64::consts::PI;
    let (mut sint, mut aint, mut xint, mut yint, mut xxint, mut xyint, mut yyint) = (0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0);
    for io in 1..=n {
        let ip = if io == n { 1 } else { io + 1 };
        let dx = x[io] - x[ip];
        let dy = y[io] - y[ip];
        let xa = (x[io] + x[ip]) * 0.5;
        let ya = (y[io] + y[ip]) * 0.5;
        let ta = (t[io] + t[ip]) * 0.5;
        let ds = (dx * dx + dy * dy).sqrt();
        sint += ds;
        if itype == 1 {
            let da = ya * dx;
            aint += da;
            xint += xa * da;
            yint += ya * da / 2.0;
            xxint += xa * xa * da;
            xyint += xa * ya * da / 2.0;
            yyint += ya * ya * da / 3.0;
        } else {
            let da = ta * ds;
            aint += da;
            xint += xa * da;
            yint += ya * da;
            xxint += xa * xa * da;
            xyint += xa * ya * da;
            yyint += ya * ya * da;
        }
    }
    let area = aint;
    if aint == 0.0 {
        return (area, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0f64.atan2(0.0));
    }
    let xcen = xint / aint;
    let ycen = yint / aint;
    let eixx = yyint - ycen * ycen * aint;
    let eixy = xyint - xcen * ycen * aint;
    let eiyy = xxint - xcen * xcen * aint;
    let eisq = 0.25 * (eixx - eiyy).powi(2) + eixy * eixy;
    let sgn = if eiyy - eixx >= 0.0 { 1.0 } else { -1.0 };
    let ei11 = 0.5 * (eixx + eiyy) - sgn * eisq.sqrt();
    let ei22 = 0.5 * (eixx + eiyy) + sgn * eisq.sqrt();
    let (mut apx1, mut apx2);
    if ei11 == 0.0 || ei22 == 0.0 || eisq / (ei11 * ei22) < (0.001 * sint).powi(4) {
        apx1 = 0.0;
        apx2 = 1.0f64.atan2(0.0);
    } else {
        let c1 = eixy;
        let s1 = eixx - ei11;
        let c2 = eixy;
        let s2 = eixx - ei22;
        if s1.abs() > s2.abs() {
            apx1 = s1.atan2(c1);
            apx2 = apx1 + 0.5 * pi;
        } else {
            apx2 = s2.atan2(c2);
            apx1 = apx2 - 0.5 * pi;
        }
        if apx1 < -0.5 * pi {
            apx1 += pi;
        }
        if apx1 > 0.5 * pi {
            apx1 -= pi;
        }
        if apx2 < -0.5 * pi {
            apx2 += pi;
        }
        if apx2 > 0.5 * pi {
            apx2 -= pi;
        }
    }
    (area, xcen, ycen, ei11, ei22, apx1, apx2)
}

/// Max thickness & camber at discrete points (TCCALC). Returns (thick, xthick, cambr, xcambr).
pub fn tccalc(x: &[f64], xp: &[f64], y: &[f64], yp: &[f64], s: &[f64], n: usize) -> (f64, f64, f64, f64) {
    let sle = lefind(x, xp, y, yp, s, n);
    let xle = seval(sle, x, xp, s, n);
    let yle = seval(sle, y, yp, s, n);
    let xte = 0.5 * (x[1] + x[n]);
    let yte = 0.5 * (y[1] + y[n]);
    let chord = ((xte - xle).powi(2) + (yte - yle).powi(2)).sqrt();
    let dxc = (xte - xle) / chord;
    let dyc = (yte - yle) / chord;
    let (mut thick, mut xthick, mut cambr, mut xcambr) = (0.0f64, 0.0, 0.0f64, 0.0);
    for i in 1..=n {
        let ybar = (y[i] - yle) * dxc - (x[i] - xle) * dyc;
        let sopp = sopps(s[i], x, xp, y, yp, s, n, sle);
        let xopp = seval(sopp, x, xp, s, n);
        let yopp = seval(sopp, y, yp, s, n);
        let ybarop = (yopp - yle) * dxc - (xopp - xle) * dyc;
        let yc = 0.5 * (ybar + ybarop);
        let yt = (ybar - ybarop).abs();
        if yc.abs() > cambr.abs() {
            cambr = yc;
            xcambr = xopp;
        }
        if yt.abs() > thick.abs() {
            thick = yt;
            xthick = xopp;
        }
    }
    (thick, xthick, cambr, xcambr)
}

/// Geometric parameters of airfoil shape (GEOPAR).
#[derive(Clone, Copy, Debug, Default)]
pub struct GeoPar {
    pub sle: f64,
    pub chord: f64,
    pub area: f64,
    pub radle: f64,
    pub angte: f64,
    pub ei11a: f64,
    pub ei22a: f64,
    pub apx1a: f64,
    pub apx2a: f64,
    pub ei11t: f64,
    pub ei22t: f64,
    pub apx1t: f64,
    pub apx2t: f64,
    pub thick: f64,
    pub xthick: f64,
    pub cambr: f64,
    pub xcambr: f64,
}

pub fn geopar(x: &[f64], xp: &[f64], y: &[f64], yp: &[f64], s: &[f64], n: usize, verbose: bool) -> GeoPar {
    let sle = lefind(x, xp, y, yp, s, n);
    let xle = seval(sle, x, xp, s, n);
    let yle = seval(sle, y, yp, s, n);
    let xte = 0.5 * (x[1] + x[n]);
    let yte = 0.5 * (y[1] + y[n]);
    let chord = ((xte - xle).powi(2) + (yte - yle).powi(2)).sqrt();
    let curvle = curv(sle, x, xp, y, yp, s, n);
    let radle = if curvle.abs() > 0.001 * (s[n] - s[1]) { 1.0 / curvle } else { 0.0 };
    let ang1 = (-yp[1]).atan2(-xp[1]);
    let ang2 = atanc(yp[n], xp[n], ang1);
    let angte = ang2 - ang1;
    let t = vec![1.0; n + 1];
    let (area, _, _, ei11a, ei22a, apx1a, apx2a) = aecalc(n, x, y, &t, 1);
    let (_, _, _, ei11t, ei22t, apx1t, apx2t) = aecalc(n, x, y, &t, 2);
    let (thick, xthick, cambr, xcambr) = tccalc(x, xp, y, yp, s, n);
    if verbose {
        crate::outln!(" Max thickness = {:12.6}  at x = {:7.3}", thick, xthick);
        crate::outln!(" Max camber    = {:12.6}  at x = {:7.3}", cambr, xcambr);
    }
    GeoPar {
        sle,
        chord,
        area,
        radle,
        angte,
        ei11a,
        ei22a,
        apx1a,
        apx2a,
        ei11t,
        ei22t,
        apx1t,
        apx2t,
        thick,
        xthick,
        cambr,
        xcambr,
    }
}

/// Max panel corner angle (CANG). Returns (imax, amax).
// 3.1415926 is the Fortran literal; PI would change the result bits
#[allow(clippy::approx_constant)]
pub fn cang(x: &[f64], y: &[f64], n: usize) -> (usize, f64) {
    let mut amax: f64 = 0.0;
    let mut imax = 1;
    for i in 2..n {
        let (mut dx1, mut dy1) = (x[i] - x[i - 1], y[i] - y[i - 1]);
        let (mut dx2, mut dy2) = (x[i] - x[i + 1], y[i] - y[i + 1]);
        if dx1 == 0.0 && dy1 == 0.0 && i >= 3 {
            dx1 = x[i] - x[i - 2];
            dy1 = y[i] - y[i - 2];
        }
        if dx2 == 0.0 && dy2 == 0.0 && i + 2 <= n {
            dx2 = x[i] - x[i + 2];
            dy2 = y[i] - y[i + 2];
        }
        let crossp = (dx2 * dy1 - dy2 * dx1) / ((dx1 * dx1 + dy1 * dy1) * (dx2 * dx2 + dy2 * dy2)).sqrt();
        let angl = crossp.asin() * (180.0 / 3.1415926);
        if angl.abs() > amax.abs() {
            amax = angl;
            imax = i;
        }
    }
    (imax, amax)
}

/// Parse up to `nmax` floats from a string in Fortran list-directed style
/// (blanks/commas/tabs separate). Returns None on a parse error.
pub fn getflt(line: &str, nmax: usize) -> Option<Vec<f64>> {
    let mut out = Vec::new();
    for tok in line.split([' ', ',', '\t']).filter(|t| !t.is_empty()) {
        if out.len() >= nmax {
            break;
        }
        let t = tok.replace(['d', 'D'], "e");
        match t.parse::<f64>() {
            Ok(v) => out.push(v),
            Err(_) => {
                // Fortran list-directed read accepts integers like "1." etc. — anything else is an error
                return None;
            }
        }
    }
    Some(out)
}

/// Result of reading an airfoil file (AREAD).
pub struct AreadResult {
    pub x: Vec<f64>,
    pub y: Vec<f64>,
    pub n: usize,
    pub name: String,
    pub ispars: String,
    pub itype: i32,
}

/// Read airfoil coordinate file (AREAD). itype: 0 error, 1 plain, 2 labeled, 3 MSES.
pub fn aread(fname: &str, nmax: usize) -> AreadResult {
    let fail = |msg: &str| {
        crate::outln!("{}", msg);
        crate::outln!(" *** LOAD NOT COMPLETED ***");
        AreadResult { x: vec![0.0], y: vec![0.0], n: 0, name: String::new(), ispars: String::new(), itype: 0 }
    };
    let text = match std::fs::read_to_string(fname.trim()) {
        Ok(t) => t,
        Err(_) => return fail(&format!("\n File OPEN error.  Nonexistent file:  {}", fname.trim())),
    };
    let lines: Vec<&str> = text.lines().collect();
    let is_comment = |l: &str| l.starts_with('#') || l.starts_with('!');
    let mut idx = 0;
    while idx < lines.len() && is_comment(lines[idx]) {
        idx += 1;
    }
    if idx >= lines.len() {
        return fail("\n File READ error.  Unrecognizable file format");
    }
    let line1 = lines[idx];
    let mut idx2 = idx + 1;
    while idx2 < lines.len() && is_comment(lines[idx2]) {
        idx2 += 1;
    }
    if idx2 >= lines.len() {
        return fail("\n File READ error.  Unrecognizable file format");
    }
    let line2 = lines[idx2];
    let mut name = String::new();
    let mut ispars = String::new();
    let itype;
    let start;
    match getflt(line1, 2) {
        Some(a) if a.len() >= 2 => {
            crate::outln!("\n Plain airfoil file");
            itype = 1;
            start = 0;
        }
        _ => {
            name = line1.to_string();
            match getflt(line2, 4) {
                None => return fail("\n File READ error.  Unrecognizable file format"),
                Some(a) if a.len() < 2 => return fail("\n File READ error.  Unrecognizable file format"),
                Some(a) if a.len() < 4 => {
                    crate::outln!("\n Labeled airfoil file.  Name:  {}", name);
                    itype = 2;
                    start = idx + 1;
                }
                Some(_) => {
                    crate::outln!("\n MSES airfoil file.  Name:  {}", name);
                    itype = 3;
                    ispars = line2.to_string();
                    start = idx2 + 1;
                }
            }
        }
    }
    let mut x = vec![0.0];
    let mut y = vec![0.0];
    for l in &lines[start..] {
        if is_comment(l) {
            continue;
        }
        let a = match getflt(l, 2) {
            Some(a) => a,
            None => return fail("\n File READ error.  Unrecognizable file format"),
        };
        if a.len() < 2 {
            continue;
        }
        if a[0] == 999.0 && a[1] == 999.0 {
            break; // first element only
        }
        if x.len() > nmax {
            return fail(&format!("\n Buffer array size exceeded\n Maximum number of points: {:4}", nmax));
        }
        x.push(a[0]);
        y.push(a[1]);
    }
    let n = x.len() - 1;
    AreadResult { x, y, n, name, ispars, itype }
}
