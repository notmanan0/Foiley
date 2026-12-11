//! Polar storage and XFoil polar files: POLWRIT / POLREAD / POLREF
//! (iopol.f), PINDEX.INC column definitions, HSORT, and Fortran
//! unformatted-sequential record helpers for the polar dump file.

use crate::fmt::{e_fmt, f_fmt, fixed};

// ---- PINDEX.INC ---------------------------------------------------------
pub const IAL: usize = 1;
pub const ICL: usize = 2;
pub const ICD: usize = 3;
pub const ICM: usize = 4;
pub const ICV: usize = 6;
pub const ICP: usize = 7;
pub const IMA: usize = 8;
pub const IRE: usize = 9;
pub const INC: usize = 10;
pub const ICH: usize = 11;
pub const IMC: usize = 12;
pub const IPTOT: usize = 14;

pub const JTP: usize = 1;
pub const JTN: usize = 2;
pub const JNC: usize = 3;
pub const JTI: usize = 4;
pub const JPTOT: usize = 4;

pub const CPOLNAME: [&str; IPTOT + 1] =
    ["", "alpha", "CL", "CD", "CM", "CDw", "CDv", "CDp", "Mach", "Re", "Ncrit", "Chinge", "Cpmin", "CDh", "Cmdot"];

/// (kind, width, decimals) of CPOLFORM; kind 'F' or 'E'
pub const CPOLFORM: [(char, usize, usize); IPTOT + 1] = [
    ('F', 0, 0),
    ('F', 7, 3),
    ('F', 9, 4),
    ('F', 10, 5),
    ('F', 9, 4),
    ('F', 10, 5),
    ('F', 10, 5),
    ('F', 10, 5),
    ('F', 8, 4),
    ('E', 11, 3),
    ('F', 7, 3),
    ('F', 10, 5),
    ('F', 9, 4),
    ('F', 11, 5),
    ('F', 9, 5),
];

pub const CPOLSNAME: [&str; JPTOT + 1] = ["", "Xtrip", "Xtr", "Ncrit", "Itr"];
pub const CPOLSFORM: [(char, usize, usize); JPTOT + 1] = [('F', 0, 0), ('F', 9, 4), ('F', 9, 4), ('F', 7, 3), ('F', 9, 4)];

pub const VERSION: f64 = 6.99;

fn fmt_val(kind: char, w: usize, d: usize, v: f64) -> String {
    if kind == 'E' {
        e_fmt(v, w, d)
    } else {
        f_fmt(v, w, d)
    }
}

/// One converged operating point (used by the sequence solver, sweep.rs).
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct PolarPoint {
    pub alpha: f64,
    pub cl: f64,
    pub cd: f64,
    pub cdp: f64,
    pub cm: f64,
    pub cdv: f64,
    pub mach: f64,
    pub re: f64,
    pub ncrit: f64,
    pub ncrit_bot: f64,
    pub itr_top: f64,
    pub itr_bot: f64,
    pub xtr_top: f64,
    pub xtr_bot: f64,
    pub xtrip_top: f64,
    pub xtrip_bot: f64,
    pub chinge: f64,
    pub cpmin: f64,
    pub converged: bool,
}

/// One stored polar (CPOL, CPOLSD, CPOLXY and per-polar parameters).
#[derive(Clone, Debug)]
pub struct Polar {
    /// NAMEPOL (CHARACTER*48, stripped)
    pub name: String,
    /// CODEPOL (as read from a file, may carry trailing blanks)
    pub code: String,
    /// VERSPOL
    pub vers: f64,
    /// PFNAME, PFNAMX
    pub pfname: String,
    pub pfnamx: String,
    pub reyn: f64,
    pub mach: f64,
    pub acrit: f64,
    pub acrit_bot: Option<f64>,
    /// XSTRIPP(1..2) (index 0 unused)
    pub xstrip: [f64; 3],
    pub ptrat: f64,
    pub etap: f64,
    pub retyp: i32,
    pub matyp: i32,
    /// CPOL(ia, k): row ia-1, column k (1..IPTOT)
    pub cpol: Vec<[f64; IPTOT + 1]>,
    /// CPOLSD(ia, is, jp): row ia-1, [jp][is]
    pub cpolsd: Vec<[[f64; 3]; JPTOT + 1]>,
    /// NXYPOL and CPOLXY(.,1..2)  (1-based)
    pub nxy: usize,
    pub xyx: Vec<f64>,
    pub xyy: Vec<f64>,
}

impl Default for Polar {
    fn default() -> Self {
        Polar {
            name: String::new(),
            code: String::new(),
            vers: 0.0,
            pfname: String::new(),
            pfnamx: String::new(),
            reyn: 0.0,
            mach: 0.0,
            acrit: 0.0,
            acrit_bot: None,
            xstrip: [0.0; 3],
            ptrat: 0.0,
            etap: 0.0,
            retyp: 0,
            matyp: 0,
            cpol: Vec::new(),
            cpolsd: Vec::new(),
            nxy: 0,
            xyx: vec![0.0; crate::xfoil::IQX + 1],
            xyy: vec![0.0; crate::xfoil::IQX + 1],
        }
    }
}

impl Polar {
    /// NAPOL
    pub fn na(&self) -> usize {
        self.cpol.len()
    }
}

/// POLWRIT: returns the text of the polar file / listing.
#[allow(clippy::too_many_arguments)]
pub fn polwrit(
    pol: &Polar,
    lhead: bool,
    ia1: i64,
    ia2: i64,
    ipol: &[usize],
    nipol: usize,
    jpol: &[usize],
    njpol: usize,
    code: &str,
    version: f64,
) -> String {
    let nbl = 1usize;
    let mut out = String::new();
    if lhead {
        out.push_str("  \n");
        out.push_str(&format!("       {}         Version{}\n", code, f_fmt(version, 5, 2)));
        out.push_str("  \n");
        out.push_str(&format!(" Calculated polar for: {}\n", fixed(&pol.name, 48)));
        out.push_str("  \n");
        let line1 = match pol.retyp {
            1 => " Reynolds number fixed       ",
            2 => " Reynolds number ~ 1/sqrt(CL)",
            3 => " Reynolds number ~ 1/CL      ",
            _ => "                             ",
        };
        let line2 = match pol.matyp {
            1 => "   Mach number fixed         ",
            2 => "   Mach number ~ 1/sqrt(CL)  ",
            3 => "   Mach number ~ 1/CL        ",
            _ => "                             ",
        };
        out.push_str(&format!(" {}{}{}{}\n", i_fmt(pol.retyp as i64, 1), i_fmt(pol.matyp as i64, 2), line1, line2));
        out.push_str("  \n");
        out.push_str(&format!(" xtrf = {} (top)    {} (bottom)  \n", f_fmt(pol.xstrip[1], 7, 3), f_fmt(pol.xstrip[2], 9, 3)));
        out.push_str(&format!(
            " Mach = {}     Re = {} e 6     Ncrit = {}\n",
            f_fmt(pol.mach, 7, 3),
            f_fmt(pol.reyn / 1.0e6, 9, 3),
            if version >= 6.99 { format!("{}{}", f_fmt(pol.acrit, 7, 3), f_fmt(pol.acrit_bot.unwrap_or(pol.acrit), 7, 3)) } else { f_fmt(pol.acrit, 7, 3) }
        ));
        if pol.ptrat != 0.0 {
            out.push_str(&format!(" pi_p = {}     eta_p = {}\n", f_fmt(pol.ptrat, 7, 4), f_fmt(pol.etap, 9, 4)));
        }
        out.push_str("  \n");

        let mut linel = vec![b' '; 256];
        let mut lined = vec![b' '; 256];
        let put = |buf: &mut Vec<u8>, a: usize, s: &[u8]| {
            for (i, &ch) in s.iter().enumerate() {
                if a - 1 + i < buf.len() {
                    buf[a - 1 + i] = ch;
                }
            }
        };
        let dashes = |n: usize| vec![b'-'; n.min(32)];
        let mut kl = 1usize;
        let mut kd = 1usize;
        for &ip in ipol.iter().take(nipol) {
            if ip == 0 || ip > IPTOT {
                continue;
            }
            let nform = CPOLFORM[ip].1;
            let nm = CPOLNAME[ip].as_bytes();
            let nname = nm.len();
            let nblank = ((nform as i64 - nname as i64 + 2) / 2).max(0) as usize;
            put(&mut linel, kl + 1 + nblank, nm);
            kl += nform;
            put(&mut lined, kd + 2, &dashes(nform - 1));
            kd += nform;
        }
        for &jp in jpol.iter().take(njpol) {
            if jp == 0 || jp > JPTOT {
                continue;
            }
            let nform = CPOLSFORM[jp].1;
            let nm = CPOLSNAME[jp];
            let nname = nm.len();
            let nblank = ((nform as i64 - nname as i64 - 2) / 2).max(0) as usize;
            for _n in 1..=nbl {
                put(&mut linel, kl + 1 + nblank, format!("Top_{}", nm).as_bytes());
                kl += nform;
                put(&mut lined, kd + 2, &dashes(nform - 1));
                kd += nform;
                put(&mut linel, kl + 1 + nblank, format!("Bot_{}", nm).as_bytes());
                kl += nform;
                put(&mut lined, kd + 2, &dashes(nform - 1));
                kd += nform;
            }
        }
        // LINEL / LINED are CHARACTER*128
        let kl = kl.min(128);
        let kd = kd.min(128);
        out.push_str(std::str::from_utf8(&linel[..kl]).unwrap());
        out.push('\n');
        out.push_str(std::str::from_utf8(&lined[..kd]).unwrap());
        out.push('\n');
    }

    if ia2 >= ia1 && ia1 >= 1 {
        for ia in ia1..=ia2 {
            let ia = ia as usize;
            if ia > pol.cpol.len() {
                break;
            }
            let row = &pol.cpol[ia - 1];
            let mut s = String::from(" ");
            for &ip in ipol.iter().take(nipol) {
                if ip == 0 || ip > IPTOT {
                    continue;
                }
                let (k, w, d) = CPOLFORM[ip];
                s += &fmt_val(k, w, d, row[ip]);
            }
            for &jp in jpol.iter().take(njpol) {
                if jp == 0 || jp > JPTOT {
                    continue;
                }
                let (k, w, d) = CPOLSFORM[jp];
                for is in 1..=2 * nbl {
                    s += &fmt_val(k, w, d, pol.cpolsd[ia - 1][jp][is]);
                }
            }
            s.push('\n');
            out.push_str(&s);
        }
    }
    out
}

/// Fortran Iw
pub fn i_fmt(v: i64, w: usize) -> String {
    let s = v.to_string();
    if s.len() > w {
        "*".repeat(w)
    } else {
        format!("{:>w$}", s, w = w)
    }
}

/// Formatted-file record terminators as written by the (Windows) gfortran
/// runtime: "\r\n" on Windows, "\n" elsewhere.
pub fn eol(s: &str) -> String {
    if cfg!(windows) {
        s.replace('\n', "\r\n")
    } else {
        s.to_string()
    }
}
