//! XFoil-compatible batch script runner.  Existing XFoil batch scripts that
//! use the analysis commands run unchanged:
//!
//! * top level: `NACA`, `LOAD`, `NORM`, `PANE`, `PCOP`, `PPAR`, `PLOP` (read
//!   and ignored), `SAVE`, `PSAV`, `OPER`, `GDES`, `MDES`, `QDES`, `QUIT`;
//! * `OPER`: `VISC`, `RE`, `MACH`, `TYPE`, `ITER`, `INIT`, `VPAR`, `PACC`,
//!   `ALFA`, `CL`, `CLI`, `ASEQ`, `CSEQ`, `CPWR`, `CPMN`, `DUMP`;
//! * `VPAR`: `XTR`, `N`, `NT`, `NB`, `WAKE`, `VACC`, `INIT`, `LAG`, `GB`,
//!   `CTR`, `CFAC`, `REST`, `SHOW`;
//! * `GDES`: `FLAP`, `TGAP`, `LERA`, `TFAC`, `HIGH`, `DERO`, `EXEC`;
//! * `MDES`: `EXEC`, `FILT`, `QSET`, `INIT`;  `QDES`: `MARK`, `EXEC`,
//!   `QSET`, `SMOO`, `REST`.
//!
//! XFoil's other menus and commands (plotting, cursor input, interpolation,
//! flap hinge moments, MSES files, defaults files) are not part of Foiley.  A
//! missing argument is read from the next line, as XFoil's prompts would.
//! [`Session::problems`] counts the commands that were not carried out, so a
//! caller can report that the script did not do what it says.

use crate::fmt::f_fmt;
use crate::geom::getflt;
use crate::inverse::{mdes, qdes};
use crate::xfoil::{XFoil, DTOR, IQX};
use crate::xpol::*;
use std::io::BufRead;

/// Line-oriented input.
pub struct Input {
    lines: Box<dyn Iterator<Item = String>>,
    pub eof: bool,
}

impl Input {
    pub fn stdin() -> Self {
        let lines = std::io::stdin().lock().lines().map_while(Result::ok).collect::<Vec<_>>();
        Input { lines: Box::new(lines.into_iter()), eof: false }
    }
    pub fn from_string(s: &str) -> Self {
        let v: Vec<String> = s.lines().map(|l| l.to_string()).collect();
        Input { lines: Box::new(v.into_iter()), eof: false }
    }
    /// The next line ("" at the end of the input).
    pub fn read_line(&mut self) -> String {
        self.lines.next().unwrap_or_else(|| {
            self.eof = true;
            String::new()
        })
    }
    /// The next command and its argument (`QUIT` at the end of the input).
    pub fn command(&mut self) -> (String, String) {
        match self.lines.next() {
            Some(l) => split_command(&l),
            None => {
                self.eof = true;
                ("QUIT".into(), String::new())
            }
        }
    }
    /// A real from the next line; a blank line keeps `def`.
    pub fn real(&mut self, def: f64) -> f64 {
        let l = self.read_line();
        getflt(&l, 1).and_then(|v| v.first().copied()).unwrap_or(def)
    }
}

/// Split "comand arguments" into (COMAND uppercased <= 4 chars, COMARG), as
/// XFoil's ASKC: the command ends at the first blank, "+", "-", ".", "," or
/// numeral.
pub fn split_command(line: &str) -> (String, String) {
    let l: String = line.chars().take(128).collect::<String>().replace('\t', " ");
    let l = l.trim_start_matches(' ');
    let k = l.find(|c: char| c == ' ' || c == '-' || c == '+' || c == '.' || c == ',' || c.is_ascii_digit());
    let (c, rest): (String, &str) = match k {
        Some(0) => (l.chars().take(4).collect(), l),
        Some(k) => (l[..k].chars().take(4).collect(), &l[k..]),
        None => {
            let c: String = l.chars().take(4).collect();
            let rest = if l.len() > 4 && l.is_char_boundary(4) { &l[4..] } else { "" };
            (c, rest)
        }
    };
    (c.trim_end_matches(' ').to_ascii_uppercase(), rest.trim_matches(' ').to_string())
}

/// Numeric arguments of a command.
pub fn args(comarg: &str) -> (Vec<f64>, Vec<i64>) {
    let r = getflt(comarg, 20).unwrap_or_default();
    let i = r.iter().map(|&v| if v.abs() > 2.1e9 { 1 << 30 } else { v as i64 }).collect();
    (r, i)
}

/// A CHARACTER*n assignment, stripped.
fn field(s: &str, n: usize) -> String {
    s.chars().take(n).collect::<String>().trim_matches(' ').to_string()
}

/// Columns of the polar save file (XFoil's IPOL/JPOL defaults).
const IPOL: [usize; 5] = [IAL, ICL, ICD, ICP, ICM];
const JPOL: [usize; 2] = [JTN, JTI];

/// A script session: the XFoil state, the input and the polar being stored.
pub struct Session {
    pub xf: XFoil,
    pub input: Input,
    pub polars: Vec<Polar>,
    pub ipact: usize,
    pub qdes_state: qdes::QdesState,
    pub mdes_state: mdes::MdesState,
    /// the active polar's save file is open for appending
    lpfile: bool,
    /// commands that are unknown or failed
    pub problems: usize,
    aa: (f64, f64, f64),
    clseq: (f64, f64, f64),
}

const ANGTOL: f64 = 40.0;
const LOCKED: &str = "\n * Polar is being accumulated.\n * Cannot change its parameters in midstream.";

/// What sets a polar apart from the one in a save file, whose header is
/// printed with 3 decimals.
fn polar_differences(p: &Polar, file: &crate::polar::FoilPolar) -> Vec<&'static str> {
    let near = |a: f64, b: f64| (a - b).abs() < 6e-4;
    let bot = |top: f64, b: Option<f64>| b.unwrap_or(top);
    [
        ("airfoil", p.name.trim() == file.foil.trim()),
        ("type", p.retyp == file.polar_type as i32),
        ("Re", near(p.reyn / 1e6, file.re / 1e6)),
        ("Mach", near(p.mach, file.mach)),
        ("Ncrit", near(p.acrit, file.ncrit) && near(bot(p.acrit, p.acrit_bot), bot(file.ncrit, file.ncrit_bot))),
        ("trips", near(p.xstrip[1], file.xtr_top) && near(p.xstrip[2], file.xtr_bot)),
    ]
    .into_iter()
    .filter(|(_, same)| !same)
    .map(|(what, _)| what)
    .collect()
}

impl Session {
    pub fn new(input: Input) -> Self {
        let mut xf = XFoil::new();
        xf.verbose = true;
        Session {
            xf,
            input,
            polars: Vec::new(),
            ipact: 0,
            qdes_state: Default::default(),
            mdes_state: Default::default(),
            lpfile: false,
            problems: 0,
            aa: (0.0, 0.0, 0.0),
            clseq: (0.0, 0.0, 0.0),
        }
    }

    /// Run the script to `QUIT` or the end of the input.
    pub fn run(&mut self, initial_file: Option<String>) {
        crate::outln!("\n ===================================================\n  FOILEY (XFOIL 6.99 compatible script mode)\n ===================================================");
        if let Some(f) = initial_file {
            self.load(&f);
        }
        loop {
            let (com, arg) = self.input.command();
            if self.input.eof && com == "QUIT" {
                break;
            }
            let (_, i) = args(&arg);
            match com.as_str() {
                "" | "Z" | "U" => {}
                "QUIT" | "Q" => break,
                "OPER" => self.oper(),
                "NACA" => {
                    let code = i.first().copied().unwrap_or_else(|| self.input.real(0.0) as i64);
                    self.xf.naca(code as i32);
                }
                "LOAD" => self.load(&arg),
                "PANE" => self.xf.pangen(true),
                "PCOP" => self.xf.abcopy(true),
                "PPAR" => self.ppar(),
                "PLOP" => self.skip_menu(),
                "SAVE" => self.save(&arg, true),
                "PSAV" => self.save(&arg, false),
                "NORM" => {
                    self.xf.lnorm = !self.xf.lnorm;
                    crate::outln!(" Loaded airfoil {} be normalized", if self.xf.lnorm { "will " } else { "won't" });
                }
                "GDES" => self.gdes(),
                "MDES" => self.mdes(),
                "QDES" => self.qdes(),
                _ => self.unknown(&com),
            }
        }
    }

    /// Read a sub-menu's lines up to its blank line, ignoring them.
    fn skip_menu(&mut self) {
        while !self.input.eof && !self.input.read_line().trim().is_empty() {}
    }

    fn load(&mut self, arg: &str) {
        let fname = if arg.trim().is_empty() { self.input.read_line() } else { arg.to_string() };
        let itype = self.xf.load(&fname);
        if itype == 0 {
            self.problems += 1;
        }
        if itype == 1 {
            self.xf.name = self.input.read_line();
        }
        if itype > 0 && self.xf.nb > 0 {
            self.xf.abcopy(true);
            let (imax, amax) = crate::geom::cang(&self.xf.x, &self.xf.y, self.xf.n);
            if amax.abs() > ANGTOL {
                crate::outln!("\n WARNING: Poor input coordinate distribution\n          Excessive panel angle{amax:7.1}  at i ={imax:4}");
            }
        }
    }

    fn unknown(&mut self, com: &str) {
        self.problems += 1;
        crate::outln!(" {com:<4} command not recognized (Foiley script mode)");
    }

    /// SAVE / PSAV: the current airfoil, with or without its name.
    fn save(&mut self, arg: &str, named: bool) {
        let fname = if arg.trim().is_empty() { self.input.read_line() } else { arg.to_string() };
        let fname = fname.trim();
        if std::path::Path::new(fname).exists() {
            crate::outln!("\n Output file exists.  Overwrite?  Y");
            if self.input.read_line().starts_with(['N', 'n']) {
                crate::outln!(" Current airfoil not saved.");
                return;
            }
        }
        let xf = &self.xf;
        // FORMAT(1X, G15.7, G15.7)
        let g = |v: f64| if v == 0.0 { "   0.000000    ".to_string() } else if (0.1..1e7).contains(&v.abs()) { format!("{:>11.*}    ", 7 - (v.abs().max(0.1).log10().floor() as i32 + 1).clamp(0, 7) as usize, v) } else { crate::fmt::e_fmt(v, 15, 7) };
        let mut t = if named { format!("{}\n", xf.name) } else { String::new() };
        let mut order: Vec<usize> = (1..=xf.n).collect();
        if xf.lclock {
            order.reverse();
        }
        for i in order {
            t.push_str(&format!(" {}{}\n", g(xf.x[i]), g(xf.y[i])));
        }
        self.write(fname, &t);
    }

    fn write(&mut self, fname: &str, text: &str) {
        if let Err(e) = std::fs::write(fname, eol(text)) {
            crate::outln!(" Bad filename '{fname}': {e}");
            self.problems += 1;
        }
    }

    /// CPWR: x and Cp of the current solution (CPDUMP).
    fn cpwr(&mut self, arg: &str) {
        let mut fname = if arg.trim().is_empty() { self.input.read_line() } else { arg.to_string() };
        if fname.trim().is_empty() {
            fname = format!("{}.cp", self.xf.prefix);
        }
        let xf = &mut self.xf;
        xf.comset();
        let beta = (1.0 - xf.minf * xf.minf).sqrt();
        let bfac = 0.5 * xf.minf * xf.minf / (1.0 + beta);
        let mut t = String::from("#      x          Cp  \n");
        for i in 1..=xf.n {
            let inc = 1.0 - (xf.gam[i] / xf.qinf).powi(2);
            t.push_str(&format!(" {}{}\n", f_fmt(xf.x[i], 11, 5), f_fmt(inc / (beta + bfac * inc), 11, 5)));
        }
        self.write(fname.trim(), &t);
    }

    /// GDES: the operations on the buffer airfoil; EXEC makes it current.
    fn gdes(&mut self) {
        use crate::gdes;
        if self.xf.nb == 0 {
            crate::outln!("\n ***  No airfoil available  ***");
            self.problems += 1;
            return;
        }
        let mut st = gdes::GdesState::default();
        gdes::begin(&self.xf, &mut st);
        loop {
            let (com, arg) = self.input.command();
            if com.is_empty() || (self.input.eof && com == "QUIT") {
                if !self.xf.lgsame {
                    crate::outln!("\n Buffer airfoil is not identical to current airfoil");
                }
                return;
            }
            let (mut r, _) = args(&arg);
            // missing arguments come from the next lines
            let mut need = |s: &mut Self, n: usize| {
                while r.len() < n {
                    r.push(s.input.real(0.0));
                }
                r.clone()
            };
            match com.as_str() {
                "FLAP" | "F" => {
                    let v = need(self, 2);
                    let (_, top, ..) = gdes::hinge(&self.xf, v[0], 1.0);
                    let (_, bot, ..) = gdes::hinge(&self.xf, v[0], 0.0);
                    let rel = if v[1] == 999.0 { self.input.real(0.5) } else { (v[1] - bot) / (top - bot) };
                    let v = need(self, 3);
                    gdes::flap(&mut self.xf, v[0], rel, v[2]);
                    crate::outln!("\n Flap hinge: x,y ={}{}", f_fmt(self.xf.xbf, 9, 5), f_fmt(self.xf.ybf, 9, 5));
                }
                "TGAP" => {
                    let v = need(self, 2);
                    gdes::te_gap(&mut self.xf, v[0], v[1]);
                }
                "LERA" => {
                    let v = need(self, 2);
                    gdes::le_radius(&mut self.xf, v[0], v[1]);
                }
                "TFAC" => {
                    let v = need(self, 2);
                    gdes::scale_thickness_camber(&mut self.xf, &mut st, v[0], v[1]);
                }
                "HIGH" => {
                    let v = need(self, 2);
                    gdes::move_high_points(&mut self.xf, &mut st, v[0], v[1]);
                }
                "DERO" => gdes::derotate(&mut self.xf),
                "EXEC" | "X" => self.xf.abcopy(true),
                _ => self.unknown(&com),
            }
        }
    }

    /// PPAR: N, P, T, R, XT, XB; a blank line repanels if anything changed
    /// (and stays in PPAR), another one returns.
    fn ppar(&mut self) {
        if self.xf.nb <= 1 {
            crate::outln!(" GETPAN: Buffer airfoil not available.");
            return;
        }
        let mut changed = false;
        loop {
            let (var, arg) = self.input.command();
            if self.input.eof {
                return;
            }
            let (r, i) = args(&arg);
            let get = |s: &mut Self, k: usize, def: f64| r.get(k).copied().unwrap_or_else(|| s.input.real(def));
            let x = &self.xf;
            let (npan, cvpar, cterat, ctrrat) = (x.npan, x.cvpar, x.cterat, x.ctrrat);
            let (xs1, xs2, xp1, xp2) = (x.xsref1, x.xsref2, x.xpref1, x.xpref2);
            match var.as_str() {
                "" if changed => {
                    self.xf.pangen(false);
                    changed = false;
                    continue;
                }
                "" => return,
                "N" => {
                    let n = i.first().copied().unwrap_or_else(|| self.input.real(npan as f64) as i64).max(0) as usize;
                    self.xf.npan = n.min(IQX - 6);
                }
                "P" => self.xf.cvpar = get(self, 0, cvpar),
                "T" => self.xf.cterat = get(self, 0, cterat),
                "R" => self.xf.ctrrat = get(self, 0, ctrrat),
                "XT" => (self.xf.xsref1, self.xf.xsref2) = (get(self, 0, xs1), get(self, 1, xs2)),
                "XB" => (self.xf.xpref1, self.xf.xpref2) = (get(self, 0, xp1), get(self, 1, xp2)),
                _ => continue,
            }
            changed = true;
        }
    }

    fn set_alpha_point(&mut self) {
        let xf = &mut self.xf;
        xf.lalfa = true;
        xf.qinf = 1.0;
        xf.specal();
        self.invalidate_if_moved();
    }

    fn invalidate_if_moved(&mut self) {
        let xf = &mut self.xf;
        if (xf.alfa - xf.awake).abs() > 1.0e-5 {
            xf.lwake = false;
        }
        if (xf.alfa - xf.avisc).abs() > 1.0e-5 || (xf.minf - xf.mvisc).abs() > 1.0e-5 {
            xf.lvconv = false;
        }
    }

    /// Store a solved point (PLRADD): in the active polar and its save file.
    fn after_point(&mut self) {
        if !(self.xf.lpacc && (self.xf.lvconv || !self.xf.lvisc)) {
            return;
        }
        #[cfg(feature = "rawdump")]
        crate::rawdump::point(&self.xf);
        let ip = self.ipact;
        if ip == 0 || ip > self.polars.len() {
            return;
        }
        let xf = &self.xf;
        let (cd, re) = if xf.lvisc { (xf.cd, xf.reinf) } else { (0.0, 0.0) };
        let mut row = [0.0f64; IPTOT + 1];
        (row[IAL], row[ICL], row[ICD], row[ICM], row[ICP], row[ICV]) = (xf.adeg, xf.cl, cd, xf.cm, xf.cdp, cd);
        (row[IMA], row[IRE], row[INC], row[IMC]) = (xf.minf, re, xf.acrit, xf.cpmn);
        let mut sd = [[0.0f64; 3]; JPTOT + 1];
        sd[JNC] = [0.0, xf.acrit, xf.ncrit(2)];
        for is in 1..=2 {
            sd[JTI][is] = if xf.lvisc { xf.tindex[is] } else { 0.0 };
            sd[JTP][is] = xf.xstrip[is];
            sd[JTN][is] = if xf.lvisc { xf.xoctr[is] } else { 0.0 };
        }
        let p = &mut self.polars[ip - 1];
        p.cpol.push(row);
        p.cpolsd.push(sd);
        if self.lpfile {
            let na = p.na() as i64;
            let t = polwrit(p, false, na, na, &IPOL, IPOL.len(), &JPOL, JPOL.len(), "XFOIL", VERSION);
            use std::io::Write;
            if let Ok(mut fh) = std::fs::OpenOptions::new().append(true).create(true).open(&p.pfname) {
                let _ = fh.write_all(eol(&t).as_bytes());
            }
        }
    }

    /// PACC: toggle polar accumulation; on, read the save-file and dump-file
    /// names (a dump file is not written by Foiley).
    fn pacc(&mut self) {
        self.xf.lpacc = !self.xf.lpacc;
        if !self.xf.lpacc {
            crate::outln!("\n Polar accumulation disabled");
            self.ipact = 0;
            return;
        }
        let xf = &self.xf;
        let mut p = Polar {
            name: field(&xf.name, 48),
            retyp: xf.retyp,
            matyp: xf.matyp,
            reyn: if xf.lvisc { xf.reinf1 } else { 0.0 },
            mach: xf.minf1,
            acrit: xf.acrit,
            acrit_bot: xf.acrit_bot,
            ..Default::default()
        };
        p.xstrip = [0.0, xf.xstrip[1], xf.xstrip[2]];
        // not cut to XFoil's 64 characters: that would be another file
        let fname = self.input.read_line().trim().to_string();
        let dump = self.input.read_line().trim().to_string();
        let none = |f: &str| "NONEnone".contains(&f.chars().take(4).collect::<String>());
        if !dump.is_empty() && !none(&dump) {
            crate::outln!(" Polar dump files are not written by Foiley");
        }
        self.lpfile = false;
        if !fname.is_empty() && !none(&fname) {
            p.pfname = fname;
            if std::path::Path::new(&p.pfname).exists() {
                // XFoil PLRINI: only points of the same polar are appended
                let text = String::from_utf8_lossy(&std::fs::read(&p.pfname).unwrap_or_default()).into_owned();
                let differs = polar_differences(&p, &crate::polar::FoilPolar::read_xfoil_text(&text, ""));
                self.lpfile = differs.is_empty();
                if self.lpfile {
                    crate::outln!(" Polar save file exists: appending points");
                } else {
                    crate::outln!(" Polar save file holds a different polar ({}): points will not be written to it", differs.join(", "));
                    self.problems += 1;
                }
            } else {
                let t = polwrit(&p, true, 0, -1, &IPOL, IPOL.len(), &JPOL, JPOL.len(), "XFOIL", VERSION);
                self.lpfile = std::fs::write(&p.pfname, eol(&t)).is_ok();
                if !self.lpfile {
                    crate::outln!(" New polar save file OPEN error");
                    self.problems += 1;
                }
            }
        }
        self.polars.push(p);
        self.ipact = self.polars.len();
        crate::outln!("\n Polar accumulation enabled");
    }

    fn oper(&mut self) {
        if self.xf.n == 0 {
            crate::outln!("\n ***  No airfoil available  ***");
            return;
        }
        loop {
            let (com, arg) = self.input.command();
            if com.is_empty() || (self.input.eof && com == "QUIT") {
                return;
            }
            let (r, i) = args(&arg);
            let locked = self.xf.lpacc;
            match com.as_str() {
                "VISC" | "V" | "MACH" | "M" | "TYPE" | "T" if locked => crate::outln!("{LOCKED}"),
                "RE" | "R" if locked && self.xf.lvisc => crate::outln!("{LOCKED}"),
                "VISC" | "V" => {
                    self.xf.lvisc = !self.xf.lvisc;
                    if self.xf.lvisc {
                        if let Some(&re) = r.first() {
                            self.xf.reinf1 = re;
                        } else if self.xf.reinf1 == 0.0 {
                            self.xf.reinf1 = self.input.real(0.0);
                        }
                    }
                    self.xf.lvconv = false;
                }
                "RE" | "R" => {
                    self.xf.reinf1 = r.first().copied().unwrap_or_else(|| self.input.real(self.xf.reinf1));
                    self.xf.mrcl(1.0, &mut 0.0);
                    self.xf.lvconv = false;
                }
                "MACH" | "M" => {
                    let m = r.first().copied().unwrap_or_else(|| self.input.real(self.xf.minf1));
                    if m >= 1.0 {
                        crate::outln!(" Supersonic freestream not allowed");
                        continue;
                    }
                    self.mach(m);
                }
                "TYPE" | "T" => {
                    (self.xf.matyp, self.xf.retyp) = match i.first().copied().unwrap_or_else(|| self.input.real(1.0) as i64) {
                        2 => (2, 2),
                        3 => (1, 3),
                        _ => (1, 1),
                    };
                    self.xf.mrcl(1.0, &mut 0.0);
                    self.xf.comset();
                    self.xf.lvconv = false;
                }
                "ITER" => self.xf.itmax = i.first().copied().unwrap_or_else(|| self.input.real(self.xf.itmax as f64) as i64).max(1) as usize,
                "INIT" => {
                    self.xf.lblini = !self.xf.lblini;
                    if !self.xf.lblini {
                        self.xf.lipan = false;
                    }
                }
                "ALFA" | "A" => {
                    let adeg = r.first().copied().unwrap_or_else(|| self.input.real(self.xf.alfa / DTOR));
                    self.xf.adeg = adeg;
                    self.xf.alfa = DTOR * adeg;
                    self.set_alpha_point();
                    self.solve_point(false);
                }
                "CLI" | "CL" | "C" => {
                    self.xf.clspec = r.first().copied().unwrap_or_else(|| self.input.real(self.xf.clspec));
                    self.xf.lalfa = com == "CLI";
                    self.xf.alfa = 0.0;
                    self.xf.qinf = 1.0;
                    self.xf.speccl();
                    self.xf.adeg = self.xf.alfa / DTOR;
                    self.invalidate_if_moved();
                    self.solve_point(true);
                }
                "ASEQ" | "AS" | "CSEQ" | "CS" => self.aseq(com.starts_with('A'), &r),
                "PACC" | "P" => self.pacc(),
                "VPAR" => self.vpar(),
                "CPWR" => self.cpwr(&arg),
                "CPMN" => {
                    let xf = &self.xf;
                    crate::outln!("  Minimum Inviscid Cp ={}   at x ={}", f_fmt(xf.cpmni, 8, 4), f_fmt(xf.xcpmni, 8, 4));
                    if xf.lvisc {
                        crate::outln!("  Minimum Viscous  Cp ={}   at x ={}", f_fmt(xf.cpmnv, 8, 4), f_fmt(xf.xcpmnv, 8, 4));
                    }
                }
                "DUMP" => {
                    let f = if arg.trim().is_empty() { self.input.read_line() } else { arg.clone() };
                    bldump(&mut self.xf, f.trim());
                }
                _ => self.unknown(&com),
            }
        }
    }

    fn mach(&mut self, m: f64) {
        let xf = &mut self.xf;
        xf.minf1 = m;
        xf.mrcl(1.0, &mut 0.0);
        xf.comset();
        let n = xf.n;
        crate::xfoil::cpcalc(n, &xf.qinv.clone(), xf.qinf, xf.minf, &mut xf.cpi);
        if xf.lvisc {
            crate::xfoil::cpcalc(n + xf.nw, &xf.qvis.clone(), xf.qinf, xf.minf, &mut xf.cpv);
        }
        xf.clcalc();
        xf.cdcalc();
        xf.lvconv = false;
    }

    /// One point (ALFA, CL) after its inviscid solution; a CL point's
    /// angle comes from the solution.
    fn solve_point(&mut self, cl_point: bool) {
        if self.xf.lvisc {
            let it = self.xf.itmax;
            self.xf.viscal(it);
            if cl_point {
                self.xf.adeg = self.xf.alfa / DTOR;
            }
        }
        self.xf.fcpmin();
        self.after_point();
    }

    /// ASEQ a1 a2 da / CSEQ c1 c2 dc (missing values are read from the next lines).
    fn aseq(&mut self, lalfa: bool, r: &[f64]) {
        self.xf.lalfa = lalfa;
        let prev = if lalfa { self.aa } else { self.clseq };
        let mut v = [prev.0, prev.1, prev.2];
        for (k, x) in v.iter_mut().enumerate() {
            *x = r.get(k).copied().unwrap_or_else(|| self.input.real(*x));
        }
        let (a1, a2) = (v[0], v[1]);
        let d = if a2 < a1 { -v[2].abs() } else { v[2].abs() };
        let npoint = if lalfa {
            self.aa = (a1, a2, d);
            let (aa1, aa2, daa) = (a1 * DTOR, a2 * DTOR, d * DTOR);
            if daa != 0.0 { ((aa2 - aa1) / daa + 0.5) as i64 + 1 } else { 1 }
        } else {
            self.clseq = (a1, a2, d);
            if d != 0.0 { ((a2 - a1) / d + 0.5) as i64 + 1 } else { 1 }
        };
        self.sequence(lalfa, npoint.max(0) as usize);
    }

    fn sequence(&mut self, lalfa: bool, npoint: usize) {
        let specs: Vec<f64> = if lalfa {
            let (aa1, daa) = (self.aa.0 * DTOR, self.aa.2 * DTOR);
            (0..npoint).map(|i| aa1 + daa * i as f64).collect()
        } else {
            (0..npoint).map(|i| self.clseq.0 + self.clseq.2 * i as f64).collect()
        };
        let itmaxs = self.xf.itmax + 5;
        let jobs = crate::sweep::default_jobs();
        // parallel chunks report per-point coefficients only; flap hinge
        // moments need the full per-point state, so those run sequentially
        let parallel = jobs > 1 && self.xf.lvisc && !self.xf.lflap && npoint >= 8;
        let mut xf = std::mem::take(&mut self.xf);
        if parallel {
            let pts = crate::sweep::run_parallel(&mut xf, lalfa, &specs, itmaxs, jobs, |_, _| {});
            self.xf = xf;
            let keep_tindex = self.xf.tindex;
            // the replayed points carry coefficients, not their BL arrays
            #[cfg(feature = "rawdump")]
            crate::rawdump::set_bl_live(false);
            let keep = {
                let x = &self.xf;
                (x.adeg, x.alfa, x.cl, x.cd, x.cdp, x.cm, x.minf, x.reinf, x.xoctr, x.cpmn, x.lvconv)
            };
            for p in &pts {
                let q = &p.point;
                let x = &mut self.xf;
                (x.adeg, x.alfa, x.cl, x.cd, x.cdp, x.cm, x.minf) = (q.alpha, q.alpha * DTOR, q.cl, q.cd, q.cdp, q.cm, q.mach);
                if q.re > 0.0 {
                    x.reinf = q.re;
                }
                (x.xoctr[1], x.xoctr[2], x.tindex[1], x.tindex[2], x.cpmn, x.lvconv) = (q.xtr_top, q.xtr_bot, q.itr_top, q.itr_bot, q.cpmin, p.converged);
                crate::outln!("\n       a ={:7.3}      CL ={:8.4}\n      Cm ={:8.4}     CD ={:9.5}   =>   CDp ={:9.5}", q.alpha, q.cl, q.cm, q.cd, q.cdp);
                self.after_point();
            }
            #[cfg(feature = "rawdump")]
            crate::rawdump::set_bl_live(true);
            let x = &mut self.xf;
            x.tindex = keep_tindex;
            (x.adeg, x.alfa, x.cl, x.cd, x.cdp, x.cm, x.minf, x.reinf, x.xoctr, x.cpmn, x.lvconv) = keep;
        } else {
            // exact XFoil semantics; the live per-point state is swapped in
            // for PLRADD
            crate::sweep::run_sequential(&mut xf, lalfa, &specs, itmaxs, |st, _p| {
                std::mem::swap(&mut self.xf, st);
                self.after_point();
                std::mem::swap(&mut self.xf, st);
            });
            self.xf = xf;
        }
    }

    fn vpar(&mut self) {
        loop {
            let (com, arg) = self.input.command();
            if com.is_empty() || (self.input.eof && com == "QUIT") {
                return;
            }
            let (r, _) = args(&arg);
            let locked = self.xf.lpacc && self.xf.lvisc;
            if locked && matches!(com.as_str(), "XTR" | "X" | "N" | "NT" | "NB" | "LAG" | "GB" | "CTR" | "REST") {
                crate::outln!("{LOCKED}");
                continue;
            }
            let get = |s: &mut Self, k: usize, def: f64| r.get(k).copied().unwrap_or_else(|| s.input.real(def));
            match com.as_str() {
                "SHOW" | "?" => {}
                "XTR" | "X" => {
                    self.xf.xstrip[1] = get(self, 0, self.xf.xstrip[1]);
                    self.xf.xstrip[2] = get(self, 1, self.xf.xstrip[2]);
                    self.xf.lvconv = false;
                }
                "N" => {
                    self.xf.acrit = get(self, 0, self.xf.acrit);
                    self.xf.acrit_bot = None;
                    self.xf.lvconv = false;
                }
                "NT" => {
                    // the top value only: a bottom value that followed the top keeps it
                    self.xf.acrit_bot = Some(self.xf.ncrit(2));
                    self.xf.acrit = get(self, 0, self.xf.acrit);
                    self.xf.lvconv = false;
                }
                "NB" => {
                    self.xf.acrit_bot = Some(get(self, 0, self.xf.ncrit(2)));
                    self.xf.lvconv = false;
                }
                "WAKE" | "W" => {
                    let length = get(self, 0, self.xf.waklen);
                    self.xf.set_wake_length(length);
                }
                "VACC" | "V" => self.xf.vaccel = get(self, 0, self.xf.vaccel),
                "INIT" => {
                    self.xf.lblini = !self.xf.lblini;
                    if !self.xf.lblini {
                        self.xf.lipan = false;
                    }
                }
                "LAG" => {
                    let p = self.xf.bl.par;
                    let (a, b) = (get(self, 0, p.sccon), get(self, 1, p.duxcon));
                    // two-argument scripts keep the dissipation factor
                    let d = if r.len() >= 2 { r.get(2).copied().unwrap_or(p.dlcon) } else { self.input.real(p.dlcon) };
                    let p = &mut self.xf.bl.par;
                    (p.sccon, p.duxcon, p.dlcon) = (a, b, d);
                }
                "GB" => {
                    let p = self.xf.bl.par;
                    let (a, b) = (get(self, 0, p.gacon), get(self, 1, p.gbcon));
                    let p = &mut self.xf.bl.par;
                    (p.gacon, p.gbcon) = (a, b);
                    p.ctcon = 0.5 / (p.gacon * p.gacon * p.gbcon);
                }
                "CTR" => {
                    let p = self.xf.bl.par;
                    let (a, b) = (get(self, 0, p.ctrcon), get(self, 1, p.ctrcex));
                    (self.xf.bl.par.ctrcon, self.xf.bl.par.ctrcex) = (a, b);
                }
                "CFAC" => self.xf.bl.par.cffac = get(self, 0, self.xf.bl.par.cffac),
                "REST" => self.xf.bl.par = crate::blsys::BlPar::default(),
                _ => self.unknown(&com),
            }
        }
    }

    /// MDES (full inverse): EXEC, FILT, QSET, INIT; a blank line returns.
    fn mdes(&mut self) {
        if self.xf.n == 0 {
            crate::outln!("\n ***  No airfoil available  ***");
            return;
        }
        mdes::enter(&mut self.xf, &mut self.qdes_state, &mut self.mdes_state);
        loop {
            let (com, _) = self.input.command();
            if com.is_empty() || self.input.eof {
                self.qdes_state.lqsym = false;
                return;
            }
            let (xf, q, m) = (&mut self.xf, &mut self.qdes_state, &mut self.mdes_state);
            match com.as_str() {
                "EXEC" | "X" => mdes::exec(xf, m),
                "FILT" | "F" => mdes::filt(xf, q, m, 0.2),
                "QSET" => mdes::qset(xf, q, m),
                "INIT" => {
                    (xf.lqspec, xf.lscini) = (false, false);
                    mdes::enter(xf, q, m);
                }
                _ => self.unknown(&com),
            }
        }
    }

    /// QDES (mixed inverse): MARK i1 i2, EXEC [n], QSET, SMOO, REST; a blank line returns.
    fn qdes(&mut self) {
        if self.xf.n == 0 {
            crate::outln!("\n ***  No airfoil available  ***");
            return;
        }
        qdes::enter(&mut self.xf, &mut self.qdes_state);
        loop {
            let (com, arg) = self.input.command();
            if com.is_empty() || self.input.eof {
                self.qdes_state.lqsym = false;
                return;
            }
            let (_, iv) = args(&arg);
            match com.as_str() {
                "MARK" => qdes::iqsget(&mut self.qdes_state, &iv),
                "QSET" => self.qdes_state.gamqsp(1),
                "SMOO" => qdes::smooth(&self.xf, &mut self.qdes_state),
                "REST" => qdes::restore(&mut self.xf),
                "EXEC" | "X" => {
                    let n = iv.first().copied().unwrap_or_else(|| self.input.real(self.qdes_state.niterq as f64) as i64);
                    if let Err(e) = qdes::exec(&mut self.xf, &mut self.qdes_state, n) {
                        self.problems += 1;
                        crate::outln!(" ***  {e}  ***");
                    }
                }
                _ => self.unknown(&com),
            }
        }
    }
}

/// BLDUMP (OPER DUMP): surface and wake boundary-layer quantities,
/// XFoil 6.99 layout (FORMAT 8500).
pub fn bldump(xf: &mut XFoil, fname: &str) {
    let mut out = String::from("#    s        x        y     Ue/Vinf    Dstar     Theta      Cf       H       H*        P         m          K          tau         Di\n");
    xf.comset();
    let gamm1 = xf.gamm1;
    let hstinv = gamm1 * (xf.minf / xf.qinf).powi(2) / (1.0 + 0.5 * gamm1 * xf.minf * xf.minf);
    let (n, tklam, qinf) = (xf.n, xf.tklam, xf.qinf);
    let line = |v: [f64; 8], extra: Option<[f64; 4]>| -> String {
        let mut l = format!(" {}{}{}{}{}{}{}{}", f_fmt(v[0], 9, 5), f_fmt(v[1], 9, 5), f_fmt(v[2], 9, 5), f_fmt(v[3], 9, 5), f_fmt(v[4], 10, 6), f_fmt(v[5], 10, 6), f_fmt(v[6], 10, 6), f_fmt(v[7], 10, 4));
        if let Some([hs, p, m, k]) = extra {
            l += &format!("{}{}{}{}", f_fmt(hs, 10, 4), f_fmt(p, 9, 5), f_fmt(m, 9, 5), f_fmt(k, 9, 5));
        }
        l + "\n"
    };
    let hk = |ue: f64, h: f64| {
        let amsq = ue * ue * hstinv / (gamm1 * (1.0 - 0.5 * ue * ue * hstinv));
        crate::blsys::hkin(h, amsq).0
    };
    let ue_of = |g: f64| g * (1.0 - tklam) / (1.0 - tklam * g * g);
    for i in 1..=n {
        let is = if xf.gam[i] < 0.0 { 2 } else { 1 };
        let (ds, th, ts, cf, h, hs) = if xf.lipan && xf.lvisc {
            let ibl = if is == 1 { xf.iblte[is] + 1 - i } else { xf.iblte[is] + i - n };
            let (ds, th, ts) = (xf.dstr[is][ibl], xf.thet[is][ibl], xf.tstr[is][ibl]);
            let (h, hs) = if th == 0.0 { (1.0, 1.0) } else { (ds / th, ts / th) };
            (ds, th, ts, xf.tau[is][ibl] / (0.5 * qinf * qinf), h, hs)
        } else {
            (0.0, 0.0, 0.0, 0.0, 1.0, 2.0)
        };
        let ue = ue_of(xf.gam[i] / qinf);
        out += &line([xf.s[i], xf.x[i], xf.y[i], ue, ds, th, cf, hk(ue, h)], Some([hs, th * ue * ue, ds * ue, ts * ue.powi(3)]));
    }
    if xf.lwake {
        for i in n + 1..=n + xf.nw {
            let ibl = xf.iblte[2] + i - n;
            let (ds, th) = (xf.dstr[2][ibl], xf.thet[2][ibl]);
            let ue = ue_of(xf.uedg[2][ibl] / qinf);
            out += &line([xf.s[i], xf.x[i], xf.y[i], ue, ds, th, 0.0, hk(ue, ds / th)], None);
        }
    }
    if std::fs::write(fname, eol(&out)).is_err() {
        crate::outln!(" Bad filename: {fname}");
    }
}
