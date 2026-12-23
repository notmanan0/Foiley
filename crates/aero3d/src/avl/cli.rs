//! Interactive & scriptable AVL 3.52 menu interpreter (`foiley avl`).
//! Supports piped AVL scripts and interactive sessions:
//! Top menu: `LOAD`, `MASS`, `CASE`, `MSET`, `OPER`, `MODE`, `TIME`, `QUIT`.
//! OPER menu: `A`, `B`, `R`, `P`, `Y`, `D1..Dn`, `M`, `X`, `FT`, `FN`, `FS`, `FE`, `FB`, `ST`, `SB`, `HM`, `VM`, `+`, `-`,
//! and the number of a run case to select it.
//! MODE menu: `N`, `S`, `EIG`, `SYS`, or the number of a run case.

use crate::avl::dynamics::{build_dynamics, simulate_12state, AvlDynamics};
use crate::avl::lattice::AvlLattice;
use crate::avl::model::*;
use crate::avl::oper::{compute_derivatives, solve_run_case, AvlDerivatives};
use crate::avl::output::*;
use crate::avl::parse::{parse_avl, parse_mass, parse_run_from};
use crate::avl::solver::{AvlSolution, AvlState, AvlSystem};
use foiley_core::Progress;
use std::io::{BufRead, Write};
use std::path::{Path, PathBuf};

#[derive(Clone, Copy, PartialEq, Eq)]
enum Menu {
    Top,
    Oper,
    /// `M` in OPER: parameters of the run case, one per line
    Params,
    Mode,
    Time,
}

/// Live AVL 3.52 interactive/script session.
pub struct AvlSession {
    pub aircraft: Option<AvlAircraft>,
    pub mass: Option<MassModel>,
    pub cases: Vec<RunCase>,
    pub cur_case: usize,
    pub system: Option<AvlSystem>,
    pub last_state: Option<AvlState>,
    pub last_sol: Option<AvlSolution>,
    pub last_derivs: Option<AvlDerivatives>,
    pub last_dyn: Option<AvlDynamics>,
    pub base_dir: Option<PathBuf>,
    /// What the files loaded so far contain that was not used
    pub notes: Vec<String>,
    menu: Menu,
}

impl Default for AvlSession {
    fn default() -> Self {
        Self {
            aircraft: None,
            mass: None,
            cases: vec![RunCase::default()],
            cur_case: 0,
            system: None,
            last_state: None,
            last_sol: None,
            last_derivs: None,
            last_dyn: None,
            base_dir: None,
            notes: Vec::new(),
            menu: Menu::Top,
        }
    }
}

impl AvlSession {
    pub fn load_avl_file(&mut self, path: &Path) -> Result<(), String> {
        let text = std::fs::read_to_string(path).map_err(|e| format!("{}: {e}", path.display()))?;
        let dir = path.parent();
        self.set_aircraft(parse_avl(&text, dir)?);
        self.base_dir = dir.map(Path::to_path_buf);
        Ok(())
    }

    /// Analyse `ac` from now on; the run cases take its Mach number, profile
    /// drag and moment reference.
    pub fn set_aircraft(&mut self, ac: AvlAircraft) {
        for c in &mut self.cases {
            c.mach = ac.mach;
            c.cdp = ac.cdp;
            c.cog = ac.ref_xyz;
        }
        self.notes.extend(ac.warnings.iter().cloned());
        self.aircraft = Some(ac);
        self.system = None;
        self.forget_results();
    }

    fn forget_results(&mut self) {
        self.last_state = None;
        self.last_sol = None;
        self.last_derivs = None;
        self.last_dyn = None;
    }

    pub fn load_mass_file(&mut self, path: &Path) -> Result<(), String> {
        let text = std::fs::read_to_string(path).map_err(|e| format!("{}: {e}", path.display()))?;
        let m = parse_mass(&text)?;
        self.notes.extend(m.warnings.iter().map(|w| format!("{}: {w}", path.display())));
        self.mass = Some(m);
        self.apply_mass_to_cases();
        Ok(())
    }

    pub fn load_run_file(&mut self, path: &Path) -> Result<(), String> {
        let text = std::fs::read_to_string(path).map_err(|e| format!("{}: {e}", path.display()))?;
        // a case starts from the geometry file's header and the mass file
        let mut base = [RunCase::default()];
        if let Some(ac) = &self.aircraft {
            (base[0].mach, base[0].cdp, base[0].cog) = (ac.mach, ac.cdp, ac.ref_xyz);
        }
        self.apply_mass(&mut base);
        let (cases, warnings) = parse_run_from(&text, &base[0]);
        if cases.is_empty() {
            return Err(format!("{}: no run cases", path.display()));
        }
        self.notes.extend(warnings.iter().map(|w| format!("{}: {w}", path.display())));
        self.cases = cases;
        self.cur_case = 0;
        self.forget_results();
        Ok(())
    }

    pub fn apply_mass_to_cases(&mut self) {
        let mut cases = std::mem::take(&mut self.cases);
        self.apply_mass(&mut cases);
        self.cases = cases;
        self.forget_results();
    }

    /// Mass properties of the `.mass` file; the centre of gravity goes into
    /// the length unit of the geometry.
    fn apply_mass(&self, cases: &mut [RunCase]) {
        let Some(m) = &self.mass else { return };
        let l = m.lumped();
        for c in cases {
            c.lunit = if m.lunit > 0.0 { m.lunit } else { 1.0 };
            c.mass = l.mass;
            c.cog = l.cog / c.lunit;
            c.gravity = m.gravity;
            c.density = m.density;
            c.inertia = Some(l);
        }
    }

    /// Work with run case `n` (from 1) from now on.
    pub fn select_case(&mut self, n: usize) -> Result<(), String> {
        if n == 0 || n > self.cases.len() {
            return Err(format!("run case {n} does not exist; there are {}", self.cases.len()));
        }
        if self.cur_case != n - 1 {
            self.cur_case = n - 1;
            self.forget_results();
        }
        Ok(())
    }

    fn ensure_system(&mut self) -> Result<(), String> {
        let ac = self.aircraft.as_ref().ok_or("No aircraft loaded (use LOAD <file.avl>)")?;
        let case = &self.cases[self.cur_case];
        let stale = self.system.as_ref().is_none_or(|s| (s.lat.mach - case.mach).abs() > 1e-9 || (s.lat.ref_xyz - case.cog).norm() > 1e-12);
        if stale {
            let mut lat = AvlLattice::build(ac, Some(case.mach))?;
            // moments and rates are about the case's centre of gravity
            lat.ref_xyz = case.cog;
            self.system = Some(AvlSystem::build(lat, &Progress::none())?);
        }
        if let Some(sys) = &mut self.system {
            sys.lat.cdp = case.cdp;
        }
        Ok(())
    }

    /// Solve the current run case.
    pub fn execute_current(&mut self) -> Result<(), String> {
        self.ensure_system()?;
        let sys = self.system.as_ref().unwrap();
        let case = &self.cases[self.cur_case];
        let (st, sol) = solve_run_case(sys, case)?;
        self.last_state = Some(st);
        self.last_sol = Some(sol);
        self.last_derivs = None;
        self.last_dyn = None;
        Ok(())
    }

    /// Derivatives of the current run case, in `last_derivs`.
    pub fn ensure_derivs(&mut self) -> Result<(), String> {
        if self.last_sol.is_none() {
            self.execute_current()?;
        }
        if self.last_derivs.is_none() {
            let sys = self.system.as_ref().unwrap();
            let st = self.last_state.as_ref().unwrap();
            self.last_derivs = Some(compute_derivatives(sys, st));
        }
        Ok(())
    }

    /// Flight dynamics of the current run case, in `last_dyn`; needs its mass
    /// and moments of inertia.
    pub fn ensure_dynamics(&mut self) -> Result<(), String> {
        if self.last_state.is_none() {
            self.execute_current()?;
        }
        if self.last_dyn.is_none() {
            let sys = self.system.as_ref().unwrap();
            let case = &self.cases[self.cur_case];
            let mass = case
                .inertia
                .or_else(|| self.mass.as_ref().map(|m| m.lumped()))
                .ok_or("MODE needs moments of inertia: load a .mass file, or a .run file with Ixx, Iyy and Izz")?;
            self.last_dyn = Some(build_dynamics(sys, case, mass, self.last_state.as_ref().unwrap())?);
        }
        Ok(())
    }

    /// Run a complete AVL script from `reader`, writing outputs to `writer`.
    pub fn run_stream<R: BufRead, W: Write>(&mut self, reader: R, mut out: W) -> Result<(), String> {
        let _ = writeln!(out, " ===================================================");
        let _ = writeln!(out, "  FOILEY AVL (AVL 3.52 compatible, Rust multithreaded)");
        let _ = writeln!(out, " ===================================================");
        let mut lines = reader.lines();
        // the last output, when no file was named for it
        let mut shown: Option<(String, String)> = None;
        loop {
            for note in self.notes.drain(..) {
                let _ = writeln!(out, " ** {note}");
            }
            let Some(Ok(raw)) = lines.next() else { break };
            let line = raw.trim();
            if line.is_empty() {
                self.menu = if self.menu == Menu::Params { Menu::Oper } else { Menu::Top };
                continue;
            }
            let mut parts = line.split_whitespace();
            let cmd = parts.next().unwrap_or("").to_ascii_uppercase();
            let rest: Vec<&str> = parts.collect();
            let next_arg = |rest: &[&str], lines: &mut std::io::Lines<R>| -> Option<String> {
                // the rest of the line: a file name may contain spaces
                if rest.is_empty() { lines.next().and_then(Result::ok).map(|s| s.trim().to_string()) } else { Some(rest.join(" ")) }
            };
            let save = |out: &mut W, fname: &str, label: &str, txt: &str| -> Result<(), String> {
                std::fs::write(fname, txt).map_err(|e| format!("{fname}: {e}"))?;
                let _ = writeln!(out, " Wrote {label} to {fname}");
                Ok(())
            };
            // AVL asks for the file on the next line when the command names none
            if let Some((label, txt)) = shown.take() {
                if cmd.contains(['.', '/', '\\']) && cmd.parse::<f64>().is_err() {
                    save(&mut out, line, &label, &txt)?;
                    continue;
                }
            }
            let mut emit = |out: &mut W, rest: &[&str], label: &str, txt: String| -> Result<(), String> {
                if !rest.is_empty() {
                    return save(out, &rest.join(" "), label, &txt);
                }
                let _ = write!(out, "{txt}");
                shown = Some((label.to_string(), txt));
                Ok(())
            };
            // a number selects a run case; at the top it answers a prompt of AVL's
            if self.menu != Menu::Top {
                if let Ok(n) = cmd.parse::<usize>() {
                    let said = match self.select_case(n) {
                        Ok(()) => format!("Run case {n}: {}", self.cases[self.cur_case].name),
                        Err(e) => e,
                    };
                    let _ = writeln!(out, " {said}");
                    continue;
                }
            }

            match self.menu {
                Menu::Top => match cmd.as_str() {
                    "QUIT" | "Q" => break,
                    "LOAD" => if let Some(f) = next_arg(&rest, &mut lines) {
                        self.load_avl_file(Path::new(&f))?;
                        let _ = writeln!(out, " Loaded aircraft '{}'", self.aircraft.as_ref().unwrap().name);
                    },
                    "MASS" => if let Some(f) = next_arg(&rest, &mut lines) {
                        self.load_mass_file(Path::new(&f))?;
                        let _ = writeln!(out, " Loaded mass model ({} items)", self.mass.as_ref().unwrap().items.len());
                    },
                    "CASE" => if let Some(f) = next_arg(&rest, &mut lines) {
                        self.load_run_file(Path::new(&f))?;
                        let _ = writeln!(out, " Loaded {} run case(s)", self.cases.len());
                    },
                    "MSET" => {
                        self.apply_mass_to_cases();
                        let _ = writeln!(out, " Applied mass properties to all run cases.");
                    }
                    "OPER" => self.menu = Menu::Oper,
                    "MODE" => self.menu = Menu::Mode,
                    "TIME" => self.menu = Menu::Time,
                    _ => unknown(&mut out, &cmd),
                },
                Menu::Oper => match cmd.as_str() {
                    "Q" | "QUIT" => self.menu = Menu::Top,
                    "X" => {
                        self.execute_current()?;
                        let _ = write!(out, "{}", format_ft(self.system.as_ref().unwrap(), self.last_sol.as_ref().unwrap()));
                    }
                    "FT" | "FN" | "FS" | "FE" | "FB" | "ST" | "SB" | "HM" | "VM" => {
                        if matches!(cmd.as_str(), "ST" | "SB") {
                            self.ensure_derivs()?;
                        } else if self.last_sol.is_none() {
                            self.execute_current()?;
                        }
                        let txt = match cmd.as_str() {
                            "FT" => format_ft(self.system.as_ref().unwrap(), self.last_sol.as_ref().unwrap()),
                            "FN" => format_fn(self.last_sol.as_ref().unwrap()),
                            "FS" => format_fs(self.last_sol.as_ref().unwrap()),
                            "FE" => format_fe(self.last_sol.as_ref().unwrap()),
                            "FB" => format_fb(self.last_sol.as_ref().unwrap()),
                            "ST" => format_st(self.last_derivs.as_ref().unwrap()),
                            "SB" => format_sb(self.last_derivs.as_ref().unwrap()),
                            "HM" => format_hm(self.last_sol.as_ref().unwrap()),
                            "VM" => format_vm(self.last_sol.as_ref().unwrap()),
                            _ => String::new(),
                        };
                        emit(&mut out, &rest, &cmd, txt)?;
                    }
                    "M" if rest.is_empty() => self.menu = Menu::Params,
                    "M" => self.set_parameter(&rest, &mut out),
                    "+" => {
                        let c = self.cases[self.cur_case].clone();
                        self.cases.push(c);
                        self.cur_case = self.cases.len() - 1;
                        self.forget_results();
                    }
                    "-" if self.cases.len() > 1 => {
                        self.cases.remove(self.cur_case);
                        self.cur_case = self.cur_case.min(self.cases.len() - 1);
                        self.forget_results();
                    }
                    "-" => {
                        let _ = writeln!(out, " The only run case cannot be deleted.");
                    }
                    other if constraint_variable(other).is_some() => {
                        let variable = constraint_variable(other).unwrap();
                        let words = next_arg(&rest, &mut lines).unwrap_or_default();
                        if let Err(e) = self.set_constraint(variable, &words) {
                            let _ = writeln!(out, " {line}: {e}");
                        }
                    }
                    _ => unknown(&mut out, &cmd),
                },
                Menu::Params => self.set_parameter(&line.split_whitespace().collect::<Vec<_>>(), &mut out),
                Menu::Mode => match cmd.as_str() {
                    "Q" | "QUIT" => self.menu = Menu::Top,
                    "N" | "EIG" => {
                        self.ensure_dynamics()?;
                        emit(&mut out, &rest, &cmd, format_eig(self.last_dyn.as_ref().unwrap()))?;
                    }
                    "S" | "SYS" => {
                        self.ensure_dynamics()?;
                        emit(&mut out, &rest, &cmd, format_sys(self.last_dyn.as_ref().unwrap()))?;
                    }
                    _ => unknown(&mut out, &cmd),
                },
                Menu::Time => match cmd.as_str() {
                    "Q" | "QUIT" => self.menu = Menu::Top,
                    "X" | "RUN" => {
                        self.ensure_dynamics()?;
                        let t_end = rest.first().and_then(|s| s.parse().ok()).unwrap_or(5.0);
                        let dt = rest.get(1).and_then(|s| s.parse().ok()).unwrap_or(0.02);
                        let mut x0 = [0.0; 12];
                        x0[3] = 0.05; // 0.05 rad pitch perturbation
                        let hist = simulate_12state(self.last_dyn.as_ref().unwrap(), x0, t_end, dt, |_, u| u.fill(0.0));
                        let _ = writeln!(out, " TIME simulation: {} steps, t_end = {:.2} s", hist.len(), t_end);
                        if let Some((t, x)) = hist.last() {
                            let _ = writeln!(out, "   final t={t:.2}s: u={:.4} w={:.4} q={:.4} theta={:.4} phi={:.4}", x[0], x[1], x[2], x[3], x[7]);
                        }
                    }
                    _ => unknown(&mut out, &cmd),
                },
            }
        }
        Ok(())
    }

    /// `constraint value` for a variable of OPER.
    fn set_constraint(&mut self, variable: Variable, words: &str) -> Result<(), String> {
        let mut words = words.split_whitespace();
        let code = words.next().unwrap_or("").to_ascii_uppercase();
        let value = words.next().and_then(|w| w.parse::<f64>().ok()).ok_or("a constraint and its value are needed")?;
        let (var, own) = match variable {
            Variable::Flow(v) => (v, 0),
            Variable::Control(n) => {
                self.ensure_system()?;
                let names = &self.system.as_ref().unwrap().lat.control_names;
                let name = names.get(n.wrapping_sub(1)).ok_or_else(|| format!("there is no control {n}; the aircraft has {}", names.len()))?;
                (TrimVar::Control(name.clone()), n)
            }
        };
        let con = match constraint_variable(&code) {
            Some(Variable::Control(n)) if own > 0 && n == own => TrimConstraint::ControlDeg(value),
            Some(Variable::Control(_)) => return Err("a control can only be given its own deflection".into()),
            // the D of AVL's older versions stands for the control itself
            _ if code == "D" && own > 0 => TrimConstraint::ControlDeg(value),
            _ => parse_constraint_code(&code, value).ok_or_else(|| format!("unknown constraint {code}"))?,
        };
        let case = &mut self.cases[self.cur_case];
        case.constraints.retain(|(v, _)| v != &var);
        case.constraints.push((var, con));
        self.forget_results();
        Ok(())
    }

    /// `name value` of OPER's `M` menu.  A name typed twice (`VV`) sets every
    /// run case.
    fn set_parameter(&mut self, words: &[&str], out: &mut impl Write) {
        let mut set = || -> Result<(), String> {
            let [name, value, ..] = words else { return Err("a name and a value are needed".into()) };
            let value: f64 = value.parse().map_err(|_| format!("{value} is not a number"))?;
            let name = name.to_ascii_uppercase();
            let half = name.len() / 2;
            let every = name.is_ascii() && name.len() == 2 * half && name[..half] == name[half..];
            let (name, cases) = if every { (&name[..half], &mut self.cases[..]) } else { (&name[..], std::slice::from_mut(&mut self.cases[self.cur_case])) };
            cases.iter_mut().try_for_each(|c| set_case_parameter(c, name, value))
        };
        match set() {
            Ok(()) => self.forget_results(),
            Err(e) => {
                let _ = writeln!(out, " {}: {e}", words.join(" "));
            }
        }
    }
}

/// A variable of OPER: alpha, beta and the rates, or control `n` (from 1).
enum Variable {
    Flow(TrimVar),
    Control(usize),
}

fn constraint_variable(command: &str) -> Option<Variable> {
    Some(match command {
        "A" => Variable::Flow(TrimVar::Alpha),
        "B" => Variable::Flow(TrimVar::Beta),
        "R" => Variable::Flow(TrimVar::Pb2V),
        "P" => Variable::Flow(TrimVar::Qc2V),
        "Y" => Variable::Flow(TrimVar::Rb2V),
        _ => Variable::Control(command.strip_prefix('D')?.parse().ok()?),
    })
}

/// AVL ignores a command it does not know, but says so.  Bare numbers are
/// answers to AVL's prompts (`MSET`, `0`) and pass without a message.
fn unknown(out: &mut impl Write, cmd: &str) {
    if cmd.parse::<f64>().is_err() {
        let _ = writeln!(out, " {cmd} command not recognized.");
    }
}

/// Set one parameter of a run case by its name in OPER's `M` menu.
fn set_case_parameter(c: &mut RunCase, name: &str, value: f64) -> Result<(), String> {
    let positive = || if value > 0.0 { Ok(value) } else { Err(String::from("must be positive")) };
    let old = c.inertia.unwrap_or(LumpedMass { mass: c.mass, cog: c.cog, ..Default::default() });
    match name {
        "MN" | "MACH" if (0.0..1.0).contains(&value) => c.mach = value,
        "MN" | "MACH" => return Err("must be at least 0 and below 1".into()),
        "V" | "VEL" => c.velocity = positive()?,
        "D" | "RHO" => c.density = positive()?,
        "G" => c.gravity = value,
        "M" | "MASS" => {
            c.mass = positive()?;
            c.inertia = c.inertia.map(|i| LumpedMass { mass: value, ..i });
        }
        "IXX" => c.inertia = Some(LumpedMass { ixx: positive()?, ..old }),
        "IYY" => c.inertia = Some(LumpedMass { iyy: positive()?, ..old }),
        "IZZ" => c.inertia = Some(LumpedMass { izz: positive()?, ..old }),
        // elements of the inertia tensor, minus the products
        "IXY" => c.inertia = Some(LumpedMass { ixy: -value, ..old }),
        "IYZ" => c.inertia = Some(LumpedMass { iyz: -value, ..old }),
        "IZX" => c.inertia = Some(LumpedMass { ixz: -value, ..old }),
        "X" => c.cog.x = value,
        "Y" => c.cog.y = value,
        "Z" => c.cog.z = value,
        "B" | "BANK" if value.abs() < 90.0 => c.bank_deg = value,
        "E" | "ELEV" if value.abs() < 90.0 => c.elevation_deg = Some(value),
        "B" | "BANK" | "E" | "ELEV" => return Err("must be between -90 and 90".into()),
        "CD" | "CDP" => c.cdp = value,
        "LA" => c.visc[0] = value,
        "LU" => c.visc[1] = value,
        "MA" => c.visc[2] = value,
        "MU" => c.visc[3] = value,
        _ => return Err("unknown parameter".into()),
    }
    Ok(())
}

fn parse_constraint_code(code: &str, val: f64) -> Option<TrimConstraint> {
    match code {
        "A" | "ALPHA" => Some(TrimConstraint::AlphaDeg(val)),
        "B" | "BETA" => Some(TrimConstraint::BetaDeg(val)),
        "R" | "PB/2V" => Some(TrimConstraint::Pb2V(val)),
        "P" | "QC/2V" => Some(TrimConstraint::Qc2V(val)),
        "Y" | "RB/2V" => Some(TrimConstraint::Rb2V(val)),
        "C" | "CL" => Some(TrimConstraint::Cl(val)),
        "S" | "CY" => Some(TrimConstraint::Cy(val)),
        "RM" | "CLM" => Some(TrimConstraint::Crm(val)),
        "PM" | "CM" => Some(TrimConstraint::Cm(val)),
        "YM" | "CN" => Some(TrimConstraint::Cn(val)),
        _ => None,
    }
}
