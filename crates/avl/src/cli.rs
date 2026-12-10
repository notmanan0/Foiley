//! Interactive & scriptable AVL 3.52 menu interpreter (`foiley avl`).
//! Supports piped AVL scripts and interactive sessions:
//! Top menu: `LOAD`, `MASS`, `CASE`, `MSET`, `OPER`, `MODE`, `TIME`, `QUIT`.
//! OPER menu: `A`, `B`, `R`, `P`, `Y`, `D1..Dn`, `M`, `X`, `FT`, `FN`, `FS`, `FE`, `FB`, `ST`, `SB`, `HM`, `VM`, `+`, `-`, `S`.
//! MODE menu: `N`, `S`, `W`, `EIG`, `SYS`.

use crate::dynamics::{build_dynamics, simulate_12state, AvlDynamics};
use crate::lattice::AvlLattice;
use crate::model::*;
use crate::oper::{compute_derivatives, solve_run_case, AvlDerivatives};
use crate::output::*;
use crate::parse::{parse_avl, parse_mass, parse_run};
use crate::solver::{AvlSolution, AvlState, AvlSystem};
use foiley_core::Progress;
use std::io::{BufRead, Write};
use std::path::{Path, PathBuf};

#[derive(Clone, Copy, PartialEq, Eq)]
enum Menu {
    Top,
    Oper,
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
            menu: Menu::Top,
        }
    }
}

impl AvlSession {
    pub fn load_avl_file(&mut self, path: &Path) -> Result<(), String> {
        let text = std::fs::read_to_string(path).map_err(|e| format!("{}: {e}", path.display()))?;
        let dir = path.parent();
        let ac = parse_avl(&text, dir)?;
        self.base_dir = dir.map(Path::to_path_buf);
        if let Some(c) = self.cases.get_mut(self.cur_case) {
            c.mach = ac.mach;
            c.cdp = ac.cdp;
            c.cog = ac.ref_xyz;
        }
        self.aircraft = Some(ac);
        self.system = None;
        Ok(())
    }

    pub fn load_mass_file(&mut self, path: &Path) -> Result<(), String> {
        let text = std::fs::read_to_string(path).map_err(|e| format!("{}: {e}", path.display()))?;
        let m = parse_mass(&text)?;
        self.mass = Some(m);
        self.apply_mass_to_cases();
        Ok(())
    }

    pub fn load_run_file(&mut self, path: &Path) -> Result<(), String> {
        let text = std::fs::read_to_string(path).map_err(|e| format!("{}: {e}", path.display()))?;
        let cases = parse_run(&text)?;
        if !cases.is_empty() {
            self.cases = cases;
            self.cur_case = 0;
        }
        Ok(())
    }

    pub fn apply_mass_to_cases(&mut self) {
        let Some(ref m) = self.mass else { return };
        let l = m.lumped();
        for c in &mut self.cases {
            c.mass = l.mass;
            c.cog = l.cog;
            c.gravity = m.gravity;
            c.density = m.density;
            c.inertia = Some(l);
        }
    }

    fn ensure_system(&mut self) -> Result<(), String> {
        let ac = self.aircraft.as_ref().ok_or("No aircraft loaded (use LOAD <file.avl>)")?;
        let mach = self.cases[self.cur_case].mach;
        let rebuild = self.system.as_ref().is_none_or(|s| (s.lat.mach - mach).abs() > 1e-9);
        if rebuild {
            let lat = AvlLattice::build(ac, Some(mach))?;
            let sys = AvlSystem::build(lat, &Progress::none())?;
            self.system = Some(sys);
        }
        Ok(())
    }

    fn execute_current(&mut self) -> Result<(), String> {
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

    fn ensure_derivs(&mut self) -> Result<(), String> {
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

    fn ensure_dynamics(&mut self) -> Result<(), String> {
        self.ensure_derivs()?;
        if self.last_dyn.is_none() {
            let sys = self.system.as_ref().unwrap();
            let case = &self.cases[self.cur_case];
            let mass = case.inertia.or_else(|| self.mass.as_ref().map(|m| m.lumped())).unwrap_or(LumpedMass {
                mass: case.mass,
                cog: case.cog,
                ixx: 1.0,
                iyy: 1.0,
                izz: 1.0,
                ..Default::default()
            });
            let sol = self.last_sol.as_ref().unwrap();
            let derivs = self.last_derivs.as_ref().unwrap();
            self.last_dyn = Some(build_dynamics(sys, case, mass, sol, derivs)?);
        }
        Ok(())
    }

    /// Run a complete AVL script from `reader`, writing outputs to `writer`.
    pub fn run_stream<R: BufRead, W: Write>(&mut self, reader: R, mut out: W) -> Result<(), String> {
        let _ = writeln!(out, " ===================================================");
        let _ = writeln!(out, "  FOILEY AVL (AVL 3.52 compatible, Rust multithreaded)");
        let _ = writeln!(out, " ===================================================");
        let mut lines = reader.lines();
        while let Some(Ok(raw)) = lines.next() {
            let line = raw.trim();
            if line.is_empty() {
                if self.menu != Menu::Top {
                    self.menu = Menu::Top;
                }
                continue;
            }
            let mut parts = line.split_whitespace();
            let cmd = parts.next().unwrap_or("").to_ascii_uppercase();
            let rest: Vec<&str> = parts.collect();

            match self.menu {
                Menu::Top => match cmd.as_str() {
                    "QUIT" | "Q" => break,
                    "LOAD" => {
                        let f = rest.first().map(|s| s.to_string()).or_else(|| lines.next().and_then(Result::ok).map(|s| s.trim().to_string()));
                        if let Some(f) = f {
                            self.load_avl_file(Path::new(&f))?;
                            let _ = writeln!(out, " Loaded aircraft '{}'", self.aircraft.as_ref().unwrap().name);
                        }
                    }
                    "MASS" => {
                        let f = rest.first().map(|s| s.to_string()).or_else(|| lines.next().and_then(Result::ok).map(|s| s.trim().to_string()));
                        if let Some(f) = f {
                            self.load_mass_file(Path::new(&f))?;
                            let _ = writeln!(out, " Loaded mass model ({} items)", self.mass.as_ref().unwrap().items.len());
                        }
                    }
                    "CASE" => {
                        let f = rest.first().map(|s| s.to_string()).or_else(|| lines.next().and_then(Result::ok).map(|s| s.trim().to_string()));
                        if let Some(f) = f {
                            self.load_run_file(Path::new(&f))?;
                            let _ = writeln!(out, " Loaded {} run case(s)", self.cases.len());
                        }
                    }
                    "MSET" => {
                        self.apply_mass_to_cases();
                        let _ = writeln!(out, " Applied mass properties to all run cases.");
                    }
                    "OPER" => self.menu = Menu::Oper,
                    "MODE" => self.menu = Menu::Mode,
                    "TIME" => self.menu = Menu::Time,
                    _ => {}
                },
                Menu::Oper => match cmd.as_str() {
                    "Q" | "QUIT" => self.menu = Menu::Top,
                    "X" => {
                        self.execute_current()?;
                        let txt = format_ft(self.system.as_ref().unwrap(), self.last_sol.as_ref().unwrap());
                        let _ = write!(out, "{txt}");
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
                        if let Some(fname) = rest.first() {
                            std::fs::write(fname, &txt).map_err(|e| format!("{fname}: {e}"))?;
                            let _ = writeln!(out, " Wrote {cmd} to {fname}");
                        } else {
                            let _ = write!(out, "{txt}");
                        }
                    }
                    "A" | "B" | "R" | "P" | "Y" => {
                        // Constraint shorthand: e.g. `A A 5.0` or `A C 0.5`
                        let var = match cmd.as_str() {
                            "A" => TrimVar::Alpha,
                            "B" => TrimVar::Beta,
                            "R" => TrimVar::Pb2V,
                            "P" => TrimVar::Qc2V,
                            _ => TrimVar::Rb2V,
                        };
                        if rest.len() >= 2 {
                            let ccode = rest[0].to_ascii_uppercase();
                            if let Ok(val) = rest[1].parse::<f64>() {
                                if let Some(con) = parse_constraint_code(&ccode, val) {
                                    let c = &mut self.cases[self.cur_case];
                                    c.constraints.retain(|(v, _)| v != &var);
                                    c.constraints.push((var, con));
                                }
                            }
                        }
                    }
                    "M" => {
                        // Modify run case parameter: e.g. `M MN 0.3` or `M V 25`
                        if rest.len() >= 2 {
                            if let Ok(val) = rest[1].parse::<f64>() {
                                let c = &mut self.cases[self.cur_case];
                                match rest[0].to_ascii_uppercase().as_str() {
                                    "MN" | "MACH" => c.mach = val,
                                    "V" | "VEL" => c.velocity = val,
                                    "D" | "RHO" => c.density = val,
                                    "G" => c.gravity = val,
                                    "M" | "MASS" => c.mass = val,
                                    "B" | "BANK" => c.bank_deg = val,
                                    "E" | "ELEV" => c.elevation_deg = val,
                                    "CD" | "CDP" => c.cdp = val,
                                    _ => {}
                                }
                            }
                        }
                    }
                    "+" => {
                        let c = self.cases[self.cur_case].clone();
                        self.cases.push(c);
                        self.cur_case = self.cases.len() - 1;
                    }
                    other if other.starts_with('D') && other[1..].parse::<usize>().is_ok() => {
                        let idx = other[1..].parse::<usize>().unwrap().saturating_sub(1);
                        self.ensure_system()?;
                        if let Some(cname) = self.system.as_ref().unwrap().lat.control_names.get(idx).cloned() {
                            if rest.len() >= 2 {
                                let ccode = rest[0].to_ascii_uppercase();
                                if let Ok(val) = rest[1].parse::<f64>() {
                                    if let Some(con) = parse_constraint_code(&ccode, val) {
                                        let var = TrimVar::Control(cname);
                                        let c = &mut self.cases[self.cur_case];
                                        c.constraints.retain(|(v, _)| v != &var);
                                        c.constraints.push((var, con));
                                    }
                                }
                            }
                        }
                    }
                    _ => {}
                },
                Menu::Mode => match cmd.as_str() {
                    "Q" | "QUIT" => self.menu = Menu::Top,
                    "N" | "EIG" => {
                        self.ensure_dynamics()?;
                        let txt = format_eig(self.last_dyn.as_ref().unwrap());
                        if let Some(fname) = rest.first() {
                            std::fs::write(fname, &txt).map_err(|e| format!("{fname}: {e}"))?;
                        } else {
                            let _ = write!(out, "{txt}");
                        }
                    }
                    "S" | "SYS" => {
                        self.ensure_dynamics()?;
                        let txt = format_sys(self.last_dyn.as_ref().unwrap());
                        if let Some(fname) = rest.first() {
                            std::fs::write(fname, &txt).map_err(|e| format!("{fname}: {e}"))?;
                        } else {
                            let _ = write!(out, "{txt}");
                        }
                    }
                    _ => {}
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
                    _ => {}
                },
            }
        }
        Ok(())
    }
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
        "D" | "D1" | "D2" | "D3" | "D4" | "D5" => Some(TrimConstraint::ControlDeg(val)),
        _ => None,
    }
}
