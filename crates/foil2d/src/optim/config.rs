//! Optimiser settings: objectives, goals, operating points, constraints,
//! parameterization and algorithm.

use super::*;

/// Aerodynamic quantity used as an objective.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub enum Objective {
    Cl,
    Cd,
    ClCd,
    Cpmin,
    Cm,
}

impl Objective {
    pub fn label(&self) -> &'static str {
        match self {
            Objective::Cl => "Cl",
            Objective::Cd => "Cd",
            Objective::ClCd => "Cl/Cd",
            Objective::Cpmin => "Cpmin",
            Objective::Cm => "Cm",
        }
    }
    pub(crate) fn value(&self, cl: f64, cd: f64, cm: f64, cpmin: f64) -> f64 {
        match self {
            Objective::Cl => cl,
            Objective::Cd => cd,
            Objective::ClCd => cl / cd,
            Objective::Cpmin => cpmin,
            Objective::Cm => cm,
        }
    }
}

/// What to do with an objective (xflr5 type -1 / 0 / +1).
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
pub enum Goal {
    Minimise,
    /// Reach `value`; anything within `tolerance` counts as satisfied.
    Target { value: f64, tolerance: f64 },
    Maximise,
}

impl Goal {
    /// Score to minimise for an objective value.
    pub(crate) fn score(&self, v: f64) -> f64 {
        match *self {
            Goal::Minimise => v,
            Goal::Maximise => -v,
            Goal::Target { value, tolerance } => {
                let d = (v - value).abs();
                if d <= tolerance.abs() {
                    0.0
                } else {
                    d
                }
            }
        }
    }
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct ObjectiveSpec {
    pub objective: Objective,
    pub enabled: bool,
    pub goal: Goal,
}

impl Default for ObjectiveSpec {
    fn default() -> Self {
        ObjectiveSpec { objective: Objective::ClCd, enabled: true, goal: Goal::Maximise }
    }
}

/// Drag goal for one row of the multi-point operating-point table
/// (Xoptfoil2 style: `min-drag`, keep at or below original, cap, or target).
#[derive(Clone, Copy, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum DragGoal {
    /// Minimise profile drag coefficient CD at this operating point.
    #[default]
    Minimise,
    /// Keep CD at or below the original (base) airfoil's CD at this point.
    AtMostOriginal,
    /// Keep CD at or below a fixed upper bound.
    AtMost { cd: f64 },
    /// Drive CD towards a target value.
    Target { cd: f64 },
}

impl DragGoal {
    pub fn label(&self) -> &'static str {
        match self {
            DragGoal::Minimise => "minimise",
            DragGoal::AtMostOriginal => "<= original",
            DragGoal::AtMost { .. } => "<= max CD",
            DragGoal::Target { .. } => "target CD",
        }
    }

    pub fn is_cap(&self) -> bool {
        matches!(self, DragGoal::AtMostOriginal | DragGoal::AtMost { .. })
    }
}

/// One row of the multi-point operating-point table.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct OperatingPoint {
    /// Optional human-readable label (e.g. "Slow flight", "Cruise", "Fast glide").
    #[serde(default, skip_serializing_if = "String::is_empty")]
    pub label: String,
    /// Include this operating point in the optimisation.
    pub enabled: bool,
    /// Chord Reynolds number for this operating point.
    pub re: f64,
    /// Target lift coefficient CL (solved in XFoil CL-specified mode).
    pub cl: f64,
    /// Drag objective or cap at this operating point.
    pub goal: DragGoal,
    /// Relative weighting (must be positive, default 1.0).
    pub weight: f64,
}

impl Default for OperatingPoint {
    fn default() -> Self {
        OperatingPoint {
            label: String::new(),
            enabled: true,
            re: 2.0e5,
            cl: 0.5,
            goal: DragGoal::Minimise,
            weight: 1.0,
        }
    }
}

impl OperatingPoint {
    pub fn display_label(&self, index: usize) -> String {
        if self.label.trim().is_empty() {
            format!("OP {} (CL {:.2})", index + 1, self.cl)
        } else {
            self.label.clone()
        }
    }
}

/// Minimum airfoil thickness required at a chordwise spar station.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct SparConstraint {
    /// Chordwise spar location x/c in (0, 1), typically 0.25..0.35.
    pub x: f64,
    /// Minimum thickness-to-chord ratio t/c at `x` (e.g. 0.115 for 11.5%).
    pub min_thickness: f64,
}

impl Default for SparConstraint {
    fn default() -> Self {
        SparConstraint { x: 0.30, min_thickness: 0.11 }
    }
}

/// Evaluation of one airfoil at one operating-point row.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct OpPointEval {
    pub label: String,
    pub re: f64,
    pub target_cl: f64,
    pub goal: DragGoal,
    pub weight: f64,
    pub converged: bool,
    pub alpha: f64,
    pub cl: f64,
    pub cd: f64,
    pub cm: f64,
    pub cpmin: f64,
    pub xtr_top: f64,
    pub xtr_bot: f64,
}

impl OpPointEval {
    /// Whether this evaluated row satisfies its drag goal compared to `orig`.
    /// `Minimise` has no hard cap, so it always satisfies feasibility once converged
    /// (use `cd < orig.cd` separately to colour improvements vs trade-offs).
    pub fn meets_goal(&self, orig: Option<&OpPointEval>) -> Option<bool> {
        if !self.converged {
            return Some(false);
        }
        match self.goal {
            DragGoal::AtMostOriginal => orig.filter(|o| o.converged).map(|o| self.cd <= o.cd + 1e-7),
            DragGoal::AtMost { cd } => Some(self.cd <= cd + 1e-7),
            DragGoal::Target { cd } => Some((self.cd - cd).abs() <= 1e-4),
            DragGoal::Minimise => Some(true),
        }
    }
}

/// Evaluation of the original (base) airfoil at the same operating points and
/// spar station, for original-versus-candidate comparison.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct BaselineEval {
    pub foil_name: String,
    pub cl: f64,
    pub cd: f64,
    pub cm: f64,
    pub cpmin: f64,
    pub converged: bool,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub op_points: Vec<OpPointEval>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub spar_thickness: Option<f64>,
    pub max_thickness: f64,
}

/// How the genes change the shape.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Parameterization {
    /// `bumps_per_side` Hicks-Henne bumps per surface.
    #[default]
    HicksHenne,
    /// `cst_order + 1` CST weight changes per surface.
    Cst,
}

impl Parameterization {
    pub fn label(&self) -> &'static str {
        match self {
            Parameterization::HicksHenne => "Hicks-Henne",
            Parameterization::Cst => "CST",
        }
    }
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
pub enum Algorithm {
    #[default]
    Mopso,
    Genetic,
}

impl Algorithm {
    pub fn label(&self) -> &'static str {
        match self {
            Algorithm::Mopso => "MOPSO",
            Algorithm::Genetic => "GA",
        }
    }
}

/// All optimiser parameters.  Defaults follow xflr5's Optim2d.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct OptimSettings {
    pub algorithm: Algorithm,
    /// Hicks-Henne bumps or CST weights.
    pub parameterization: Parameterization,
    /// CST order: `cst_order + 1` weights per side.
    pub cst_order: usize,
    /// Largest change of a CST weight (genes range +-this).
    pub cst_max_delta: f64,
    /// Hicks-Henne functions per side (design variables = 2 x this).
    pub bumps_per_side: usize,
    /// HH t1: bump j (0-based) peaks at x = t1 (j+1) / (2n+1).
    pub t1: f64,
    /// HH t2: bump width exponent (larger = narrower).
    pub t2: f64,
    /// Maximum bump amplitude, chord fraction (genes range +-this).
    pub max_amplitude: f64,
    /// TE flap angle range (min, max) in degrees, positive down; `None` = no flap variable.
    pub flap: Option<(f64, f64)>,
    /// Flap hinge (x/c, y relative 0 = lower .. 1 = upper).
    pub hinge: (f64, f64),
    /// Angle of attack of the design point, degrees (single-point mode).
    pub alpha: f64,
    pub analysis: AnalysisSettings,
    pub objectives: Vec<ObjectiveSpec>,
    /// Multi-point operating-point table (Xoptfoil2 style).  When non-empty,
    /// each candidate is evaluated at every enabled row's `(Re, target CL)`
    /// and scored by its [`DragGoal`] instead of the single `alpha` / `objectives`.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub operating_points: Vec<OperatingPoint>,
    /// Minimum thickness-to-chord ratio at a chordwise spar station.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub spar: Option<SparConstraint>,
    /// Swarm / population size.
    pub population: usize,
    /// Number of iterations / generations after the initial one.
    pub iterations: usize,
    // PSO
    pub inertia: f64,
    pub cognitive: f64,
    pub social: f64,
    pub regen_probability: f64,
    pub archive_size: usize,
    // GA
    pub crossover: f64,
    pub mutation_probability: f64,
    /// Mutation standard deviation as a fraction of the gene range half-width.
    pub mutation_sigma: f64,
    pub seed: u64,
}

impl OptimSettings {
    /// xflr5's objective table (Cl max, Cd min enabled; Cl/Cd, Cpmin, Cm off).
    pub fn default_objectives() -> Vec<ObjectiveSpec> {
        vec![
            ObjectiveSpec { objective: Objective::Cl, enabled: true, goal: Goal::Maximise },
            ObjectiveSpec { objective: Objective::Cd, enabled: true, goal: Goal::Minimise },
            ObjectiveSpec { objective: Objective::ClCd, enabled: false, goal: Goal::Maximise },
            ObjectiveSpec { objective: Objective::Cpmin, enabled: false, goal: Goal::Maximise },
            ObjectiveSpec { objective: Objective::Cm, enabled: false, goal: Goal::Target { value: 0.0, tolerance: 1.0e-3 } },
        ]
    }

    /// Default 3-point glider table (slow flight, cruise, fast glide).
    pub fn default_operating_points() -> Vec<OperatingPoint> {
        vec![
            OperatingPoint { label: "Slow flight".into(), enabled: true, re: 1.2e5, cl: 0.90, goal: DragGoal::AtMostOriginal, weight: 1.0 },
            OperatingPoint { label: "Cruise".into(), enabled: true, re: 1.8e5, cl: 0.50, goal: DragGoal::Minimise, weight: 1.0 },
            OperatingPoint { label: "Fast glide".into(), enabled: true, re: 2.8e5, cl: 0.20, goal: DragGoal::Minimise, weight: 1.0 },
        ]
    }

    /// True when the multi-point operating-point table is active.
    pub fn is_multipoint(&self) -> bool {
        !self.operating_points.is_empty()
    }

    /// Enabled rows of the operating-point table.
    pub fn enabled_operating_points(&self) -> Vec<OperatingPoint> {
        self.operating_points.iter().filter(|o| o.enabled).cloned().collect()
    }

    /// Shape variables per surface.
    pub fn shape_variables_per_side(&self) -> usize {
        match self.parameterization {
            Parameterization::HicksHenne => self.bumps_per_side,
            Parameterization::Cst => self.cst_order.saturating_add(1),
        }
    }

    /// Check the shape-variable, operating-point and spar settings (the base
    /// analysis settings are checked separately): finite ranges, and counts
    /// small enough to allocate.
    pub fn validate(&self) -> Result<(), String> {
        const MAX_VARIABLES: usize = 100_000;
        if self.shape_variables_per_side() > MAX_VARIABLES {
            return Err(format!("{} shape variables per side; at most {MAX_VARIABLES}", self.shape_variables_per_side()));
        }
        let evaluations = self.population.max(2).checked_mul(self.iterations.saturating_add(1));
        if evaluations.is_none_or(|e| e > 1_000_000_000) {
            return Err(format!("population {} x {} iterations is too many evaluations", self.population, self.iterations));
        }
        match self.parameterization {
            Parameterization::HicksHenne => {
                if !self.max_amplitude.is_finite() || !self.t1.is_finite() || !self.t2.is_finite() {
                    return Err("the Hicks-Henne amplitude and shape parameters must be finite".into());
                }
            }
            Parameterization::Cst => {
                if self.cst_order > 30 {
                    return Err(format!("CST order {}; at most 30", self.cst_order));
                }
                if !self.cst_max_delta.is_finite() {
                    return Err("the largest CST weight change must be finite".into());
                }
            }
        }
        if let Some((a, b)) = self.flap {
            if !a.is_finite() || !b.is_finite() {
                return Err("the flap angle range must be finite".into());
            }
        }
        if let Some(sp) = self.spar {
            if !sp.x.is_finite() || !(0.01..=0.99).contains(&sp.x) {
                return Err(format!("spar station x/c = {} must be between 0.01 and 0.99", sp.x));
            }
            if !sp.min_thickness.is_finite() || !(0.001..=0.5).contains(&sp.min_thickness) {
                return Err(format!("spar minimum thickness t/c = {} must be between 0.1% and 50%", sp.min_thickness));
            }
        }
        for (i, op) in self.operating_points.iter().enumerate() {
            if !op.enabled {
                continue;
            }
            let name = op.display_label(i);
            if !op.re.is_finite() || op.re <= 1.0e3 || op.re >= 1.0e10 {
                return Err(format!("{name}: Reynolds number {} is out of the supported range 1e3..1e10", op.re));
            }
            if !op.cl.is_finite() || !(-3.0..=3.5).contains(&op.cl) {
                return Err(format!("{name}: target CL {} must be between -3 and 3.5", op.cl));
            }
            if !op.weight.is_finite() || op.weight <= 0.0 {
                return Err(format!("{name}: weight {} must be positive", op.weight));
            }
            match op.goal {
                DragGoal::AtMost { cd } | DragGoal::Target { cd } if !cd.is_finite() || cd <= 0.0 => {
                    return Err(format!("{name}: drag target {cd} must be positive"));
                }
                _ => {}
            }
        }
        Ok(())
    }

    /// Number of design variables.
    pub fn dimension(&self) -> usize {
        self.shape_variables_per_side().saturating_mul(2).saturating_add(usize::from(self.flap.is_some()))
    }

    /// (min, max) of each design variable; empty for settings that fail
    /// [`OptimSettings::validate`].
    pub fn bounds(&self) -> Vec<(f64, f64)> {
        if self.validate().is_err() {
            return Vec::new();
        }
        let a = match self.parameterization {
            Parameterization::HicksHenne => self.max_amplitude.abs(),
            Parameterization::Cst => self.cst_max_delta.abs(),
        };
        let mut b = vec![(-a, a); 2 * self.shape_variables_per_side()];
        if let Some((lo, hi)) = self.flap {
            b.push((lo.min(hi), lo.max(hi)));
        }
        b
    }

    /// Genes that reproduce the base foil (zero bumps, flap nearest 0).
    pub fn neutral_genes(&self) -> Vec<f64> {
        self.bounds().iter().map(|&(lo, hi)| 0.0f64.clamp(lo, hi)).collect()
    }

    pub(crate) fn enabled(&self) -> Vec<ObjectiveSpec> {
        self.objectives.iter().filter(|o| o.enabled).cloned().collect()
    }
}

impl Default for OptimSettings {
    fn default() -> Self {
        OptimSettings {
            algorithm: Algorithm::Mopso,
            parameterization: Parameterization::HicksHenne,
            cst_order: 5,
            cst_max_delta: 0.05,
            bumps_per_side: 3,
            t1: 1.7,
            t2: 1.0,
            max_amplitude: 0.01,
            flap: None,
            hinge: (0.7, 0.5),
            alpha: 0.0,
            analysis: AnalysisSettings { re: 1.0e6, mach: 0.0, ncrit: 9.0, xtr_top: 1.0, xtr_bot: 1.0, ..Default::default() },
            objectives: Self::default_objectives(),
            operating_points: Vec::new(),
            spar: None,
            population: 11,
            iterations: 30,
            inertia: 0.3,
            cognitive: 0.7,
            social: 0.7,
            regen_probability: 0.07,
            archive_size: 11,
            crossover: 0.5,
            mutation_probability: 0.15,
            mutation_sigma: 0.2,
            seed: 1,
        }
    }
}
