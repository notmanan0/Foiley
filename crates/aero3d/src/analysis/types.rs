use crate::foildb::FamilySelector;
use crate::geom::{Inertia, Plane};
use crate::mesh::Mesh;
use crate::stability::StabilityModel;
use crate::PlaneError;
use foiley_core::atmosphere::Fluid;
use foiley_core::linalg::Diagnostics;
use serde::{Deserialize, Serialize};

/// Standard gravity, m/s^2.
pub const G: f64 = 9.80665;

#[derive(Clone, Copy, Debug, PartialEq, Eq, Default, Serialize)]
pub enum Method {
    /// Horseshoe vortex lattice
    Vlm1,
    /// Ring vortex lattice (recommended default)
    #[default]
    Vlm2,
    /// Thick surfaces (fuselage included): discontinuous linear-doublet
    /// triangles with Galerkin testing.
    PanelP1,
}

thread_local! {
    /// set while a definition naming the retired LLT is read, so that its
    /// `viscous` flag reads as on (LLT always used the 2D polars)
    static LEGACY_LLT: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
    static LEGACY_NOTES: std::cell::RefCell<Vec<&'static str>> = const { std::cell::RefCell::new(Vec::new()) };
}

/// Notes about retired methods met while reading definitions on this
/// thread since the last call (each once).
pub fn take_legacy_notes() -> Vec<&'static str> {
    LEGACY_NOTES.with(|n| std::mem::take(&mut *n.borrow_mut()))
}

fn legacy_note(note: &'static str) {
    LEGACY_NOTES.with(|n| {
        let mut n = n.borrow_mut();
        if !n.contains(&note) {
            n.push(note);
        }
    });
}

impl<'de> Deserialize<'de> for Method {
    /// Reads the current names and the retired ones: `Llt` runs as viscous
    /// `Vlm2`; the constant-doublet `Panel` / `TriPanel` (unbounded on
    /// multi-surface aircraft) and the old name `TriLinear` run as `PanelP1`.
    fn deserialize<D: serde::Deserializer<'de>>(d: D) -> Result<Self, D::Error> {
        let s = String::deserialize(d)?;
        Ok(match s.as_str() {
            "Vlm1" => Method::Vlm1,
            "Vlm2" => Method::Vlm2,
            "PanelP1" | "TriLinear" => Method::PanelP1,
            "Panel" | "TriPanel" => {
                legacy_note("the constant-doublet Panel and TriPanel methods are retired: their polars now run PanelP1 (linear doublets)");
                Method::PanelP1
            }
            "Llt" => {
                legacy_note("the lifting line (LLT) is retired: its polars now run viscous VLM2");
                LEGACY_LLT.with(|f| f.set(true));
                Method::Vlm2
            }
            other => return Err(serde::de::Error::unknown_variant(other, &["Vlm1", "Vlm2", "PanelP1"])),
        })
    }
}

/// `viscous` of a definition: on for a retired LLT definition.
fn viscous_de<'de, D: serde::Deserializer<'de>>(d: D) -> Result<bool, D::Error> {
    let v = bool::deserialize(d)?;
    Ok(v | LEGACY_LLT.with(|f| f.replace(false)))
}

impl Method {
    pub const ALL: [Method; 3] = [Method::Vlm1, Method::Vlm2, Method::PanelP1];
    /// Thick-surface methods (panels on both sides of the wings, fuselage included).
    pub fn is_panel(self) -> bool {
        self == Method::PanelP1
    }
    /// Number of algebraic unknowns for a mesh.
    pub fn unknowns(self, panels: usize) -> usize {
        panels * if self == Method::PanelP1 { 3 } else { 1 }
    }
    pub fn label(self) -> &'static str {
        match self {
            Method::Vlm1 => "VLM1 - horseshoe vortices",
            Method::Vlm2 => "VLM2 - ring vortices (recommended)",
            Method::PanelP1 => "PanelP1 - thick surfaces + fuselage (linear doublets, Galerkin)",
        }
    }
    /// The one compatibility table between methods, polar types and optional
    /// settings.  `PlanePolarDef::validate`, the GUI (which greys out what is
    /// unsupported) and the CLI all go through it.
    pub fn supports(self, kind: PolarKind, setting: Setting) -> bool {
        use PolarKind::*;
        let vlm = matches!(self, Method::Vlm1 | Method::Vlm2);
        match setting {
            Setting::PolarType if kind == TrimmedGlide => self == Method::Vlm2,
            Setting::Sideslip | Setting::FreeWake | Setting::Derivatives if kind == TrimmedGlide => false,
            // every VLM driver goes through the wake-aware evaluator
            Setting::FreeWake => vlm,
            _ => true,
        }
    }
    pub fn short(self) -> &'static str {
        match self {
            Method::Vlm1 => "VLM1",
            Method::Vlm2 => "VLM2",
            Method::PanelP1 => "PanelP1",
        }
    }
}

/// Optional parts of a polar definition that not every method honours.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Setting {
    /// the polar type itself
    PolarType,
    /// nonzero sideslip (beta, T5 sweep, T6 beta range, T8 betas)
    Sideslip,
    GroundEffect,
    /// flap deflections (presets, T6 ranges, T7 gains)
    Flaps,
    /// wing tilts (T6 ranges, T7 gains)
    Tilts,
    FuseDrag,
    Derivatives,
    /// free-wake relaxation
    FreeWake,
}

impl Setting {
    pub const ALL: [Setting; 8] = [Setting::PolarType, Setting::Sideslip, Setting::GroundEffect, Setting::Flaps, Setting::Tilts, Setting::FuseDrag, Setting::Derivatives, Setting::FreeWake];
    pub fn label(self) -> &'static str {
        match self {
            Setting::PolarType => "this polar type",
            Setting::Sideslip => "sideslip",
            Setting::GroundEffect => "ground effect",
            Setting::Flaps => "flap deflections",
            Setting::Tilts => "wing tilts",
            Setting::FuseDrag => "fuselage friction drag",
            Setting::Derivatives => "stability derivatives",
            Setting::FreeWake => "free-wake relaxation",
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Default, Serialize, Deserialize)]
pub enum PolarKind {
    /// T1: fixed speed, sweep alpha
    #[default]
    FixedSpeed,
    /// T2: fixed lift (speed from weight), sweep alpha
    FixedLift,
    /// T3: glide polar (speed from weight and total aerodynamic force)
    Glide,
    /// T4: fixed alpha, sweep speed
    FixedAlpha,
    /// T5: sideslip sweep at fixed alpha and speed
    Sideslip,
    /// T6: control polar, ranges on speed, alpha, beta, mass, CoG, flaps, tilts
    Control,
    /// T7: stability polar: trimmed points vs control parameter, with modes
    Stability,
    /// T8: explicit list of (alpha, beta, speed)
    List,
    /// T9: elevator-trimmed glide at specified airspeeds (Foiley extension)
    TrimmedGlide,
}

impl PolarKind {
    pub const ALL: [PolarKind; 9] = [PolarKind::FixedSpeed, PolarKind::FixedLift, PolarKind::Glide, PolarKind::FixedAlpha, PolarKind::Sideslip, PolarKind::Control, PolarKind::Stability, PolarKind::List, PolarKind::TrimmedGlide];
    pub fn number(self) -> u8 {
        match self {
            PolarKind::FixedSpeed => 1,
            PolarKind::FixedLift => 2,
            PolarKind::Glide => 3,
            PolarKind::FixedAlpha => 4,
            PolarKind::Sideslip => 5,
            PolarKind::Control => 6,
            PolarKind::Stability => 7,
            PolarKind::List => 8,
            PolarKind::TrimmedGlide => 9,
        }
    }
    pub fn label(self) -> &'static str {
        match self {
            PolarKind::FixedSpeed => "T1 - fixed speed, sweep angle of attack",
            PolarKind::FixedLift => "T2 - fixed lift = weight, sweep angle of attack",
            PolarKind::Glide => "T3 - glide (speed polar), sweep angle of attack",
            PolarKind::FixedAlpha => "T4 - fixed angle of attack, sweep speed",
            PolarKind::Sideslip => "T5 - sideslip sweep",
            PolarKind::Control => "T6 - control polar (ranges vs control parameter)",
            PolarKind::Stability => "T7 - stability (trimmed, modes)",
            PolarKind::List => "T8 - list of operating points",
            PolarKind::TrimmedGlide => "T9 - elevator-trimmed glide, sweep speed",
        }
    }
    /// Name of the swept variable.
    pub fn swept(self) -> &'static str {
        match self {
            PolarKind::FixedSpeed | PolarKind::FixedLift | PolarKind::Glide => "alpha (deg)",
            PolarKind::FixedAlpha | PolarKind::TrimmedGlide => "speed (m/s)",
            PolarKind::Sideslip => "beta (deg)",
            PolarKind::Control | PolarKind::Stability => "control parameter",
            PolarKind::List => "list index",
        }
    }
    pub fn needs_mass(self) -> bool {
        matches!(self, PolarKind::FixedLift | PolarKind::Glide | PolarKind::Stability | PolarKind::TrimmedGlide)
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
pub struct Range {
    pub from: f64,
    pub to: f64,
    pub step: f64,
}

impl Range {
    pub const TRIMMED_GLIDE_DEFAULT: Self = Self { from: 8.0, to: 20.0, step: 1.0 };

    /// `from`, `from + step`, ... up to `to`; a step that does not divide the
    /// range stops short of its end.
    pub fn values(&self) -> Vec<f64> {
        let s = if self.step == 0.0 { 1.0 } else { self.step.abs() };
        let n = ((self.to - self.from).abs() / s * (1.0 + 1e-9) + 1e-6).floor() as usize;
        let d = if self.to >= self.from { 1.0 } else { -1.0 };
        (0..=n.min(10_000)).map(|i| self.from + d * s * i as f64).collect()
    }
}

/// Absolute travel limits for the ganged flaps on one elevator wing, degrees
/// positive trailing edge down.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
pub struct ElevatorTrim {
    pub wing: usize,
    pub min_deg: f64,
    pub max_deg: f64,
}

impl ElevatorTrim {
    /// Stations used to bracket trim and to provide viscous flap families.
    pub fn stations(self) -> [f64; 5] {
        [self.min_deg, self.min_deg * 0.75 + self.max_deg * 0.25, (self.min_deg + self.max_deg) * 0.5, self.min_deg * 0.25 + self.max_deg * 0.75, self.max_deg]
    }

    pub fn validate_mesh(self, plane: &Plane, mesh: &Mesh) -> Result<(), PlaneError> {
        let wing = plane.wings.get(self.wing).filter(|w| w.kind == crate::geom::WingKind::Elevator && w.two_sided && w.symmetric)
            .ok_or_else(|| PlaneError::Input("trim requires a symmetric, two-sided elevator wing".into()))?;
        if !mesh.flaps.iter().any(|f| f.wing == self.wing) {
            return Err(PlaneError::Input(format!("elevator '{}' has no hinged flap; mark the airfoils on both ends of an elevator section as control surfaces", wing.name)));
        }
        Ok(())
    }
}

/// Reference dimensions for coefficients.
#[derive(Clone, Copy, Debug, PartialEq, Default, Serialize, Deserialize)]
pub enum RefDims {
    /// main wing planform projected on the xy plane (flow5 default)
    #[default]
    Projected,
    /// main wing developed planform
    Planform,
    Custom { area: f64, span: f64, chord: f64 },
}

/// What a control-polar range acts on.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
pub enum ControlTarget {
    Velocity,
    Alpha,
    Beta,
    Mass,
    CogX,
    CogZ,
    /// trailing-edge flap `index` of wing `wing` (degrees, + down)
    Flap { wing: usize, index: usize },
    /// extra tilt of wing `wing` (degrees, + nose up)
    Tilt { wing: usize },
}

impl ControlTarget {
    pub fn label(&self, plane: &Plane) -> String {
        let wn = |w: usize| plane.wings.get(w).map(|w| w.name.clone()).unwrap_or_else(|| format!("wing {w}"));
        match self {
            ControlTarget::Velocity => "speed (m/s)".into(),
            ControlTarget::Alpha => "alpha (deg)".into(),
            ControlTarget::Beta => "beta (deg)".into(),
            ControlTarget::Mass => "mass (kg)".into(),
            ControlTarget::CogX => "CoG x (m)".into(),
            ControlTarget::CogZ => "CoG z (m)".into(),
            ControlTarget::Flap { wing, index } => format!("{} flap {} (deg)", wn(*wing), index + 1),
            ControlTarget::Tilt { wing } => format!("{} tilt (deg)", wn(*wing)),
        }
    }
}

/// A range driven by the control parameter t: value = min + t (max - min).
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
pub struct ControlRange {
    pub target: ControlTarget,
    pub min: f64,
    pub max: f64,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct ExtraDrag {
    pub name: String,
    pub area: f64,
    pub cd: f64,
}

/// Full definition of a 3D analysis.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct PlanePolarDef {
    pub name: String,
    pub kind: PolarKind,
    pub method: Method,
    /// speed for T1/T5/T7 start, m/s
    pub velocity: f64,
    /// alpha for T4/T5, degrees
    pub alpha: f64,
    /// sideslip for T1-T4, degrees
    pub beta: f64,
    /// main sweep range (alpha, speed, beta or control parameter)
    pub range: Range,
    /// T8 list of (alpha, beta, speed)
    pub list: Vec<(f64, f64, f64)>,
    /// T6 ranges
    pub ranges: Vec<ControlRange>,
    /// T7 control gains: (target, degrees per unit control parameter)
    pub gains: Vec<(ControlTarget, f64)>,
    /// preset flap deflections for all polar types, degrees
    pub flaps: Vec<((usize, usize), f64)>,
    /// T9 elevator and travel limits
    #[serde(skip_serializing_if = "Option::is_none")]
    pub elevator_trim: Option<ElevatorTrim>,
    /// add viscous drag interpolated from the 2D polars
    #[serde(deserialize_with = "viscous_de")]
    pub viscous: bool,
    /// interpolate viscous drag from the strip CL (xflr5 default) rather than its angle
    pub viscous_from_cl: bool,
    pub fluid: Fluid,
    pub reference: RefDims,
    /// override plane mass properties
    pub inertia: Option<Inertia>,
    /// ground effect: height of the ground below the origin, m
    pub ground_height: Option<f64>,
    pub extra_drag: Vec<ExtraDrag>,
    /// fuselage skin-friction drag (turbulent flat plate x form factor)
    pub fuse_drag: bool,
    /// include fuselage panels (panel method)
    pub include_fuse: bool,
    /// compute stability derivatives and modes for every point (needs mass)
    pub derivatives: bool,
    /// loads behind the stability derivatives and the T7 trim: inviscid
    /// (default) or the full reduced loads (viscous strip drag and section
    /// Cm, extra drag, fuselage friction)
    pub stability_model: StabilityModel,
    /// wake length for the panel method, in reference chords
    pub wake_length: f64,
    pub wake_panels: usize,
    pub wake_ratio: f64,
    /// keep panel Cp in the results (memory heavy for big meshes)
    pub keep_cp: bool,
    /// keep the span distributions (strips) in the results; turn off for
    /// large sweeps, where they dominate memory and project size
    pub keep_strips: bool,
    /// VLM free-wake relaxation: the iteration cap (0 = rigid wake along x)
    pub free_wake: usize,
    /// free wake: converged when the max node displacement / c_ref and
    /// ||dGamma||inf / ||Gamma||inf of a step are both below this
    pub wake_tol: f64,
    /// free wake: segments per trailing line
    pub wake_nseg: usize,
    /// free wake: under-relaxation of the node update, in (0, 1]
    pub wake_relax: f64,
    /// free wake: fail a point whose wake did not converge (default: warn)
    pub strict_wake: bool,
    /// free wake: re-relax the wake for each of the 12 derivative
    /// perturbations (12 relaxations per point) instead of freezing the
    /// converged wake of the reference state and superposing unit solutions
    pub relaxed_derivatives: bool,
    /// linear-solve and force-balance checks (off by default)
    pub diagnostics: Diagnostics,
    /// treat foils without loaded geometry as flat plates
    pub allow_missing_foils: bool,
    /// fail a point if any strip's viscous interpolation is clamped to the
    /// 2D polar envelope (or has no polar), instead of warning
    pub strict_envelope: bool,
    /// which 2D polar family of each foil the viscous interpolation (and
    /// the lifting line) uses; must select exactly one per foil
    pub family: FamilySelector,
}

impl Default for PlanePolarDef {
    fn default() -> Self {
        PlanePolarDef {
            name: String::new(),
            kind: PolarKind::FixedSpeed,
            method: Method::Vlm2,
            velocity: 10.0,
            alpha: 0.0,
            beta: 0.0,
            range: Range { from: -4.0, to: 10.0, step: 1.0 },
            list: vec![],
            ranges: vec![],
            gains: vec![],
            flaps: vec![],
            elevator_trim: None,
            viscous: true,
            viscous_from_cl: true,
            fluid: Fluid::default(),
            reference: RefDims::Projected,
            inertia: None,
            ground_height: None,
            extra_drag: vec![],
            fuse_drag: false,
            include_fuse: true,
            derivatives: false,
            stability_model: StabilityModel::Inviscid,
            wake_length: 30.0,
            wake_panels: 5,
            wake_ratio: 1.1,
            keep_cp: true,
            keep_strips: true,
            allow_missing_foils: false,
            strict_envelope: false,
            family: FamilySelector::default(),
            free_wake: 0,
            wake_tol: 1e-3,
            wake_nseg: 24,
            wake_relax: 0.5,
            strict_wake: false,
            relaxed_derivatives: false,
            diagnostics: Diagnostics::Off,
        }
    }
}

impl PlanePolarDef {
    pub fn auto_name(&self) -> String {
        let mut s = format!("T{}-{}", self.kind.number(), self.method.short());
        match self.kind {
            PolarKind::FixedSpeed | PolarKind::Sideslip => s.push_str(&format!("-{:.1}m/s", self.velocity)),
            PolarKind::FixedAlpha => s.push_str(&format!("-a{:.1}", self.alpha)),
            _ => {}
        }
        if self.kind == PolarKind::Sideslip {
            s.push_str(&format!("-a{:.1}", self.alpha));
        }
        if !self.viscous {
            s.push_str("-inviscid");
        }
        if self.ground_height.is_some() {
            s.push_str("-ground");
        }
        s
    }

    /// Whether this definition asks for `setting` (see `Method::supports`).
    pub fn uses(&self, setting: Setting) -> bool {
        let range_on = |f: &dyn Fn(&ControlTarget) -> bool| self.ranges.iter().any(|r| f(&r.target) && (r.min != 0.0 || r.max != 0.0));
        let gain_on = |f: &dyn Fn(&ControlTarget) -> bool| self.gains.iter().any(|(t, g)| f(t) && *g != 0.0);
        match setting {
            Setting::PolarType => true,
            Setting::Sideslip => match self.kind {
                PolarKind::Sideslip => true,
                PolarKind::List => self.list.iter().any(|p| p.1 != 0.0),
                PolarKind::Control => self.beta != 0.0 || range_on(&|t| *t == ControlTarget::Beta),
                _ => self.beta != 0.0,
            },
            Setting::GroundEffect => self.ground_height.is_some(),
            Setting::Flaps => {
                let fl = |t: &ControlTarget| matches!(t, ControlTarget::Flap { .. });
                self.flaps.iter().any(|f| f.1 != 0.0) || (self.kind == PolarKind::Control && range_on(&fl)) || (self.kind == PolarKind::Stability && gain_on(&fl))
            }
            Setting::Tilts => {
                let tl = |t: &ControlTarget| matches!(t, ControlTarget::Tilt { .. });
                (self.kind == PolarKind::Control && range_on(&tl)) || (self.kind == PolarKind::Stability && gain_on(&tl))
            }
            Setting::FuseDrag => self.fuse_drag,
            Setting::Derivatives => self.derivatives,
            Setting::FreeWake => self.free_wake > 0,
        }
    }

    /// Settings this definition uses that its method does not support.
    pub fn unsupported(&self) -> Vec<Setting> {
        Setting::ALL.into_iter().filter(|s| self.uses(*s) && !self.method.supports(self.kind, *s)).collect()
    }

    /// Reset every setting the method does not support to its default (the
    /// GUI calls this when the method or polar type changes, so a greyed-out
    /// option cannot keep a value that would fail validation).
    pub fn clear_unsupported(&mut self) {
        let (m, k) = (self.method, self.kind);
        let ok = |s| m.supports(k, s);
        if !ok(Setting::Sideslip) {
            self.beta = 0.0;
            self.list.iter_mut().for_each(|p| p.1 = 0.0);
            self.ranges.retain(|r| r.target != ControlTarget::Beta);
        }
        if !ok(Setting::GroundEffect) {
            self.ground_height = None;
        }
        if !ok(Setting::Flaps) {
            self.flaps.clear();
            self.ranges.retain(|r| !matches!(r.target, ControlTarget::Flap { .. }));
            self.gains.retain(|g| !matches!(g.0, ControlTarget::Flap { .. }));
        }
        if !ok(Setting::Tilts) {
            self.ranges.retain(|r| !matches!(r.target, ControlTarget::Tilt { .. }));
            self.gains.retain(|g| !matches!(g.0, ControlTarget::Tilt { .. }));
        }
        if !ok(Setting::FuseDrag) {
            self.fuse_drag = false;
        }
        if !ok(Setting::Derivatives) {
            self.derivatives = false;
        }
        if !ok(Setting::FreeWake) {
            self.free_wake = 0;
        }
    }

    /// Check the definition, including every operating point it expands to.
    // `!(x > 0.0)` deliberately also rejects NaN
    #[allow(clippy::neg_cmp_op_on_partial_ord)]
    pub fn validate(&self) -> Result<(), String> {
        let fin = |name: &str, v: f64| if v.is_finite() { Ok(()) } else { Err(format!("{name} must be a finite number (got {v})")) };
        fin("speed", self.velocity)?;
        fin("alpha", self.alpha)?;
        fin("sideslip", self.beta)?;
        fin("range start", self.range.from)?;
        fin("range end", self.range.to)?;
        fin("range step", self.range.step)?;
        if self.kind != PolarKind::List {
            let Range { from, to, step } = self.range;
            if step == 0.0 && from != to {
                return Err(format!("the range {from}:{to} needs a step other than 0"));
            }
            if step != 0.0 && ((to - from) / step).abs() > 10_000.0 {
                return Err(format!("the range {from}:{to}:{step} has more than 10000 points"));
            }
        }
        fin("fluid density", self.fluid.rho)?;
        fin("fluid viscosity", self.fluid.mu)?;
        fin("speed of sound", self.fluid.a)?;
        fin("wake length", self.wake_length)?;
        fin("wake ratio", self.wake_ratio)?;
        if let RefDims::Custom { area, span, chord } = self.reference {
            for (n, v) in [("reference area", area), ("reference span", span), ("reference chord", chord)] {
                fin(n, v)?;
                if v <= 0.0 {
                    return Err(format!("{n} must be positive"));
                }
            }
        }
        if let Some(i) = &self.inertia {
            for (n, v) in [("mass", i.mass), ("CoG x", i.cog.x), ("CoG y", i.cog.y), ("CoG z", i.cog.z), ("Ixx", i.ixx), ("Iyy", i.iyy), ("Izz", i.izz), ("Ixz", i.ixz)] {
                fin(n, v)?;
            }
            if i.mass < 0.0 {
                return Err("mass must not be negative".into());
            }
        }
        if let Some(h) = self.ground_height {
            fin("ground height", h)?;
        }
        for e in &self.extra_drag {
            fin(&format!("extra drag '{}' area", e.name), e.area)?;
            fin(&format!("extra drag '{}' CD", e.name), e.cd)?;
        }
        for (_, v) in &self.flaps {
            fin("flap deflection", *v)?;
        }
        for (_, g) in &self.gains {
            fin("control gain", *g)?;
        }
        for r in &self.ranges {
            fin("control range minimum", r.min)?;
            fin("control range maximum", r.max)?;
        }
        if !(self.fluid.rho > 0.0 && self.fluid.mu > 0.0) {
            return Err("fluid density and viscosity must be positive".into());
        }
        if !(self.wake_length > 0.0) || self.wake_panels == 0 || !(self.wake_ratio > 0.0) {
            return Err("wake length, ratio and panel count must be positive".into());
        }
        if self.free_wake > 0 {
            fin("free-wake tolerance", self.wake_tol)?;
            fin("free-wake relaxation", self.wake_relax)?;
            if self.wake_tol < 0.0 {
                return Err("free-wake tolerance must not be negative".into());
            }
            if !(self.wake_relax > 0.0 && self.wake_relax <= 1.0) {
                return Err(format!("free-wake relaxation must be in (0, 1] (got {})", self.wake_relax));
            }
            if self.wake_nseg < 2 {
                return Err(format!("free wake needs at least 2 segments per line (got {})", self.wake_nseg));
            }
        }
        if let Some(s) = self.unsupported().first() {
            return Err(if *s == Setting::PolarType {
                format!("{} does not support {}", self.method.short(), self.kind.label())
            } else {
                format!("{} does not support {} in {}", self.method.short(), s.label(), self.kind.label())
            });
        }
        let v_range = self.ranges.iter().find(|r| r.target == ControlTarget::Velocity);
        match self.kind {
            PolarKind::FixedSpeed | PolarKind::Sideslip if !(self.velocity > 0.0) => return Err("speed must be positive".into()),
            PolarKind::Control => match v_range {
                Some(r) if !(r.min > 0.0 && r.max > 0.0) => return Err(format!("T6 speed range must stay positive (from {} to {} m/s)", r.min, r.max)),
                None if !(self.velocity > 0.0) => return Err("speed must be positive".into()),
                _ => {}
            },
            PolarKind::FixedAlpha if self.range.values().iter().any(|v| *v <= 0.0) => return Err("speed range of a T4 polar must be positive".into()),
            PolarKind::TrimmedGlide => {
                let trim = self.elevator_trim.ok_or("trimmed glide requires an elevator wing and travel limits")?;
                fin("minimum elevator deflection", trim.min_deg)?;
                fin("maximum elevator deflection", trim.max_deg)?;
                if trim.min_deg >= trim.max_deg || trim.min_deg <= -90.0 || trim.max_deg >= 90.0 {
                    return Err("elevator limits must be increasing and within (-90, 90) deg".into());
                }
                if self.flaps.iter().any(|&((wing, _), deg)| wing == trim.wing && deg != 0.0) {
                    return Err("remove flap presets on the elevator wing; trimmed glide solves its absolute deflection".into());
                }
                if self.range.values().iter().any(|v| !v.is_finite() || *v <= 0.0) {
                    return Err("trimmed glide airspeeds must be finite and positive".into());
                }
            }
            PolarKind::List => {
                if self.list.is_empty() {
                    return Err("T8 polar needs a list of (alpha, beta, speed)".into());
                }
                for (k, &(a, b, v)) in self.list.iter().enumerate() {
                    if !(a.is_finite() && b.is_finite() && v.is_finite()) {
                        return Err(format!("T8 point {} has a non-finite value ({a}, {b}, {v})", k + 1));
                    }
                    if v <= 0.0 {
                        return Err(format!("T8 point {} needs a positive speed (got {v} m/s)", k + 1));
                    }
                }
            }
            _ => {}
        }
        if let Some(r) = self.ranges.iter().find(|r| r.target == ControlTarget::Mass) {
            if r.min < 0.0 || r.max < 0.0 {
                return Err("T6 mass range must not be negative".into());
            }
        }
        Ok(())
    }
}

