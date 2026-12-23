//! Complete AVL 3.52 data model: geometry, bodies, controls, design variables,
//! mass tables, run cases, trim constraints, and output result structures.

use foiley_core::Vec3;
use serde::{Deserialize, Serialize};

/// Symmetry plane flag matching AVL's `iYsym` / `iZsym` convention.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
pub enum SymFlag {
    /// No reflection (`0`)
    #[default]
    None = 0,
    /// Symmetric reflection (`+1`: ground plane for Z, symmetric image for Y)
    Symmetric = 1,
    /// Antisymmetric reflection (`-1`: free-surface/ceiling for Z, antisymmetric for Y)
    Antisymmetric = -1,
}

impl SymFlag {
    pub fn from_i32(v: i32) -> Self {
        match v.cmp(&0) {
            std::cmp::Ordering::Greater => SymFlag::Symmetric,
            std::cmp::Ordering::Less => SymFlag::Antisymmetric,
            std::cmp::Ordering::Equal => SymFlag::None,
        }
    }

    pub fn sign(self) -> f64 {
        match self {
            SymFlag::Symmetric => 1.0,
            SymFlag::Antisymmetric => -1.0,
            SymFlag::None => 0.0,
        }
    }
}

/// AVL 3-point parabolic section drag polar `CDCL CL1 CD1 CL2 CD2 CL3 CD3`.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
pub struct CdClPolar {
    pub cl: [f64; 3],
    pub cd: [f64; 3],
}

impl CdClPolar {
    /// The three points in order of lift, however the file lists them.
    pub fn new(points: [(f64, f64); 3]) -> Self {
        let mut p = points;
        p.sort_by(|a, b| a.0.total_cmp(&b.0));
        CdClPolar { cl: p.map(|q| q.0), cd: p.map(|q| q.1) }
    }

    /// Section drag: a parabola through the three points with its minimum at
    /// the middle one; beyond either outer point its tangent plus AVL's stall
    /// rise of 0.05 per (0.2 in CL)^2.
    pub fn eval(&self, cl: f64) -> f64 {
        let [cl1, cl2, cl3] = self.cl;
        let [cd1, cd2, cd3] = self.cd;
        if (cl2 - cl1).abs() < 1e-12 || (cl3 - cl2).abs() < 1e-12 {
            return cd2.max(0.0);
        }
        let (cl_end, cd_end) = if cl < cl2 { (cl1, cd1) } else { (cl3, cd3) };
        let k = (cd_end - cd2) / (cl_end - cl2).powi(2);
        let cd = if (cl1..=cl3).contains(&cl) {
            cd2 + k * (cl - cl2).powi(2)
        } else {
            let past = cl - cl_end;
            cd_end + 2.0 * k * (cl_end - cl2) * past + 0.05 * (past / 0.2).powi(2)
        };
        cd.max(0.0)
    }

    /// The polar a fraction `t` of the way from `self` to `other`.
    pub fn lerp(&self, other: &CdClPolar, t: f64) -> CdClPolar {
        let mix = |a: [f64; 3], b: [f64; 3]| std::array::from_fn(|k| a[k] + t * (b[k] - a[k]));
        CdClPolar { cl: mix(self.cl, other.cl), cd: mix(self.cd, other.cd) }
    }
}

/// Section airfoil camber source (`NACA`, `AFILE`, inline `AIRFOIL`, or flat).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub enum SectionFoil {
    Flat,
    Naca { code: String, x1: f64, x2: f64 },
    File { path: String, x1: f64, x2: f64 },
    /// Inline `(x, z)` coordinates (standard Selig/TE-LE-TE or camber pairs)
    Coords { pts: Vec<(f64, f64)>, x1: f64, x2: f64 },
}

/// One control surface contribution on a section (`CONTROL` keyword).
/// Multiple controls may coexist on the same section (e.g. flaperon + camber).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct ControlSpec {
    pub name: String,
    /// Deflection gain (deg surface deflection per unit control variable)
    pub gain: f64,
    /// Hinge x/c location (`>= 0`: trailing-edge flap; `< 0`: leading-edge flap at `|x_hinge|`)
    pub x_hinge: f64,
    /// Hinge axis direction vector (`0,0,0` => auto along spanwise hinge line)
    pub hinge_vec: Vec3,
    /// Sign of deflection on Y-duplicated image (`+1.0` elevator/flap, `-1.0` aileron)
    pub sgn_dup: f64,
}

/// Parametric camber/incidence design variable (`DESIGN` keyword).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct DesignVar {
    pub name: String,
    /// Local slope/camber perturbation weight (deg per unit design variable)
    pub weight: f64,
}

/// One spanwise defining station of an AVL lifting `SURFACE`.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct AvlSection {
    pub xle: f64,
    pub yle: f64,
    pub zle: f64,
    pub chord: f64,
    /// Section incidence angle in degrees, nose-up positive (turns the panel
    /// normals about the span; the geometry stays)
    pub ainc_deg: f64,
    /// Optional spanwise strip count and spacing to the next section
    pub nspan: Option<usize>,
    pub sspace: Option<f64>,
    /// Airfoil camber source
    pub foil: SectionFoil,
    /// Section lift-slope factor `CLaf` between 0 and 2 (default `1.0`; collocation at `0.25 + 0.5*CLaf` of the panel)
    pub claf: f64,
    /// Optional section-level `CDCL` drag polar (overrides surface-level `CDCL`)
    pub cdcl: Option<CdClPolar>,
    /// All control surfaces active at this section
    pub controls: Vec<ControlSpec>,
    /// All design variables active at this section
    pub designs: Vec<DesignVar>,
}

impl Default for AvlSection {
    fn default() -> Self {
        Self {
            xle: 0.0,
            yle: 0.0,
            zle: 0.0,
            chord: 1.0,
            ainc_deg: 0.0,
            nspan: None,
            sspace: None,
            foil: SectionFoil::Flat,
            claf: 1.0,
            cdcl: None,
            controls: Vec::new(),
            designs: Vec::new(),
        }
    }
}

/// Ordered geometric transform applied to a `SURFACE` or `BODY`.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
pub enum SurfaceTransform {
    Scale(Vec3),
    Translate(Vec3),
    AngleDeg(f64),
}

/// One AVL lifting `SURFACE`.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct AvlSurface {
    pub name: String,
    pub nchord: usize,
    pub cspace: f64,
    pub nspan: Option<usize>,
    pub sspace: Option<f64>,
    /// Component/index ID for vortex core regularization (`COMPONENT` / `INDEX`)
    pub component: usize,
    /// Optional `YDUPLICATE` mirror plane `y = y_dupl`
    pub y_duplicate: Option<f64>,
    /// Transforms in the order they apply: `SCALE`, then `TRANSLATE`, then `ANGLE`
    pub transforms: Vec<SurfaceTransform>,
    /// The surface sheds no wake: each strip's circulations add up to zero (`NOWAKE`)
    pub no_wake: bool,
    /// The surface feels neither the freestream nor the rotation rates, only
    /// the velocities induced on it (`NOALBE`)
    pub no_albe: bool,
    /// Exclude surface forces/moments from aircraft totals (`NOLOAD`)
    pub no_load: bool,
    /// Optional surface-level `CDCL` drag polar
    pub cdcl: Option<CdClPolar>,
    pub sections: Vec<AvlSection>,
}

impl Default for AvlSurface {
    fn default() -> Self {
        Self {
            name: "Surface".into(),
            nchord: 8,
            cspace: 1.0,
            nspan: None,
            sspace: None,
            component: 1,
            y_duplicate: None,
            transforms: Vec::new(),
            no_wake: false,
            no_albe: false,
            no_load: false,
            cdcl: None,
            sections: Vec::new(),
        }
    }
}

/// Slender axisymmetric fuselage / nacelle `BODY` modeled with source + doublet lines.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct AvlBody {
    pub name: String,
    pub nbody: usize,
    pub bspace: f64,
    pub y_duplicate: Option<f64>,
    pub transforms: Vec<SurfaceTransform>,
    /// Raw profile `(x, y_or_z)` points defining the body contour (`BFILE`)
    pub bfile: String,
    /// Resolved centerline stations `(x, radius)` sorted nose-to-tail
    pub profile: Vec<(f64, f64)>,
    /// Height of the centreline at each station of `profile`; empty for a straight body
    #[serde(default)]
    pub camber: Vec<f64>,
}

/// Complete AVL 3.52 aircraft definition (`.avl` file).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct AvlAircraft {
    pub name: String,
    /// Reference Mach number for Prandtl-Glauert compressibility (`0 <= M < 1`)
    pub mach: f64,
    pub iysym: SymFlag,
    pub izsym: SymFlag,
    pub zsym: f64,
    pub sref: f64,
    pub cref: f64,
    pub bref: f64,
    pub ref_xyz: Vec3,
    /// Default profile drag coefficient `CDp`
    pub cdp: f64,
    pub surfaces: Vec<AvlSurface>,
    pub bodies: Vec<AvlBody>,
    /// Airfoil coordinate lookup table loaded alongside `.avl` (`path -> [(x, z)]`)
    #[serde(default)]
    pub foil_files: std::collections::BTreeMap<String, Vec<(f64, f64)>>,
    /// Vortex core radius seen from other components, as fractions of the
    /// strip's chord and width; the larger one applies (`CORE`)
    #[serde(default = "default_core")]
    pub core: [f64; 2],
    /// Lines of the file that were not used, and values that were replaced
    #[serde(default)]
    pub warnings: Vec<String>,
}

/// AVL's vortex cores: two strip widths.
pub fn default_core() -> [f64; 2] {
    [0.0, 2.0]
}

impl Default for AvlAircraft {
    fn default() -> Self {
        Self {
            name: "Unnamed".into(),
            mach: 0.0,
            iysym: SymFlag::None,
            izsym: SymFlag::None,
            zsym: 0.0,
            sref: 1.0,
            cref: 1.0,
            bref: 1.0,
            ref_xyz: Vec3::ZERO,
            cdp: 0.0,
            surfaces: Vec::new(),
            bodies: Vec::new(),
            foil_files: std::collections::BTreeMap::new(),
            core: default_core(),
            warnings: Vec::new(),
        }
    }
}

/// One line item in an AVL `.mass` file.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct MassItem {
    pub name: String,
    pub mass: f64,
    pub xyz: Vec3,
    pub ixx: f64,
    pub iyy: f64,
    pub izz: f64,
    pub ixy: f64,
    pub ixz: f64,
    pub iyz: f64,
}

/// Complete AVL `.mass` file with unit scaling and lumped rigid-body inertia.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct MassModel {
    pub lunit: f64,
    pub munit: f64,
    pub tunit: f64,
    pub gravity: f64,
    pub density: f64,
    pub items: Vec<MassItem>,
    /// Lines of the file that were not used
    #[serde(default)]
    pub warnings: Vec<String>,
}

impl Default for MassModel {
    fn default() -> Self {
        Self {
            lunit: 1.0,
            munit: 1.0,
            tunit: 1.0,
            gravity: 9.80665,
            density: 1.225,
            items: Vec::new(),
            warnings: Vec::new(),
        }
    }
}

/// Lumped rigid-body mass & inertia tensor (in consistent SI units).
#[derive(Clone, Copy, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct LumpedMass {
    pub mass: f64,
    pub cog: Vec3,
    pub ixx: f64,
    pub iyy: f64,
    pub izz: f64,
    pub ixy: f64,
    pub ixz: f64,
    pub iyz: f64,
}

impl MassModel {
    /// Parallel-axis aggregation of all items into SI mass, CoG, and inertia tensor.
    /// Follows AVL's sign convention: `Ixy = +int(x y dm)`, `Ixz = +int(x z dm)`, `Iyz = +int(y z dm)`.
    pub fn lumped(&self) -> LumpedMass {
        let mut m_tot = 0.0;
        let mut r_sum = Vec3::ZERO;
        for it in &self.items {
            let m = it.mass * self.munit;
            let r = it.xyz * self.lunit;
            m_tot += m;
            r_sum += r * m;
        }
        if m_tot <= 0.0 {
            return LumpedMass::default();
        }
        let cog = r_sum / m_tot;
        let i_scale = self.munit * self.lunit * self.lunit;
        let (mut ixx, mut iyy, mut izz, mut ixy, mut ixz, mut iyz) = (0.0, 0.0, 0.0, 0.0, 0.0, 0.0);
        for it in &self.items {
            let m = it.mass * self.munit;
            let d = it.xyz * self.lunit - cog;
            ixx += it.ixx * i_scale + m * (d.y * d.y + d.z * d.z);
            iyy += it.iyy * i_scale + m * (d.x * d.x + d.z * d.z);
            izz += it.izz * i_scale + m * (d.x * d.x + d.y * d.y);
            ixy += it.ixy * i_scale + m * d.x * d.y;
            ixz += it.ixz * i_scale + m * d.x * d.z;
            iyz += it.iyz * i_scale + m * d.y * d.z;
        }
        LumpedMass { mass: m_tot, cog, ixx, iyy, izz, ixy, ixz, iyz }
    }
}

/// Free variable in an AVL `OPER` trim/constraint specification.
#[derive(Clone, Debug, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub enum TrimVar {
    Alpha,
    Beta,
    /// Dimensionless roll rate `p b / (2 V)`
    Pb2V,
    /// Dimensionless pitch rate `q c / (2 V)`
    Qc2V,
    /// Dimensionless yaw rate `r b / (2 V)`
    Rb2V,
    /// Named control surface deflection (degrees)
    Control(String),
}

/// Target constraint paired with a `TrimVar` in an AVL `OPER` run case.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
pub enum TrimConstraint {
    AlphaDeg(f64),
    BetaDeg(f64),
    Pb2V(f64),
    Qc2V(f64),
    Rb2V(f64),
    Cl(f64),
    Cy(f64),
    /// Roll moment coefficient `Cl_mom`
    Crm(f64),
    /// Pitch moment coefficient `Cm`
    Cm(f64),
    /// Yaw moment coefficient `Cn`
    Cn(f64),
    /// Direct control deflection (degrees)
    ControlDeg(f64),
}

/// One AVL `.run` case specification.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct RunCase {
    pub name: String,
    pub alpha_deg: f64,
    pub beta_deg: f64,
    pub pb2v: f64,
    pub qc2v: f64,
    pub rb2v: f64,
    pub mach: f64,
    /// Airspeed in m/s; 0 when it was not given
    pub velocity: f64,
    pub density: f64,
    pub gravity: f64,
    pub mass: f64,
    /// Centre of gravity in the length unit of the geometry
    pub cog: Vec3,
    /// Metres per length unit of the geometry (`Lunit` of the `.mass` file)
    #[serde(default = "one")]
    pub lunit: f64,
    pub bank_deg: f64,
    /// Pitch of the body axes; `None` for level flight at the case's angle of attack
    pub elevation_deg: Option<f64>,
    pub heading_deg: f64,
    pub cdp: f64,
    /// Viscous additions to `[CL_a, CL_u, CM_a, CM_u]` in the flight dynamics
    #[serde(default)]
    pub visc: [f64; 4],
    /// Control deflections by name (degrees)
    pub controls: Vec<(String, f64)>,
    /// Design variable values by name
    pub designs: Vec<(String, f64)>,
    /// Variable -> Constraint pairings (e.g. `Alpha -> Cl(0.5)`, `Control("elevator") -> Cm(0.0)`)
    pub constraints: Vec<(TrimVar, TrimConstraint)>,
    /// Optional inertia override from `.run` / `.mass`
    pub inertia: Option<LumpedMass>,
    /// If true, enforce steady level/banked flight speed `L = m g / cos(bank)` and turn rates
    pub trim_flight_state: bool,
}

fn one() -> f64 {
    1.0
}

impl Default for RunCase {
    fn default() -> Self {
        Self {
            name: "Run case 1".into(),
            alpha_deg: 0.0,
            beta_deg: 0.0,
            pb2v: 0.0,
            qc2v: 0.0,
            rb2v: 0.0,
            mach: 0.0,
            velocity: 0.0,
            density: 1.225,
            gravity: 9.80665,
            mass: 1.0,
            cog: Vec3::ZERO,
            lunit: 1.0,
            bank_deg: 0.0,
            elevation_deg: None,
            heading_deg: 0.0,
            cdp: 0.0,
            visc: [0.0; 4],
            controls: Vec::new(),
            designs: Vec::new(),
            constraints: Vec::new(),
            inertia: None,
            trim_flight_state: false,
        }
    }
}
