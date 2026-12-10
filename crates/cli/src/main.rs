//! `foiley` - the one Foiley binary: command-line interface, XFoil script
//! mode and Foiley Studio (`foiley studio`, see `launch.rs`).
//!
//! Run `foiley --help` or `foiley <command> --help` for every option.
//! Without a command and with a script piped on stdin, Foiley behaves
//! exactly like XFoil (existing XFoil batch scripts run unchanged).

#[global_allocator]
static GLOBAL: mimalloc::MiMalloc = mimalloc::MiMalloc;

#[cfg(feature = "gui")]
mod launch;
mod legacy;
mod progress_ui;
#[cfg(feature = "snap")]
mod snap;

use clap::{Args, Parser, Subcommand, ValueEnum};
use foiley_app::{auto, JobKind, JobManager, JobOutput, Project};
use foiley_core::atmosphere::{isa, Fluid};
use foiley_core::Vec3;
use foiley_foil::analysis::PolarType;
use foiley_foil::batch::BatchCase;
use foiley_foil::foil::Paneling;
use foiley_foil::{AnalysisSettings, Foil, FoilPolar, Sweep};
use foiley_foil::gen::naca;
use foiley_plane::analysis::{ElevatorTrim, Method, PolarKind, Range, RefDims};
use foiley_plane::geom::Inertia;
use foiley_plane::{Plane, PlanePolar, PlanePolarDef};
use progress_ui::Ui;
use std::ffi::OsString;
use std::io::IsTerminal;
use std::path::{Path, PathBuf};

#[derive(Parser)]
#[command(name = "foiley", version, about = "Foiley: airfoil, wing and plane analysis (XFoil 2D, LLT/VLM/panel 3D, stability)", long_about = None)]
struct Cli {
    /// compute threads (0 = all cores but one)
    #[arg(long, global = true, default_value_t = 0)]
    threads: usize,
    /// only print warnings and errors on stderr
    #[arg(short, long, global = true)]
    quiet: bool,
    /// print per-point solver details
    #[arg(short, long, global = true)]
    verbose: bool,
    /// machine-readable progress events (JSON lines on stderr)
    #[arg(long, global = true)]
    json_progress: bool,
    #[command(subcommand)]
    cmd: Option<Cmd>,
}

#[derive(Subcommand)]
// parsed once per run: the variant sizes do not matter
#[allow(clippy::large_enum_variant)]
enum Cmd {
    /// XFoil-compatible menu mode (reads XFoil commands from stdin)
    Xfoil {
        /// airfoil file to load first
        file: Option<String>,
    },
    /// AVL 3.52 compatible vortex-lattice, trim, stability & 12-state dynamics engine
    Avl {
        /// aircraft geometry (.avl, .foiley, or plane XML) to load first
        file: Option<PathBuf>,
        /// mass file (.mass) to load
        #[arg(long)]
        mass: Option<PathBuf>,
        /// run-case file (.run) to load
        #[arg(long)]
        run: Option<PathBuf>,
        /// run one-shot non-interactive trim/analysis and print FT+ST+HM+VM+EIG (or JSON with --json)
        #[arg(long)]
        exec: bool,
        /// emit full AVL solution, derivatives, and 12-state dynamics as JSON (with --exec)
        #[arg(long)]
        json: bool,
    },
    /// 2D airfoil tools and analyses
    #[command(subcommand)]
    Foil(FoilCmd),
    /// 3D wing / plane analyses
    #[command(subcommand)]
    Plane(PlaneCmd),
    /// Propeller / rotor design (QMIL), motor-prop analysis (QPROP) & acoustics (XROTOR)
    Prop {
        /// number of blades
        #[arg(long, default_value_t = 2)]
        blades: usize,
        /// rotor radius (m)
        #[arg(long, default_value_t = 0.127)]
        radius: f64,
        /// design airspeed (m/s)
        #[arg(long, default_value_t = 16.0)]
        velocity: f64,
        /// design RPM
        #[arg(long, default_value_t = 9000.0)]
        rpm: f64,
        /// target thrust for QMIL blade design (N)
        #[arg(long, default_value_t = 6.0)]
        thrust: f64,
        /// optional electric motor Kv (RPM/V) for coupled QPROP run
        #[arg(long)]
        kv: Option<f64>,
        /// battery voltage (V) when --kv is set
        #[arg(long, default_value_t = 11.1)]
        voltage: f64,
        /// throttle [0..1] when --kv is set
        #[arg(long, default_value_t = 0.85)]
        throttle: f64,
        /// output JSON
        #[arg(long)]
        json: bool,
    },
    /// Persistent zero-startup JSON-Lines RPC daemon (reads JSON requests on stdin, writes JSON responses on stdout)
    Serve,
    /// Run a JSON job script (see `foiley run --help`)
    Run {
        /// job script: {"project": .., "steps": [..], "save": ..}
        script: PathBuf,
    },
    /// Show (and optionally convert) a project: .foiley, xflr5 .xfl, flow5 .fl5 or .plr polars
    Project {
        file: PathBuf,
        /// save as a Foiley project
        #[arg(long)]
        save: Option<PathBuf>,
    },
    /// Open Foiley Studio, the graphical interface (also `foiley <file>`, or start foiley from the desktop)
    #[cfg(feature = "gui")]
    #[command(visible_alias = "gui")]
    Studio {
        /// files to open: .foiley project, xflr5 .xfl / flow5 .fl5 project, .plr polars, plane XML, AVL geometry, foil .dat
        files: Vec<PathBuf>,
        /// module to start in
        #[arg(long, value_enum)]
        module: Option<StudioModule>,
        /// start a 3D panel analysis of the first plane right away
        #[arg(long)]
        run: bool,
    },
    /// Capture Foiley Studio images and motion traces without opening a window
    #[cfg(feature = "snap")]
    Snap(snap::SnapArgs),
}

#[cfg(feature = "gui")]
#[derive(Clone, Copy, ValueEnum)]
enum StudioModule {
    /// foil design
    Foil,
    /// 2D analysis
    #[value(name = "2d")]
    Analysis2d,
    /// plane design
    Plane,
    /// 3D analysis
    #[value(name = "3d")]
    Analysis3d,
    /// stability
    Stability,
}

#[cfg(feature = "gui")]
impl From<StudioModule> for foiley_gui::Module {
    fn from(m: StudioModule) -> Self {
        match m {
            StudioModule::Foil => Self::FoilDesign,
            StudioModule::Analysis2d => Self::FoilAnalysis,
            StudioModule::Plane => Self::PlaneDesign,
            StudioModule::Analysis3d => Self::PlaneAnalysis,
            StudioModule::Stability => Self::Stability,
        }
    }
}

#[derive(Clone, Copy, ValueEnum, PartialEq)]
enum Format {
    Table,
    Csv,
    Json,
    /// XFoil polar text format (2D polars only)
    Xfoil,
}

#[derive(Args, Clone)]
struct Out {
    /// output file (default: stdout)
    #[arg(short, long)]
    out: Option<PathBuf>,
    /// output format
    #[arg(short, long, value_enum, default_value_t = Format::Table)]
    format: Format,
}

impl FoilSrc {
    /// The foil argument when it names a file on disk (an input to protect).
    fn foil_file(&self) -> Option<PathBuf> {
        let p = PathBuf::from(&self.foil);
        p.is_file().then_some(p)
    }
}

#[derive(Args, Clone)]
struct FoilSrc {
    /// airfoil: a .dat file, "NACA 2412" / "naca4412", or a foil name in --project
    foil: String,
    /// project file to look the foil up in
    #[arg(long)]
    project: Option<PathBuf>,
}

#[derive(Args, Clone)]
struct XfoilOpts {
    /// Reynolds number (type 2: Re*sqrt(CL); type 3: Re*CL)
    #[arg(long, default_value_t = 1e6)]
    re: f64,
    /// Mach number
    #[arg(long, default_value_t = 0.0)]
    mach: f64,
    /// e^N transition criterion (9 = wind tunnel, 11-12 = quiet free air, 4-6 = turbulent)
    #[arg(long, default_value_t = 9.0)]
    ncrit: f64,
    /// Bottom Ncrit (defaults to --ncrit on both surfaces)
    #[arg(long)]
    ncrit_bot: Option<f64>,
    #[command(flatten)]
    solver: SolverOpts,
}

impl XfoilOpts {
    fn settings(&self) -> Result<AnalysisSettings, String> {
        Ok(AnalysisSettings { re: self.re, mach: self.mach, ncrit: self.ncrit, ncrit_bot: self.ncrit_bot, ..self.solver.settings()? })
    }
}

#[derive(Args, Clone)]
struct SolverOpts {
    /// Wake length in chord lengths (1..20)
    #[arg(long, default_value_t = 1.0)]
    wake_length: f64,
    /// Wake inverse dissipation-length factor (VPAR LAG's third constant)
    #[arg(long, default_value_t = 0.9)]
    wake_dissipation: f64,
    /// forced transition x/c "top,bottom" (1 = free transition)
    #[arg(long, default_value = "1,1")]
    xtr: String,
    /// inviscid analysis (no boundary layer)
    #[arg(long)]
    inviscid: bool,
    /// Newton iteration limit per point
    #[arg(long, default_value_t = 100)]
    iter: usize,
    /// number of panel nodes (XFoil PANGEN, max 364)
    #[arg(long, default_value_t = 160)]
    panels: usize,
    /// solve on the foil's own coordinates (XFoil LOAD + PCOP) instead of PANGEN
    #[arg(long)]
    keep_nodes: bool,
    /// do not try to recover unconverged points
    #[arg(long)]
    no_recover: bool,
    /// march in the given order instead of outwards from zero lift
    #[arg(long)]
    no_from_zero: bool,
    /// single-threaded sweep (bit-identical to XFoil's own sequence)
    #[arg(long)]
    sequential: bool,
}

impl SolverOpts {
    fn settings(&self) -> Result<AnalysisSettings, String> {
        let x = parse_list(&self.xtr)?;
        if x.len() != 2 {
            return Err("--xtr needs two values: top,bottom".into());
        }
        Ok(AnalysisSettings {
            wake_length: self.wake_length,
            wake_dissipation: self.wake_dissipation,
            xtr_top: x[0],
            xtr_bot: x[1],
            viscous: !self.inviscid,
            max_iter: self.iter,
            paneling: if self.keep_nodes { foiley_foil::foil::NodeInput::Preserve } else { foiley_foil::foil::NodeInput::Pangen(Paneling { panels: self.panels, ..Default::default() }) },
            recover: !self.no_recover,
            from_zero: !self.no_from_zero,
            parallel: !self.sequential,
            ..Default::default()
        })
    }
}

#[derive(Subcommand)]
enum FoilCmd {
    /// Geometric properties of one or more foils
    Info {
        foils: Vec<String>,
        #[arg(long)]
        project: Option<PathBuf>,
    },
    /// Polar: sweep alpha, CL, Re (type 4) or flap angle (type 6)
    Polar {
        #[command(flatten)]
        src: FoilSrc,
        #[command(flatten)]
        x: XfoilOpts,
        /// polar type: 1 fixed speed, 2 fixed lift, 3 rubber chord, 4 fixed alpha (sweep Re), 6 flap sweep
        #[arg(long = "type", default_value_t = 1)]
        ptype: u8,
        /// alpha sweep "from:to:step" (degrees) or list "0,2,4"
        #[arg(long, allow_hyphen_values = true)]
        alpha: Option<String>,
        /// CL sweep "from:to:step"
        #[arg(long, allow_hyphen_values = true)]
        cl: Option<String>,
        /// Re sweep "from:to:step" (type 4)
        #[arg(long)]
        re_sweep: Option<String>,
        /// flap-angle sweep "from:to:step" (type 6)
        #[arg(long, allow_hyphen_values = true)]
        flap_sweep: Option<String>,
        /// fixed alpha for type 4 / 6
        #[arg(long, default_value_t = 0.0, allow_hyphen_values = true)]
        at_alpha: f64,
        /// flap hinge "x/c,y/t" for type 6
        #[arg(long, default_value = "0.75,0.5")]
        hinge: String,
        /// also write every polar point's Cp and boundary layer to DIR/point_a+005.00.json (`foil point -f json` format)
        #[arg(long, value_name = "DIR")]
        details: Option<PathBuf>,
        #[command(flatten)]
        out: Out,
    },
    /// Single operating point with Cp and boundary-layer distributions
    Point {
        #[command(flatten)]
        src: FoilSrc,
        #[command(flatten)]
        x: XfoilOpts,
        #[arg(long, allow_hyphen_values = true)]
        alpha: Option<f64>,
        #[arg(long, allow_hyphen_values = true)]
        cl: Option<f64>,
        #[command(flatten)]
        out: Out,
    },
    /// Polar mesh: foils x Re x Mach x Ncrit, in parallel
    Batch {
        /// foils (files, NACA codes or project names)
        foils: Vec<String>,
        #[arg(long)]
        project: Option<PathBuf>,
        /// Reynolds numbers: list "1e5,2e5" or geometric "from:to:count"
        #[arg(long, default_value = "1e5:1e6:6")]
        re: String,
        #[arg(long, default_value = "0")]
        mach: String,
        #[arg(long, default_value = "9")]
        ncrit: String,
        #[arg(long, default_value = "-6:16:0.5", allow_hyphen_values = true)]
        alpha: String,
        #[command(flatten)]
        x: SolverOpts,
        /// directory for one CSV per polar
        #[arg(long)]
        out_dir: Option<PathBuf>,
        /// add the polars to this project file (created if missing)
        #[arg(long)]
        save: Option<PathBuf>,
    },
    /// Shape optimisation (MOPSO particle swarm or genetic algorithm; Hicks-Henne bumps or CST weights)
    Optimize {
        #[command(flatten)]
        src: FoilSrc,
        #[command(flatten)]
        x: XfoilOpts,
        /// design angle of attack, degrees (single-point mode)
        #[arg(long, default_value_t = 2.0, allow_hyphen_values = true)]
        alpha: f64,
        /// objectives "cl/cd:max,cd:min,cl:0.6[:tol],cm:0,cpmin:max" (single-point mode)
        #[arg(long, default_value = "cl/cd:max")]
        objectives: String,
        /// multi-point operating row "[label:]Re:CL[:min|max-orig|<=CD|=CD[:weight]]" (repeatable)
        #[arg(long = "op", allow_hyphen_values = true)]
        op: Vec<String>,
        /// populate slow/cruise/fast operating points from a 3D polar in --project (name, "Plane/Polar", or "auto" = latest polar with strips)
        #[arg(long)]
        from_3d_polar: Option<String>,
        /// wing index in the plane (0 = first wing, usually main wing) for --from-3d-polar
        #[arg(long, default_value_t = 0)]
        wing: usize,
        /// span station for --from-3d-polar: metres (e.g. "0.72") or semi-span percent (e.g. "45%")
        #[arg(long, allow_hyphen_values = true)]
        station: Option<String>,
        /// minimum thickness at spar "x/c,min_tc" (e.g. "0.30,0.115" or "0.30,11.5%")
        #[arg(long)]
        spar: Option<String>,
        /// mopso or ga
        #[arg(long, default_value = "mopso")]
        algorithm: String,
        #[arg(long, default_value_t = 12)]
        population: usize,
        #[arg(long, default_value_t = 25)]
        iterations: usize,
        /// shape variables: hh (Hicks-Henne bumps) or cst (CST weight changes)
        #[arg(long, default_value = "hh")]
        shape: String,
        /// Hicks-Henne bumps per surface
        #[arg(long, default_value_t = 3)]
        bumps: usize,
        /// max bump amplitude, fraction of chord
        #[arg(long, default_value_t = 0.01)]
        amplitude: f64,
        /// CST order (order + 1 weights per surface)
        #[arg(long, default_value_t = 5)]
        cst_order: usize,
        /// largest change of a CST weight
        #[arg(long, default_value_t = 0.05)]
        cst_delta: f64,
        /// also optimise a TE flap angle "min,max" (deg)
        #[arg(long, allow_hyphen_values = true)]
        flap: Option<String>,
        #[arg(long, default_value_t = 1)]
        seed: u64,
        /// custom name for the optimised foil
        #[arg(long)]
        name: Option<String>,
        /// add the optimised foil to this project file (created if missing)
        #[arg(long)]
        save: Option<PathBuf>,
        /// output .dat of the best design
        #[arg(short, long)]
        out: Option<PathBuf>,
        /// CSV of the Pareto set
        #[arg(long)]
        pareto: Option<PathBuf>,
    },
    /// Inverse design: modify the surface-speed distribution, solve for the foil
    Inverse {
        #[command(flatten)]
        src: FoilSrc,
        /// design angle of attack, degrees
        #[arg(long, default_value_t = 2.0, allow_hyphen_values = true)]
        alpha: f64,
        /// mixed (QDES, one segment) or full (MDES, whole surface)
        #[arg(long, default_value = "mixed")]
        mode: String,
        /// segment "upper|lower,x_from,x_to"
        #[arg(long)]
        segment: String,
        /// multiply the speed in the segment by this factor
        #[arg(long)]
        scale: Option<f64>,
        /// add a bump of this amplitude (Q/Vinf) in the segment
        #[arg(long, allow_hyphen_values = true)]
        bump: Option<f64>,
        /// smooth the speed in the segment
        #[arg(long)]
        smooth: bool,
        #[arg(long, default_value_t = 10)]
        iterations: usize,
        /// write the speed distributions (before/after) as CSV
        #[arg(long)]
        speed_csv: Option<PathBuf>,
        #[arg(short, long)]
        out: Option<PathBuf>,
    },
    /// Generate a foil (NACA families, CST, PARSEC, Karman-Trefftz, cambered plate) and write it as .dat
    #[command(visible_alias = "gen")]
    Generate {
        #[command(subcommand)]
        family: GenFamily,
        /// foil name (default: the NACA designation, or the family)
        #[arg(long, global = true)]
        name: Option<String>,
        /// add the foil to this project file (created if missing)
        #[arg(long, global = true)]
        save: Option<PathBuf>,
        /// output .dat (default: stdout)
        #[arg(short, long, global = true)]
        out: Option<PathBuf>,
    },
    /// Fit CST weights to a foil; print them (or the recipe as JSON) and the fit error
    FitCst {
        #[command(flatten)]
        src: FoilSrc,
        /// CST order (order + 1 weights per surface)
        #[arg(long, default_value_t = 8)]
        order: usize,
        /// print the recipe as JSON (for `foil generate cst --json`)
        #[arg(long)]
        json: bool,
        /// write the CST foil as .dat
        #[arg(short, long)]
        out: Option<PathBuf>,
    },
    /// Modify a foil (XFoil GDES operations) and write it as .dat
    Design {
        #[command(flatten)]
        src: FoilSrc,
        /// trailing-edge flap "x/c,y/t,deg" (+ = down)
        #[arg(long, allow_hyphen_values = true)]
        flap: Option<String>,
        /// trailing-edge gap "gap[,blend]" (chord fractions)
        #[arg(long)]
        te_gap: Option<String>,
        /// leading-edge radius scale "factor[,blend]"
        #[arg(long)]
        le_radius: Option<String>,
        /// set max thickness (chord fraction)
        #[arg(long)]
        thickness: Option<f64>,
        /// set max camber (chord fraction)
        #[arg(long, allow_hyphen_values = true)]
        camber: Option<f64>,
        /// move max thickness / camber to "xt,xc"
        #[arg(long)]
        high_points: Option<String>,
        /// repanel with N nodes
        #[arg(long)]
        repanel: Option<usize>,
        /// de-rotate and scale to unit chord
        #[arg(long)]
        normalize: bool,
        /// interpolate with another foil "FOIL,fraction"
        #[arg(long)]
        mix: Option<String>,
        /// new name
        #[arg(long)]
        name: Option<String>,
        /// output .dat (default: stdout)
        #[arg(short, long)]
        out: Option<PathBuf>,
    },
}

#[derive(Subcommand)]
enum GenFamily {
    /// NACA 4/5-digit, 4-digit modified, 16-, 6- or 6A-series, e.g. "23112", "0012-64", "16-212", "64(2)-415", "63-412 a=0.5", "64A010", "2412 closed TE"
    Naca { designation: String },
    /// Kulfan CST: weights A0..An per surface (lower ones negative)
    Cst {
        /// upper weights "a0,a1,..."
        #[arg(long, allow_hyphen_values = true)]
        upper: Option<String>,
        /// lower weights "a0,a1,..." (same count)
        #[arg(long, allow_hyphen_values = true)]
        lower: Option<String>,
        /// trailing-edge y of the upper and lower surface "yu,yl"
        #[arg(long, allow_hyphen_values = true)]
        te: Option<String>,
        /// class-function exponents "N1,N2" (0.5,1 for a round nose)
        #[arg(long)]
        class: Option<String>,
        /// read the whole recipe from a JSON file (as `foil fit-cst --json` prints)
        #[arg(long)]
        json: Option<PathBuf>,
    },
    /// Sobieczky PARSEC (defaults close to NACA 0012)
    Parsec {
        /// leading-edge radius
        #[arg(long)]
        rle: Option<f64>,
        /// upper crest "x,z,z''"
        #[arg(long, allow_hyphen_values = true)]
        upper: Option<String>,
        /// lower crest "x,z,z''"
        #[arg(long, allow_hyphen_values = true)]
        lower: Option<String>,
        /// trailing edge "z,thickness,direction_deg,wedge_deg" (direction positive below the chord line)
        #[arg(long, allow_hyphen_values = true)]
        te: Option<String>,
    },
    /// Karman-Trefftz (Joukowsky with a finite trailing-edge angle)
    Kt {
        /// leftward offset of the circle centre (thickness)
        #[arg(long, default_value_t = 0.08)]
        x_center: f64,
        /// upward offset of the circle centre (camber)
        #[arg(long, default_value_t = 0.08, allow_hyphen_values = true)]
        y_center: f64,
        /// trailing-edge angle, degrees (0 = Joukowsky)
        #[arg(long, default_value_t = 10.0)]
        te_angle: f64,
        /// also print the exact inviscid CL and Cm at these angles "a1,a2,..." (deg)
        #[arg(long, allow_hyphen_values = true)]
        exact: Option<String>,
    },
    /// Constant-thickness cambered plate with round edges
    Plate {
        /// thickness / chord
        #[arg(long, default_value_t = 0.02)]
        thickness: f64,
        /// maximum camber / chord
        #[arg(long, default_value_t = 0.04, allow_hyphen_values = true)]
        camber: f64,
        /// arc (circular arc) or parabolic
        #[arg(long, default_value = "arc")]
        kind: String,
        /// position of maximum camber (parabolic only)
        #[arg(long, default_value_t = 0.5)]
        x_camber: f64,
        /// trailing edge: square (blunt, cut square to the plate; XFoil can analyse it) or round (geometry only)
        #[arg(long, default_value = "square")]
        te: String,
    },
}

/// The recipe a `foil generate` command describes.
fn gen_recipe(family: &GenFamily) -> Result<foiley_foil::Recipe, String> {
    use foiley_foil::gen::{cst::Cst, kt::KarmanTrefftz, parsec::Parsec, plate, Recipe};
    let three = |s: &Option<String>, what: &str, n: usize| -> Result<Option<Vec<f64>>, String> {
        match s {
            None => Ok(None),
            Some(t) => {
                let v = parse_list(t)?;
                if v.len() != n {
                    return Err(format!("{what} needs {n} numbers"));
                }
                Ok(Some(v))
            }
        }
    };
    Ok(match family {
        GenFamily::Naca { designation } => Recipe::Naca { designation: designation.clone() },
        GenFamily::Cst { upper, lower, te, class, json } => {
            if let Some(path) = json {
                let text = std::fs::read_to_string(path).map_err(|e| format!("{}: {e}", path.display()))?;
                let v: serde_json::Value = serde_json::from_str(&text).map_err(|e| format!("{}: {e}", path.display()))?;
                // a recipe with a "family" tag must be a CST recipe; untagged
                // input is read as bare CST weights
                return if v.get("family").is_some() {
                    match serde_json::from_value::<Recipe>(v) {
                        Ok(r @ Recipe::Cst(_)) => Ok(r),
                        Ok(_) => Err(format!("{}: not a CST recipe", path.display())),
                        Err(e) => Err(format!("{}: {e}", path.display())),
                    }
                } else {
                    serde_json::from_value::<Cst>(v).map(Recipe::Cst).map_err(|e| format!("{}: {e}", path.display()))
                };
            }
            let mut c = Cst::default();
            if let Some(u) = upper {
                c.upper = parse_list(u)?;
            }
            if let Some(l) = lower {
                c.lower = parse_list(l)?;
            }
            if let Some(v) = three(te, "--te", 2)? {
                (c.te_upper, c.te_lower) = (v[0], v[1]);
            }
            if let Some(v) = three(class, "--class", 2)? {
                (c.n1, c.n2) = (v[0], v[1]);
            }
            Recipe::Cst(c)
        }
        GenFamily::Parsec { rle, upper, lower, te } => {
            let mut p = Parsec::default();
            if let Some(r) = rle {
                p.r_le = *r;
            }
            if let Some(v) = three(upper, "--upper", 3)? {
                (p.x_up, p.z_up, p.zxx_up) = (v[0], v[1], v[2]);
            }
            if let Some(v) = three(lower, "--lower", 3)? {
                (p.x_lo, p.z_lo, p.zxx_lo) = (v[0], v[1], v[2]);
            }
            if let Some(v) = three(te, "--te", 4)? {
                (p.z_te, p.dz_te, p.alpha_te, p.beta_te) = (v[0], v[1], v[2], v[3]);
            }
            Recipe::Parsec(p)
        }
        GenFamily::Kt { x_center, y_center, te_angle, .. } => Recipe::KarmanTrefftz(KarmanTrefftz { x_center: *x_center, y_center: *y_center, te_angle: *te_angle }),
        GenFamily::Plate { thickness, camber, kind, x_camber, te } => Recipe::Plate(plate::Plate {
            trailing_edge: match te.to_lowercase().as_str() {
                "square" | "blunt" => plate::PlateEdge::Square,
                "round" => plate::PlateEdge::Round,
                o => return Err(format!("--te must be square or round, not '{o}'")),
            },
            thickness: *thickness,
            camber: *camber,
            x_camber: *x_camber,
            kind: match kind.to_lowercase().as_str() {
                "arc" | "circular" | "circular-arc" => plate::PlateCamber::CircularArc,
                "parabolic" | "parabola" => plate::PlateCamber::Parabolic,
                o => return Err(format!("--kind must be arc or parabolic, not '{o}'")),
            },
        }),
    })
}

/// Whether two paths name the same file.  Existing files are compared by
/// identity (hard links, junctions and links included); otherwise by path,
/// a new file through its existing parent directory.
fn same_file(a: &Path, b: &Path) -> bool {
    if same_file::is_same_file(a, b).unwrap_or(false) {
        return true;
    }
    let full = |p: &Path| -> PathBuf {
        if let Ok(c) = std::fs::canonicalize(p) {
            return c;
        }
        let parent = p.parent().filter(|d| !d.as_os_str().is_empty()).unwrap_or(Path::new("."));
        match (std::fs::canonicalize(parent), p.file_name()) {
            (Ok(d), Some(n)) => d.join(n),
            _ => std::path::absolute(p).unwrap_or_else(|_| p.to_path_buf()),
        }
    };
    let (a, b) = (full(a), full(b));
    if cfg!(windows) {
        a.to_string_lossy().to_lowercase() == b.to_string_lossy().to_lowercase()
    } else {
        a == b
    }
}

/// A device or pipe rather than a file: `NUL`, `NUL:`, `CON` (on Windows,
/// the bare reserved names; Windows 11 treats `nul.dat` as a file) or
/// anything on disk that is neither a file nor a directory (`/dev/null`).
fn is_device(path: &Path) -> bool {
    let reserved = cfg!(windows)
        && path.file_name().map(|n| n.to_string_lossy().trim_end_matches(':').to_ascii_uppercase()).is_some_and(|n| {
            matches!(n.as_str(), "NUL" | "CON" | "PRN" | "AUX") || ((n.starts_with("COM") || n.starts_with("LPT")) && n.len() == 4 && n.as_bytes()[3].is_ascii_digit())
        });
    reserved || std::fs::metadata(path).is_ok_and(|m| !m.is_file() && !m.is_dir())
}

/// Refuse outputs that are an input file or each other (checked again by
/// [`publish`] when each is written).  Devices are not files: two outputs
/// to `NUL` are fine.
fn guard_paths(outputs: &[&Option<PathBuf>], inputs: &[&Option<PathBuf>]) -> Result<(), String> {
    let outs: Vec<&PathBuf> = outputs.iter().filter_map(|p| p.as_ref()).filter(|p| !is_device(p)).collect();
    for (i, o) in outs.iter().enumerate() {
        for p in inputs.iter().filter_map(|p| p.as_ref()) {
            if same_file(o, p) {
                return Err(format!("the output {} is the input file {}: it would be overwritten", o.display(), p.display()));
            }
        }
        for q in &outs[i + 1..] {
            if same_file(o, q) {
                return Err(format!("two outputs name the same file: {} and {}", o.display(), q.display()));
            }
        }
    }
    Ok(())
}

/// Preflight an output file destination before starting a long computation:
/// check device permissions, reject directories, and ensure the parent exists.
fn preflight_output(path: &Path, allow_device: bool) -> Result<(), String> {
    if is_device(path) {
        return if allow_device {
            Ok(())
        } else {
            Err(format!("{}: cannot write a project file to a device", path.display()))
        };
    }
    if path.file_name().is_none() {
        return Err(format!("{}: not a file name", path.display()));
    }
    if path.is_dir() {
        return Err(format!("{}: is a directory", path.display()));
    }
    let parent = path.parent().filter(|p| !p.as_os_str().is_empty()).unwrap_or(Path::new("."));
    if !parent.is_dir() {
        return Err(format!("{}: parent directory '{}' does not exist", path.display(), parent.display()));
    }
    Ok(())
}

/// Write a file through an exclusively created temporary sibling and a rename,
/// after checking again that it is none of `protected`: a link or junction
/// created while the command ran, or a hard link, cannot redirect it onto an input.
fn publish(path: &Path, bytes: &[u8], protected: &[&Option<PathBuf>]) -> Result<(), String> {
    use std::io::Write;
    use std::sync::atomic::{AtomicU64, Ordering};
    static TMP_SEQ: AtomicU64 = AtomicU64::new(0);

    // a device or pipe (NUL, /dev/null, /dev/stdout) holds no file to
    // overwrite and cannot be replaced by a rename: write to it directly
    if is_device(path) {
        return std::fs::write(path, bytes).map_err(|e| format!("{}: {e}", path.display()));
    }
    for p in protected.iter().filter_map(|p| p.as_ref()) {
        if same_file(path, p) {
            return Err(format!("the output {} is the input file {}: it would be overwritten", path.display(), p.display()));
        }
    }
    let name = path.file_name().ok_or_else(|| format!("{}: not a file name", path.display()))?.to_string_lossy();
    let dir = path.parent().filter(|d| !d.as_os_str().is_empty()).unwrap_or(Path::new("."));
    let pid = std::process::id();
    let (mut file, tmp) = loop {
        let seq = TMP_SEQ.fetch_add(1, Ordering::Relaxed);
        let candidate = dir.join(format!(".{name}.{pid}.{seq}.tmp"));
        match std::fs::OpenOptions::new().write(true).create_new(true).open(&candidate) {
            Ok(f) => break (f, candidate),
            Err(e) if e.kind() == std::io::ErrorKind::AlreadyExists => continue,
            Err(e) => return Err(format!("{}: {e}", candidate.display())),
        }
    };
    if let Err(e) = file.write_all(bytes).and_then(|_| file.flush()) {
        drop(file);
        let _ = std::fs::remove_file(&tmp);
        return Err(format!("{}: {e}", tmp.display()));
    }
    drop(file);
    std::fs::rename(&tmp, path).map_err(|e| {
        let _ = std::fs::remove_file(&tmp);
        format!("{}: {e}", path.display())
    })
}

/// Print a one-line summary of a foil to stderr and write it.
fn emit_foil(f: &Foil, out: &Option<PathBuf>, protected: &[&Option<PathBuf>]) -> Result<(), String> {
    let p = f.props();
    eprintln!("  {}: {} points, t/c {:.2}% at {:.3}, camber {:.2}% at {:.3}, LE radius {:.4}", f.name, p.points, p.thickness * 100.0, p.x_thickness, p.camber * 100.0, p.x_camber, p.le_radius);
    match out {
        Some(o) => publish(o, f.to_dat().as_bytes(), protected),
        None => {
            print!("{}", f.to_dat());
            Ok(())
        }
    }
}

#[derive(Args, Clone)]
struct PlaneSrc {
    /// plane: xflr5/flow5 .xml file, or a .foiley project
    plane: PathBuf,
    /// plane name inside a project (default: first plane)
    #[arg(long)]
    name: Option<String>,
    /// extra directory to look for foil .dat files
    #[arg(long)]
    foils: Option<PathBuf>,
}

#[derive(Subcommand)]
// parsed once per run: the variant sizes do not matter
#[allow(clippy::large_enum_variant)]
enum PlaneCmd {
    /// Geometry, reference dimensions and mass properties
    Info {
        #[command(flatten)]
        src: PlaneSrc,
    },
    /// Export: AVL geometry and mass files, STL mesh, xflr5 XML
    Export {
        #[command(flatten)]
        src: PlaneSrc,
        #[arg(long)]
        avl: Option<PathBuf>,
        #[arg(long)]
        mass: Option<PathBuf>,
        /// panel mesh as binary STL
        #[arg(long)]
        stl: Option<PathBuf>,
        /// thin (camber-surface) instead of thick STL mesh
        #[arg(long)]
        thin: bool,
        #[arg(long)]
        xml: Option<PathBuf>,
    },
    /// Replace the plane's fuselage with an STL / STEP surface and save the project
    ImportFuselage {
        #[command(flatten)]
        src: PlaneSrc,
        /// .stl, .step or .stp file
        #[arg(long)]
        file: PathBuf,
        /// file units: auto, m, mm, cm, in, ft
        #[arg(long, default_value = "auto")]
        units: String,
        /// target triangle count for STEP tessellation
        #[arg(long, default_value_t = 3000)]
        triangles: usize,
        /// structural mass of the fuselage, kg
        #[arg(long, default_value_t = 0.0)]
        mass: f64,
        /// output project
        #[arg(long)]
        save: PathBuf,
    },
    /// Run a 3D polar
    Analyze {
        #[command(flatten)]
        src: PlaneSrc,
        /// t1 fixed speed, t2 fixed lift, t3 glide, t4 fixed alpha, t5 sideslip, t7 stability, t8 list, t9 trimmed glide
        #[arg(long = "type", default_value = "t1")]
        ptype: String,
        /// llt, vlm1, vlm2, panel (quads), tripanel (uniform triangles), trilinear (Galerkin)
        #[arg(long, default_value = "vlm2")]
        method: String,
        /// VLM free-wake relaxation iterations (0 = rigid wake)
        #[arg(long, default_value_t = 0)]
        free_wake: usize,
        /// free wake: segments per trailing line
        #[arg(long, default_value_t = 24)]
        wake_nseg: usize,
        /// free wake: under-relaxation of the node update, in (0, 1]
        #[arg(long, default_value_t = 0.5)]
        wake_relax: f64,
        /// free wake: convergence tolerance (node displacement / c_ref and relative circulation change)
        #[arg(long, default_value_t = 1e-3)]
        wake_tol: f64,
        /// T7: forced response "step", "pulse:SECONDS", "doublet:SECONDS" or "sine:HZ" (CSV to --response-out)
        #[arg(long)]
        response: Option<String>,
        /// amplitude of the control input, units of the control parameter
        #[arg(long, default_value_t = 0.2)]
        response_amp: f64,
        #[arg(long, default_value_t = 10.0)]
        response_time: f64,
        #[arg(long)]
        response_out: Option<PathBuf>,
        /// sweep "from:to:step" (alpha for t1-t3, speed for t4/t9, beta for t5, control for t7)
        #[arg(long, allow_hyphen_values = true)]
        range: Option<String>,
        /// speed for t1/t5, m/s
        #[arg(long, default_value_t = 15.0)]
        speed: f64,
        /// alpha for t4/t5, degrees
        #[arg(long, default_value_t = 0.0, allow_hyphen_values = true)]
        alpha: f64,
        /// sideslip for t1-t4, degrees
        #[arg(long, default_value_t = 0.0, allow_hyphen_values = true)]
        beta: f64,
        /// t8 points "a,b,V;a,b,V;..."
        #[arg(long)]
        list: Option<String>,
        /// skip viscous drag
        #[arg(long)]
        inviscid: bool,
        /// altitude for ISA air properties, m
        #[arg(long, default_value_t = 0.0)]
        altitude: f64,
        /// run in water (hydrofoils)
        #[arg(long)]
        water: bool,
        /// mass override, kg
        #[arg(long)]
        mass: Option<f64>,
        /// CoG override "x,y,z", m
        #[arg(long)]
        cog: Option<String>,
        /// ground height below the origin, m
        #[arg(long)]
        ground: Option<f64>,
        /// stability derivatives and modes for every point (needs mass)
        #[arg(long)]
        derivatives: bool,
        /// fail points whose viscous drag is clamped to the 2D polar envelope
        #[arg(long)]
        strict_envelope: bool,
        /// flap preset "wing,flap,deg" (repeatable)
        #[arg(long = "flap", allow_hyphen_values = true)]
        flaps: Vec<String>,
        /// T7 gain "wing,flap,deg_per_unit" (repeatable)
        #[arg(long = "gain", allow_hyphen_values = true)]
        gains: Vec<String>,
        /// T9 elevator "wing,min_deg,max_deg" (zero-based wing index, positive trailing edge down)
        #[arg(long, allow_hyphen_values = true)]
        elevator: Option<String>,
        /// reference dimensions: projected, planform or "area,span,chord"
        #[arg(long, default_value = "projected")]
        reference: String,
        /// number of Re values for automatic 2D polar meshes (0 = never compute missing polars)
        #[arg(long, default_value_t = 6)]
        auto_polars: usize,
        /// LLT stations
        #[arg(long, default_value_t = 40)]
        llt_stations: usize,
        /// span distribution output (CSV, one block per point)
        #[arg(long)]
        strips: Option<PathBuf>,
        /// save plane, foils, 2D and 3D polars into this project
        #[arg(long)]
        save: Option<PathBuf>,
        #[command(flatten)]
        out: Out,
    },
}

fn parse_list(s: &str) -> Result<Vec<f64>, String> {
    s.split([',', ';'])
        .map(|t| t.trim())
        .filter(|t| !t.is_empty())
        .map(|t| t.parse::<f64>().map_err(|_| format!("'{t}' is not a number")))
        .collect()
}

/// "a:b:s" -> (a, b, s); "x" -> (x, x, 1)
fn parse_range(s: &str) -> Result<(f64, f64, f64), String> {
    let v: Vec<&str> = s.split(':').collect();
    let num = |t: &str| t.trim().parse::<f64>().map_err(|_| format!("'{t}' is not a number in range '{s}'"));
    match v.len() {
        1 => {
            let x = num(v[0])?;
            Ok((x, x, 1.0))
        }
        3 => Ok((num(v[0])?, num(v[1])?, num(v[2])?)),
        _ => Err(format!("range '{s}' must be 'from:to:step' or a single value")),
    }
}

fn load_project(p: &Option<PathBuf>) -> Result<Project, String> {
    match p {
        Some(path) => Project::load(path),
        None => Ok(Project::new("cli")),
    }
}

/// Resolve a foil spec: file, NACA code or project name.
fn resolve_foil(spec: &str, proj: &Project) -> Result<Foil, String> {
    if let Some(f) = proj.foil(spec) {
        return Ok(f.clone());
    }
    let path = Path::new(spec);
    if path.exists() {
        return Foil::load(path).map_err(|e| e.to_string());
    }
    if let Some(r) = naca::foil_from_name(spec) {
        return r.map_err(|e| e.to_string());
    }
    // a bare designation ("2412", "64A010", "0012-64")
    let l = spec.trim();
    if l.starts_with(|c: char| c.is_ascii_digit()) {
        return Foil::naca(l).map_err(|e| format!("'{spec}' is not a file or a foil in the project, nor a NACA designation ({e})"));
    }
    Err(format!("'{spec}' is not a file, a NACA designation, or a foil in the project"))
}

fn write_out(out: &Out, text: &str, protected: &[&Option<PathBuf>]) -> Result<(), String> {
    match &out.out {
        Some(p) => publish(p, text.as_bytes(), protected),
        None => {
            print!("{text}");
            Ok(())
        }
    }
}

fn foil_polar_table(p: &FoilPolar) -> String {
    let mut s = format!("# {} | {} | Re {} M {:.2} Ncrit {:.1} xtr {:.2}/{:.2}\n", p.foil, p.name, p.re, p.mach, p.ncrit, p.xtr_top, p.xtr_bot);
    s.push_str("  alpha      CL        CD       CDp       Cm    Xtr_top  Xtr_bot    L/D       Re   flag\n");
    for q in &p.points {
        s.push_str(&format!(
            "{:7.2} {:8.4} {:9.5} {:9.5} {:8.4} {:8.4} {:8.4} {:7.2} {:9} {}\n",
            if p.polar_type == 6 { q.flap } else { q.alpha },
            q.cl,
            q.cd,
            q.cdp,
            q.cm,
            q.xtr_top,
            q.xtr_bot,
            q.ld(),
            q.re,
            if q.recovered { "recovered" } else { "" }
        ));
    }
    if !p.failed.is_empty() {
        s.push_str(&format!("# not converged: {:?}\n", p.failed));
    }
    if let (Some(a0), Some(cla)) = (p.alpha0(), p.cl_alpha()) {
        s.push_str(&format!("# alpha0 = {a0:.3} deg, CLa = {cla:.4} /deg"));
        if let Some(m) = p.cl_max() {
            s.push_str(&format!(", CLmax = {:.4} at {:.2} deg", m.cl, m.alpha));
        }
        if let Some(m) = p.ld_max() {
            s.push_str(&format!(", L/Dmax = {:.1} at {:.2} deg", m.ld(), m.alpha));
        }
        s.push('\n');
    }
    s
}

fn plane_polar_table(p: &PlanePolar) -> String {
    let (s, b, c) = p.ref_dims;
    let mut t = format!("# {} | {} | Sref {s:.4} m2, bref {b:.3} m, cref {c:.4} m, {} unknowns\n", p.plane, p.name, p.unknowns);
    let control = if p.def.as_ref().is_some_and(|d| d.kind == PolarKind::TrimmedGlide) { " Elev deg" } else { "    ctrl" };
    t.push_str(&format!("  alpha   beta      V{control}       CL        CD      CDi      CDv        Cm        Cn    L/D     Vz\n"));
    for o in &p.points {
        t.push_str(&format!(
            "{:7.2} {:6.2} {:6.2} {:7.3} {:8.4} {:9.5} {:8.5} {:8.5} {:9.5} {:>9} {:6.2} {:6.3}\n",
            o.alpha, o.beta, o.velocity, o.elevator_deg.unwrap_or(o.ctrl), o.cl, o.cd, o.cdi, o.cdv, o.cm, o.cn.map(|v| format!("{v:.5}")).unwrap_or_else(|| "-".into()), o.ld(), o.vz()
        ));
    }
    if let Some((sink, glide)) = p.trimmed_glide_extrema() {
        t.push_str(&format!("# minimum sampled sink {:.3} m/s at {:.2} m/s | best sampled L/D {:.2} at {:.2} m/s\n", sink.vz(), sink.velocity, glide.ld(), glide.velocity));
    }
    for o in &p.points {
        if let Some(s) = &o.stability {
            t.push_str(&format!(
                "# ctrl {:.3}: trim alpha {:.3} deg, V {:.3} m/s | static margin {:.1}% | x_NP {:.4} m | Cma {:.3} Cmq {:.2} Clp {:.3} Cnb {:.4}\n",
                o.ctrl,
                s.alpha,
                s.u0,
                s.static_margin * 100.0,
                s.x_np,
                s.nondim.cma,
                s.nondim.cmq,
                s.nondim.clp,
                s.nondim.cnb
            ));
            if let Some(c) = &s.control {
                t.push_str(&format!("#   control derivatives per unit: X {:+.4} Y {:+.4} Z {:+.4} N | L {:+.4} M {:+.4} N {:+.4} N.m\n", c[0], c[1], c[2], c[3], c[4], c[5]));
            }
            for m in &s.modes {
                t.push_str(&format!(
                    "#   {:16} lambda = {:+9.4} {:+9.4}i  f = {:7.4} Hz  zeta = {:+.3}  {} {:.2} s\n",
                    m.name,
                    m.eigenvalue.re,
                    m.eigenvalue.im,
                    m.freq_hz,
                    m.damping,
                    if m.stable { "t_half" } else { "t_double" },
                    m.t_half_or_double
                ));
            }
        }
    }
    let mut warns: Vec<&String> = p.points.iter().flat_map(|o| o.warnings.iter()).collect();
    warns.sort();
    warns.dedup();
    for w in warns {
        t.push_str(&format!("# warning: {w}\n"));
    }
    for f in &p.failed {
        t.push_str(&format!("# failed: {f}\n"));
    }
    t
}

fn strips_csv(p: &PlanePolar) -> String {
    let mut s = String::from("alpha,V,ctrl,wing,span_pos,chord,Cl,Cdi,Cdv,ai_deg,Re,Xtr_top,Xtr_bot,gamma,lift_per_span,bending,out_of_polar,envelope\n");
    for o in &p.points {
        for r in &o.strips {
            s.push_str(&format!(
                "{:.3},{:.3},{:.3},{},{:.5},{:.5},{:.5},{:.6},{:.6},{:.4},{:.0},{:.4},{:.4},{:.5},{:.4},{:.4},{},{}\n",
                o.alpha, o.velocity, o.ctrl, r.wing, r.span_pos, r.chord, r.cl, r.cdi, r.cdv, r.ai, r.re, r.xtr_top, r.xtr_bot, r.gamma, r.lift_per_span, r.bending, r.out_of_polar, foiley_plane::foildb::Envelope::from_u8(r.envelope).label()
            ));
        }
    }
    s
}

/// Import a file into a project.  xflr5 / flow5 projects, .plr polars and
/// AVL geometry print their conversion report (mapped, approximated, skipped).
fn import_file(p: &mut Project, file: &std::path::Path) -> Result<String, String> {
    if foiley_app::legacy_io::is_interchange(file) {
        let r = foiley_app::legacy_io::import_into(p, file)?;
        eprint!("{}", r.text());
        Ok(format!("{} ({} mapped, {} approximated, {} skipped)", r.source, r.mapped.len(), r.approximated.len(), r.skipped.len()))
    } else {
        p.import(file)
    }
}

/// Load a plane (xml or project) and the foils it needs.
fn load_plane(src: &PlaneSrc) -> Result<(Project, Plane), String> {
    let ext = src.plane.extension().map(|e| e.to_string_lossy().to_lowercase()).unwrap_or_default();
    let mut proj = if ext == "foiley" || ext == "json" { Project::load(&src.plane)? } else { Project::new("cli") };
    if ext == "xml" {
        let msg = proj.import(&src.plane)?;
        eprintln!("  imported {msg}");
    }
    let plane = match &src.name {
        Some(n) => proj.planes.iter().find(|p| &p.name == n).cloned().ok_or_else(|| format!("no plane named '{n}'"))?,
        None => proj.planes.first().cloned().ok_or("the file contains no plane")?,
    };
    // missing foils: look in --foils dir, then NACA designations
    for name in plane.foil_names() {
        if proj.foil(&name).is_some() {
            continue;
        }
        let mut found = None;
        if let Some(d) = &src.foils {
            let p = d.join(format!("{name}.dat"));
            if let Ok(f) = Foil::load(&p) {
                found = Some(f);
            }
        }
        if found.is_none() {
            if let Some(r) = naca::foil_from_name(&name) {
                found = r.ok();
            }
        }
        match found {
            Some(mut f) => {
                f.name = name.clone();
                proj.foils.push(f);
            }
            None => return Err(format!("foil '{name}' used by the plane was not found (give --foils DIR with {name}.dat)")),
        }
    }
    Ok((proj, plane))
}

fn run_job(mgr: &mut JobManager, ui: &mut Ui, title: &str, kind: JobKind) -> Result<JobOutput, String> {
    let job = mgr.submit(title, kind);
    ui.wait(mgr, &job)?;
    job.take_output().ok_or_else(|| "job produced no output".into())
}

fn ensure_polars(mgr: &mut JobManager, ui: &mut Ui, proj: &mut Project, plane: &Plane, def: &PlanePolarDef, count: usize) -> Result<(), String> {
    if !(def.viscous || def.method == Method::Llt) || count == 0 {
        return Ok(());
    }
    let db = proj.foil_db();
    let job = if def.kind == PolarKind::TrimmedGlide {
        JobKind::PrepareAutoPolars { plane: plane.clone(), foils: proj.foils.clone(), db: std::sync::Arc::new(db), def: def.clone(), count, defaults: Default::default() }
    } else {
        let plan = auto::plan(plane, &proj.foils, &db, def, count)?;
        if plan.is_empty() {
            return Ok(());
        }
        eprintln!("  computing {}", plan.describe());
        JobKind::AutoPolars { batches: plan.batches }
    };
    if let JobOutput::Batch(pols) = run_job(mgr, ui, "2D polar mesh", job)? {
        for p in pols {
            proj.add_foil_polar(p);
        }
    }
    Ok(())
}

/// `foil polar --details DIR`: one file per polar point, exactly what
/// `foil point -f json` writes, named by alpha.
fn write_point_details(dir: &Path, polar: &FoilPolar, details: &[foiley_foil::analysis::PointDetail]) -> Result<usize, String> {
    // A point solved by two marching chunks (the start of the up and down
    // marches) has two details; take the one whose point the polar kept.
    let files = polar
        .points
        .iter()
        .map(|p| details.iter().rfind(|d| d.point == *p).map(|d| (format!("point_a{:+07.2}.json", p.alpha), d)).ok_or_else(|| format!("no distributions kept for the point at alpha {}", p.alpha)))
        .collect::<Result<Vec<_>, String>>()?;
    let mut names: Vec<&str> = files.iter().map(|(n, _)| n.as_str()).collect();
    names.sort_unstable();
    if let Some(w) = names.windows(2).find(|w| w[0] == w[1]) {
        return Err(format!("two polar points would both be written to {} (--details names files by alpha to 0.01 degree)", w[0]));
    }
    std::fs::create_dir_all(dir).map_err(|e| format!("{}: {e}", dir.display()))?;
    for (name, d) in &files {
        let path = dir.join(name);
        std::fs::write(&path, serde_json::to_string_pretty(d).unwrap()).map_err(|e| format!("{}: {e}", path.display()))?;
    }
    Ok(files.len())
}

/// Subcommand names and aliases, for telling a command from a file name
/// without building the full `clap::Command` tree twice on every invocation.
#[cfg(feature = "gui")]
const COMMAND_NAMES: &[&str] = &[
    "xfoil",
    "avl",
    "foil",
    "plane",
    "prop",
    "run",
    "project",
    "serve",
    "studio",
    "gui",
    "snap",
    "help",
];

/// The subcommand `args` invoke: the first argument after the global
/// options, parsed by clap from `Cli`'s own global option definitions.
#[cfg(feature = "snap")]
fn invoked_subcommand(args: &[OsString]) -> Option<String> {
    let cli = <Cli as clap::CommandFactory>::command();
    let globals = clap::Command::new("foiley")
        .args(cli.get_arguments().filter(|arg| arg.is_global_set()).cloned())
        .allow_external_subcommands(true)
        .disable_help_flag(true)
        .disable_version_flag(true);
    globals.try_get_matches_from(args).ok()?.subcommand_name().map(String::from)
}

fn real_main() -> Result<(), String> {
    #[cfg_attr(not(feature = "gui"), allow(unused_mut))]
    let mut args: Vec<OsString> = std::env::args_os().collect();
    #[cfg(feature = "gui")]
    launch::route(&mut args, COMMAND_NAMES);
    let cli = Cli::try_parse_from(&args).unwrap_or_else(|error| {
        // `foiley snap` documents exit status 1 for argument errors
        #[cfg(feature = "snap")]
        if error.use_stderr() && invoked_subcommand(&args).as_deref() == Some("snap") {
            let _ = error.print();
            std::process::exit(1);
        }
        error.exit()
    });
    let Some(cmd) = cli.cmd else {
        if !std::io::stdin().is_terminal() {
            legacy::run(None, cli.verbose);
            return Ok(());
        }
        let gui = if cfg!(feature = "gui") { " `foiley studio` opens the graphical interface." } else { "" };
        return Err(format!("no command given. Try `foiley --help`, or pipe an XFoil script on stdin (or use `foiley xfoil`).{gui}"));
    };
    // Studio runs its own job manager
    #[cfg(feature = "gui")]
    let cmd = match cmd {
        Cmd::Studio { files, module, run } => return launch::studio(foiley_gui::Launch { files, module: module.map(Into::into), run, threads: cli.threads }),
        #[cfg(feature = "snap")]
        Cmd::Snap(snap) => {
            snap.run(cli.threads);
            return Ok(());
        }
        cmd => cmd,
    };
    let mut mgr = JobManager::new(cli.threads);
    let mut ui = Ui::new(cli.quiet, cli.verbose, cli.json_progress);
    match cmd {
        Cmd::Xfoil { file } => legacy::run(file, cli.verbose),
        Cmd::Avl { file, mass, run, exec, json } => {
            let mut sess = foiley_avl::AvlSession::default();
            if let Some(ref f) = file {
                let ext = f.extension().map(|e| e.to_string_lossy().to_lowercase()).unwrap_or_default();
                if ext == "foiley" || ext == "json" {
                    let proj = Project::load(f)?;
                    let plane = proj.planes.first().ok_or("project contains no planes")?;
                    let db = proj.foil_db();
                    sess.aircraft = Some(foiley_avl::plane_to_avl(plane, &db, 0.0, None));
                    sess.mass = Some(foiley_avl::plane_to_mass(plane, &db, 1.225));
                    sess.apply_mass_to_cases();
                } else {
                    sess.load_avl_file(f)?;
                }
            }
            if let Some(ref m) = mass {
                sess.load_mass_file(m)?;
            }
            if let Some(ref r) = run {
                sess.load_run_file(r)?;
            }
            if exec {
                let ac = sess.aircraft.as_ref().ok_or("AVL --exec requires an input file")?;
                let case = &sess.cases[sess.cur_case];
                let lat = foiley_avl::AvlLattice::build(ac, Some(case.mach))?;
                let sys = foiley_avl::AvlSystem::build(lat, &foiley_core::Progress::none())?;
                let (st, sol) = foiley_avl::solve_run_case(&sys, case)?;
                let derivs = foiley_avl::compute_derivatives(&sys, &st);
                let dyn_sys = case
                    .inertia
                    .or_else(|| sess.mass.as_ref().map(|m| m.lumped()))
                    .and_then(|lm| if lm.mass > 0.0 { foiley_avl::build_dynamics(&sys, case, lm, &sol, &derivs).ok() } else { None });
                if json {
                    let payload = serde_json::json!({
                        "solution": sol,
                        "derivatives": derivs,
                        "dynamics": dyn_sys,
                    });
                    println!("{}", serde_json::to_string_pretty(&payload).unwrap());
                } else {
                    print!("{}", foiley_avl::output::format_ft(&sys, &sol));
                    print!("{}", foiley_avl::output::format_st(&derivs));
                    if !sol.hinge_moments.is_empty() {
                        print!("{}", foiley_avl::output::format_hm(&sol));
                    }
                    print!("{}", foiley_avl::output::format_vm(&sol));
                    if let Some(ref d) = dyn_sys {
                        print!("{}", foiley_avl::output::format_eig(d));
                    }
                }
            } else {
                let stdin = std::io::stdin();
                let stdout = std::io::stdout();
                sess.run_stream(stdin.lock(), stdout.lock())?;
            }
        }
        Cmd::Project { file, save } => {
            let ext = file.extension().map(|e| e.to_string_lossy().to_lowercase()).unwrap_or_default();
            let p = if ext == "foiley" || ext == "json" {
                Project::load(&file)?
            } else {
                let mut p = Project::new(&file.file_stem().map(|s| s.to_string_lossy().to_string()).unwrap_or_default());
                let msg = import_file(&mut p, &file)?;
                eprintln!("  imported {msg}");
                p
            };
            if let Some(out) = &save {
                p.save(out)?;
                eprintln!("  saved {}", out.display());
            }
            println!("project '{}'", p.name);
            println!("  foils ({}): {}", p.foils.len(), p.foils.iter().map(|f| f.name.as_str()).collect::<Vec<_>>().join(", "));
            println!("  2D polars: {}", p.foil_polars.len());
            for f in &p.foils {
                let n = p.foil_polars.iter().filter(|q| q.foil == f.name).count();
                if n > 0 {
                    println!("    {}: {n} polars", f.name);
                }
            }
            println!("  planes ({}): {}", p.planes.len(), p.planes.iter().map(|f| f.name.as_str()).collect::<Vec<_>>().join(", "));
            for q in &p.plane_polars {
                println!("    {} / {}: {} points", q.plane, q.name, q.points.len());
            }
        }
        Cmd::Foil(fc) => match fc {
            FoilCmd::Info { foils, project } => {
                let proj = load_project(&project)?;
                println!("{:24} {:>6} {:>8} {:>6} {:>8} {:>6} {:>8} {:>8} {:>8}", "foil", "points", "t/c", "x_t", "camber", "x_c", "LE rad", "TE gap", "TE ang");
                for s in &foils {
                    let f = resolve_foil(s, &proj)?;
                    let p = f.props();
                    println!(
                        "{:24} {:>6} {:>7.2}% {:>6.3} {:>7.2}% {:>6.3} {:>8.5} {:>8.5} {:>8.2}",
                        f.name,
                        p.points,
                        p.thickness * 100.0,
                        p.x_thickness,
                        p.camber * 100.0,
                        p.x_camber,
                        p.le_radius,
                        p.te_gap,
                        p.te_angle
                    );
                }
            }
            FoilCmd::Polar { src, x, ptype, alpha, cl, re_sweep, flap_sweep, at_alpha, hinge, details: details_dir, out } => {
                guard_paths(&[&out.out], &[&src.project, &src.foil_file()])?;
                let proj = load_project(&src.project)?;
                let foil = resolve_foil(&src.foil, &proj)?;
                let mut st = x.settings()?;
                st.polar_type = match ptype {
                    1 => PolarType::FixedSpeed,
                    2 => PolarType::FixedLift,
                    3 => PolarType::RubberChord,
                    4 => PolarType::FixedAlpha,
                    6 => PolarType::FlapSweep,
                    _ => return Err("--type must be 1, 2, 3, 4 or 6".into()),
                };
                st.alpha_fixed = at_alpha;
                let h = parse_list(&hinge)?;
                if h.len() == 2 {
                    st.flap_hinge = (h[0], h[1]);
                }
                let sweep = match (alpha, cl, re_sweep, flap_sweep) {
                    (_, _, Some(r), _) => {
                        let (a, b, s) = parse_range(&r)?;
                        st.polar_type = PolarType::FixedAlpha;
                        Sweep::Re { from: a, to: b, step: s }
                    }
                    (_, _, _, Some(r)) => {
                        let (a, b, s) = parse_range(&r)?;
                        st.polar_type = PolarType::FlapSweep;
                        Sweep::Flap { from: a, to: b, step: s }
                    }
                    (_, Some(r), _, _) => {
                        let (a, b, s) = parse_range(&r)?;
                        Sweep::Cl { from: a, to: b, step: s }
                    }
                    (Some(r), _, _, _) if r.contains(',') => Sweep::AlphaList(parse_list(&r)?),
                    (Some(r), _, _, _) => {
                        let (a, b, s) = parse_range(&r)?;
                        Sweep::Alpha { from: a, to: b, step: s }
                    }
                    _ => Sweep::Alpha { from: -5.0, to: 15.0, step: 0.5 },
                };
                if details_dir.is_some() {
                    if matches!(st.polar_type, PolarType::FixedAlpha | PolarType::FlapSweep) {
                        return Err("--details names its files by alpha, which a type 4 or 6 polar holds fixed".into());
                    }
                    // retaining distributions does not change the solved polar (FoilPolar::identity)
                    st.keep_details = true;
                }
                if let JobOutput::FoilPolar { polar, details } = run_job(&mut mgr, &mut ui, &format!("{} polar", foil.name), JobKind::FoilPolar { foil, settings: st, sweep })? {
                    let text = match out.format {
                        Format::Table => foil_polar_table(&polar),
                        Format::Csv => polar.to_csv(),
                        Format::Json => serde_json::to_string_pretty(&polar).unwrap(),
                        Format::Xfoil => polar.to_xfoil_text(),
                    };
                    write_out(&out, &text, &[&src.project, &src.foil_file()])?;
                    if let Some(dir) = &details_dir {
                        let n = write_point_details(dir, &polar, &details)?;
                        eprintln!("  wrote {n} point files to {}", dir.display());
                    }
                }
            }
            FoilCmd::Point { src, x, alpha, cl, out } => {
                guard_paths(&[&out.out], &[&src.project, &src.foil_file()])?;
                let proj = load_project(&src.project)?;
                let foil = resolve_foil(&src.foil, &proj)?;
                let st = x.settings()?;
                let (value, is_alpha) = match (alpha, cl) {
                    (Some(a), _) => (a, true),
                    (None, Some(c)) => (c, false),
                    _ => return Err("give --alpha or --cl".into()),
                };
                if let JobOutput::FoilPoint(d) = run_job(&mut mgr, &mut ui, "point", JobKind::FoilPoint { foil: foil.clone(), settings: st, value, is_alpha })? {
                    let d = d.ok_or("the point did not converge (try another alpha, Re or Ncrit)")?;
                    let text = match out.format {
                        Format::Json => serde_json::to_string_pretty(&d).unwrap(),
                        _ => {
                            let q = &d.point;
                            let mut s = format!("# {} alpha {:.3} CL {:.5} CD {:.6} CDp {:.6} Cm {:.5} Xtr {:.4}/{:.4}\n", foil.name, q.alpha, q.cl, q.cd, q.cdp, q.cm, q.xtr_top, q.xtr_bot);
                            s.push_str("x,y,Cp_inviscid,Cp_viscous\n");
                            for i in 0..d.x.len() {
                                s.push_str(&format!("{:.6},{:.6},{:.5},{:.5}\n", d.x[i], d.y[i], d.cp_inv[i], d.cp_visc[i]));
                            }
                            for (name, b) in [("top", &d.top), ("bottom", &d.bot), ("wake", &d.wake)] {
                                s.push_str(&format!("\n# boundary layer: {name}\nx,s,Ue/Vinf,dstar,theta,H,Cf,N_or_sqrtCtau\n"));
                                for i in 0..b.x.len() {
                                    s.push_str(&format!("{:.6},{:.6},{:.5},{:.4e},{:.4e},{:.4},{:.5e},{:.4}\n", b.x[i], b.s[i], b.ue[i], b.dstar[i], b.theta[i], b.h[i], b.cf[i], b.n_or_ctau[i]));
                                }
                            }
                            s
                        }
                    };
                    write_out(&out, &text, &[&src.project, &src.foil_file()])?;
                }
            }
            FoilCmd::Batch { foils, project, re, mach, ncrit, alpha, x, out_dir, save } => {
                let mut proj = match &save {
                    Some(p) if p.exists() => Project::load(p)?,
                    _ => load_project(&project)?,
                };
                let fs: Vec<Foil> = foils.iter().map(|s| resolve_foil(s, &proj)).collect::<Result<_, _>>()?;
                if fs.is_empty() {
                    return Err("give at least one foil".into());
                }
                let res = if re.contains(':') {
                    let (a, b, n) = parse_range(&re)?;
                    foiley_foil::batch::re_list_geometric(a, b, n as usize)
                } else {
                    parse_list(&re)?
                };
                let mut cases = Vec::new();
                for &r in &res {
                    for &m in &parse_list(&mach)? {
                        for &n in &parse_list(&ncrit)? {
                            cases.push(BatchCase { re: r, mach: m, ncrit: n });
                        }
                    }
                }
                let (a, b, s) = parse_range(&alpha)?;
                let st = x.settings()?;
                if let JobOutput::Batch(pols) = run_job(&mut mgr, &mut ui, "batch", JobKind::Batch { foils: fs.clone(), cases, settings: st, sweep: Sweep::Alpha { from: a, to: b, step: s } })? {
                    if let Some(d) = &out_dir {
                        std::fs::create_dir_all(d).map_err(|e| e.to_string())?;
                    }
                    for p in &pols {
                        if let Some(d) = &out_dir {
                            let fname = format!("{}.csv", p.export_stem());
                            std::fs::write(d.join(&fname), p.to_csv()).map_err(|e| e.to_string())?;
                        } else {
                            print!("{}", foil_polar_table(p));
                        }
                    }
                    if let Some(path) = &save {
                        for f in fs {
                            if proj.foil(&f.name).is_none() {
                                proj.foils.push(f);
                            }
                        }
                        for p in pols {
                            proj.add_foil_polar(p);
                        }
                        proj.save(path)?;
                        eprintln!("  saved {}", path.display());
                    }
                }
            }
            FoilCmd::Optimize { src, x, alpha, objectives, op, from_3d_polar, wing, station, spar, algorithm, population, iterations, shape, bumps, amplitude, cst_order, cst_delta, flap, seed, name, save, out, pareto } => {
                // --save may update --project in place, but may never overwrite
                // a foil input file or collide with --out / --pareto.
                guard_paths(&[&out, &pareto], &[&src.project, &src.foil_file(), &save])?;
                guard_paths(&[&save], &[&src.foil_file()])?;
                if let Some(p) = &out {
                    preflight_output(p, true)?;
                }
                if let Some(p) = &pareto {
                    preflight_output(p, true)?;
                }
                if let Some(p) = &save {
                    preflight_output(p, false)?;
                }
                use foiley_foil::optim::{Algorithm, Goal, Objective, ObjectiveSpec, OptimSettings, Parameterization};
                let proj = load_project(&src.project)?;
                // Pre-load an existing separate --save project up front so a corrupt
                // or unreadable target fails before running XFoil.
                let mut preloaded_save = match &save {
                    Some(p) if p.exists() && src.project.as_ref().is_none_or(|pr| !same_file(p, pr)) => Some(Project::load(p)?),
                    _ => None,
                };
                let foil = resolve_foil(&src.foil, &proj)?;
                let mut st = OptimSettings {
                    algorithm: match algorithm.to_lowercase().as_str() {
                        "ga" | "genetic" => Algorithm::Genetic,
                        "mopso" | "pso" => Algorithm::Mopso,
                        o => return Err(format!("--algorithm must be mopso or ga, not '{o}'")),
                    },
                    analysis: x.settings()?,
                    alpha,
                    population,
                    iterations,
                    parameterization: match shape.to_lowercase().as_str() {
                        "hh" | "hicks-henne" | "hickshenne" => Parameterization::HicksHenne,
                        "cst" => Parameterization::Cst,
                        o => return Err(format!("--shape must be hh or cst, not '{o}'")),
                    },
                    bumps_per_side: bumps,
                    max_amplitude: amplitude,
                    cst_order,
                    cst_max_delta: cst_delta,
                    seed,
                    ..OptimSettings::default()
                };
                if let Some(sp_str) = spar {
                    st.spar = Some(parse_spar(&sp_str)?);
                }
                if let Some(pol_spec) = from_3d_polar {
                    let polar = select_3d_polar(&proj, Some(&pol_spec))?;
                    let (chosen, regimes) = extract_3d_station_regimes(&proj, polar, wing, station.as_deref())?;
                    eprintln!(
                        "  3D station: {} / {} {} y = {:.3} m ({:.0}% span, c = {:.3} m, foil {})",
                        polar.plane,
                        polar.name,
                        chosen.wing_name,
                        chosen.span_pos,
                        chosen.span_frac * 100.0,
                        chosen.chord,
                        chosen.foil.as_deref().unwrap_or("-")
                    );
                    // The 2D flow settings come from the flags, not the 3D polar; say so
                    // when they disagree with the foil family the polar was run on.
                    if let Some(def) = &polar.def {
                        let fam = &def.family;
                        let a = &st.analysis;
                        let differs = |s: Option<f64>, v: f64| s.is_some_and(|s| (s - v).abs() > 1e-9);
                        if differs(fam.mach, a.mach) || differs(fam.ncrit, a.ncrit) || differs(fam.xtr_top, a.xtr_top) || differs(fam.xtr_bot, a.xtr_bot) {
                            eprintln!(
                                "  note: 3D polar used foil family {} but this run uses M={} Ncrit={} xtr={},{}; pass --mach/--ncrit/--xtr to match",
                                fam.describe(),
                                a.mach,
                                a.ncrit,
                                a.xtr_top,
                                a.xtr_bot
                            );
                        }
                    }
                    st.operating_points = regimes.iter().map(|sp| sp.to_default_operating_point()).collect();
                }
                for spec in &op {
                    st.operating_points.push(parse_op_point(spec)?);
                }
                if let Some(f) = flap {
                    let v = parse_list(&f)?;
                    if v.len() != 2 {
                        return Err("--flap needs min,max".into());
                    }
                    st.flap = Some((v[0], v[1]));
                }
                if !st.is_multipoint() {
                    st.objectives = objectives
                        .split(',')
                        .filter(|t| !t.trim().is_empty())
                        .map(|t| {
                            let parts: Vec<&str> = t.trim().split(':').collect();
                            let obj = match parts[0].to_lowercase().as_str() {
                                "cl" => Objective::Cl,
                                "cd" => Objective::Cd,
                                "cl/cd" | "ld" => Objective::ClCd,
                                "cpmin" => Objective::Cpmin,
                                "cm" => Objective::Cm,
                                o => return Err(format!("unknown objective '{o}'")),
                            };
                            let goal = match parts.get(1).map(|s| s.to_lowercase()) {
                                None => Goal::Maximise,
                                Some(g) if g == "max" => Goal::Maximise,
                                Some(g) if g == "min" => Goal::Minimise,
                                Some(g) => Goal::Target { value: g.parse().map_err(|_| format!("bad target '{g}'"))?, tolerance: parts.get(2).and_then(|t| t.parse().ok()).unwrap_or(1e-3) },
                            };
                            Ok(ObjectiveSpec { objective: obj, enabled: true, goal })
                        })
                        .collect::<Result<_, String>>()?;
                }
                // Validate settings cleanly before spawning the solver so errors
                // do not carry an "invalid airfoil geometry:" wrapper.
                st.validate()?;
                st.analysis.validate()?;
                let spar_opt = st.spar;
                if let JobOutput::Optimise(r) = run_job(&mut mgr, &mut ui, &format!("optimise {}", foil.name), JobKind::Optimise { foil: foil.clone(), settings: st })? {
                    let best = r.best.as_ref().filter(|c| c.constraints_met()).ok_or("no feasible design satisfied all constraints")?;
                    if !best.op_points.is_empty() {
                        print_multipoint_summary(&r, spar_opt);
                    } else {
                        println!("# {} evaluations, {} Pareto designs", r.evaluations, r.pareto.len());
                        println!("# base:  see `foiley foil point`; best: CL {:.4} CD {:.5} CL/CD {:.2} Cm {:.4} Cpmin {:.3}", best.cl, best.cd, best.cl / best.cd.max(1e-12), best.cm, best.cpmin);
                    }
                    let mut f = best.foil.clone();
                    f.name = name.unwrap_or_else(|| format!("{} opt", foil.name));
                    if let Some(p) = &pareto {
                        let s = if !best.op_points.is_empty() {
                            let mut h = String::from("index,violation,spar_tc");
                            for (k, ev) in best.op_points.iter().enumerate() {
                                h.push(',');
                                h.push_str(&csv_escape(&format!("cd_{k}_{}", ev.label)));
                            }
                            h.push('\n');
                            for (i, c) in r.pareto.iter().enumerate() {
                                h.push_str(&format!("{i},{:.6},{}", c.violation, c.spar_thickness.map(|t| format!("{t:.5}")).unwrap_or_default()));
                                for ev in &c.op_points {
                                    h.push_str(&format!(",{:.6}", ev.cd));
                                }
                                h.push('\n');
                            }
                            h
                        } else {
                            let mut s = String::from("index,CL,CD,CL/CD,Cm,Cpmin\n");
                            for (i, c) in r.pareto.iter().enumerate() {
                                s.push_str(&format!("{i},{:.5},{:.6},{:.3},{:.5},{:.4}\n", c.cl, c.cd, c.cl / c.cd.max(1e-12), c.cm, c.cpmin));
                            }
                            s
                        };
                        publish(p, s.as_bytes(), &[&src.project, &src.foil_file(), &out, &save])?;
                    }
                    if let Some(o) = &out {
                        publish(o, f.to_dat().as_bytes(), &[&src.project, &src.foil_file(), &save, &pareto])?;
                    }
                    if let Some(path) = &save {
                        let mut save_proj = match preloaded_save.take() {
                            Some(p) => p,
                            None if src.project.as_ref().is_some_and(|pr| same_file(path, pr)) => proj,
                            None => Project::new("cli"),
                        };
                        let mut g = f.clone();
                        g.name = save_proj.unique_foil_name(&g.name);
                        let saved_name = g.name.clone();
                        save_proj.foils.push(g);
                        save_proj.save(path)?;
                        eprintln!("  saved foil '{saved_name}' to {}", path.display());
                    }
                    if out.is_none() {
                        print!("{}", f.to_dat());
                    }
                }
            }
            FoilCmd::Inverse { src, alpha, mode, segment, scale, bump, smooth, iterations, speed_csv, out } => {
                guard_paths(&[&out, &speed_csv], &[&src.project, &src.foil_file()])?;
                use foiley_foil::inverse::{modify, InverseMode, ModKind, Modification};
                let proj = load_project(&src.project)?;
                let foil = resolve_foil(&src.foil, &proj)?;
                let mode = if mode.to_lowercase().starts_with('f') { InverseMode::Full } else { InverseMode::Mixed };
                let parts: Vec<&str> = segment.split(',').collect();
                if parts.len() != 3 {
                    return Err("--segment must be upper|lower,x_from,x_to".into());
                }
                let upper = parts[0].trim().to_lowercase().starts_with('u');
                let (x0, x1): (f64, f64) = (parts[1].trim().parse().map_err(|_| "bad x_from")?, parts[2].trim().parse().map_err(|_| "bad x_to")?);
                let kind = match (scale, bump, smooth) {
                    (Some(f), _, _) => ModKind::Scale(f),
                    (_, Some(a), _) => ModKind::Bump(a),
                    (_, _, true) => ModKind::Smooth,
                    _ => return Err("give --scale, --bump or --smooth".into()),
                };
                let pan = foiley_foil::foil::Paneling::default();
                let d0 = match run_job(&mut mgr, &mut ui, "speed distribution", JobKind::Inverse { foil: foil.clone(), alpha, mode, paneling: pan, target: None, iterations })? {
                    JobOutput::Inverse(_, d) => d,
                    _ => unreachable!(),
                };
                let (t, seg) = modify(&d0, &Modification { x_from: x0, x_to: x1, upper, kind });
                if seg.is_none() {
                    return Err("the segment contains fewer than 2 points".into());
                }
                if let JobOutput::Inverse(Some(f), d1) = run_job(&mut mgr, &mut ui, "inverse design", JobKind::Inverse { foil: foil.clone(), alpha, mode, paneling: pan, target: Some((t.clone(), seg)), iterations })? {
                    let p = f.props();
                    eprintln!("  new foil: t/c {:.2}% at {:.3}, camber {:.2}% at {:.3}, CL {:.4} at {alpha} deg", p.thickness * 100.0, p.x_thickness, p.camber * 100.0, p.x_camber, d1.cl);
                    if let Some(path) = speed_csv {
                        let mut s = String::from("x,s,q_initial,q_target\n");
                        for (i, q) in d0.q.iter().enumerate() {
                            s.push_str(&format!("{:.6},{:.6},{:.6},{:.6}\n", d0.x[i], d0.s[i], q, t[i]));
                        }
                        publish(&path, s.as_bytes(), &[&src.project, &src.foil_file(), &out])?;
                    }
                    match &out {
                        Some(o) => publish(o, f.to_dat().as_bytes(), &[&src.project, &src.foil_file()])?,
                        None => print!("{}", f.to_dat()),
                    }
                }
            }
            FoilCmd::Generate { family, name, mut save, out } => {
                let json_in = match &family {
                    GenFamily::Cst { json, .. } => json.clone(),
                    _ => None,
                };
                guard_paths(&[&out, &save], &[&json_in])?;
                let recipe = gen_recipe(&family)?;
                let f = Foil::from_recipe(&recipe, name.as_deref()).map_err(|e| e.to_string())?;
                if let GenFamily::Kt { exact: Some(list), .. } = &family {
                    if let foiley_foil::Recipe::KarmanTrefftz(k) = &recipe {
                        eprintln!("  exact inviscid solution (conformal map):");
                        for a in parse_list(list)? {
                            let s = k.exact(a).map_err(|e| e.to_string())?;
                            eprintln!("    alpha {a:>6.2} deg: CL {:.5}  Cm(c/4) {:.5}", s.cl, s.cm);
                        }
                    }
                }
                if let Some(path) = save.take() {
                    let mut proj = if path.exists() { Project::load(&path)? } else { Project::new("cli") };
                    let mut g = f.clone();
                    g.name = proj.unique_foil_name(&g.name);
                    eprintln!("  added {} to {}", g.name, path.display());
                    proj.foils.push(g);
                    proj.save(&path)?;
                    save = Some(path);
                }
                // publish checks again now the project file exists
                emit_foil(&f, &out, &[&save, &json_in])?;
            }
            FoilCmd::FitCst { src, order, json, out } => {
                guard_paths(&[&out], &[&src.project, &src.foil_file()])?;
                let proj = load_project(&src.project)?;
                let foil = resolve_foil(&src.foil, &proj)?;
                let (cst, fit) = foiley_foil::gen::cst::Cst::fit(&foil, order).map_err(|e| e.to_string())?;
                eprintln!("  {}: CST order {order}, fit error rms {:.2e}, max {:.2e} (chord fractions)", foil.name, fit.rms, fit.max);
                let recipe = foiley_foil::Recipe::Cst(cst.clone());
                if json {
                    println!("{}", serde_json::to_string_pretty(&recipe).map_err(|e| e.to_string())?);
                } else if out.is_none() {
                    let row = |w: &[f64]| w.iter().map(|v| format!("{v:.6}")).collect::<Vec<_>>().join(",");
                    println!("upper {}", row(&cst.upper));
                    println!("lower {}", row(&cst.lower));
                    println!("te    {:.6},{:.6}", cst.te_upper, cst.te_lower);
                }
                if out.is_some() {
                    let f = Foil::from_recipe(&recipe, Some(&format!("{} CST{order}", foil.name))).map_err(|e| e.to_string())?;
                    emit_foil(&f, &out, &[&src.project, &src.foil_file()])?;
                }
            }
            FoilCmd::Design { src, flap, te_gap, le_radius, thickness, camber, high_points, repanel, normalize, mix, name, out } => {
                guard_paths(&[&out], &[&src.project, &src.foil_file()])?;
                let proj = load_project(&src.project)?;
                let mut f = resolve_foil(&src.foil, &proj)?;
                let e = |r: Result<Foil, foiley_foil::FoilError>| r.map_err(|e| e.to_string());
                if normalize {
                    f = f.normalized();
                }
                if let Some(m) = mix {
                    let (other, t) = m.rsplit_once(',').ok_or("--mix needs FOIL,fraction")?;
                    let g = resolve_foil(other, &proj)?;
                    let t: f64 = t.trim().parse().map_err(|_| "bad mix fraction")?;
                    f = e(Foil::interpolate(&f, &g, t, &f.name.clone()))?;
                }
                if thickness.is_some() || camber.is_some() {
                    f = e(f.with_tc(thickness, camber))?;
                }
                if let Some(h) = high_points {
                    let v = parse_list(&h)?;
                    if v.len() != 2 {
                        return Err("--high-points needs xt,xc".into());
                    }
                    f = e(f.with_high_points(v[0], v[1]))?;
                }
                if let Some(g) = le_radius {
                    let v = parse_list(&g)?;
                    f = e(f.with_le_radius(v[0], *v.get(1).unwrap_or(&0.1)))?;
                }
                if let Some(g) = te_gap {
                    let v = parse_list(&g)?;
                    f = e(f.with_te_gap(v[0], *v.get(1).unwrap_or(&0.8)))?;
                }
                if let Some(fl) = flap {
                    let v = parse_list(&fl)?;
                    if v.len() != 3 {
                        return Err("--flap needs x/c,y/t,deg".into());
                    }
                    f = e(f.with_flap(v[0], v[1], v[2]))?;
                }
                if let Some(n) = repanel {
                    f = e(f.repaneled(&Paneling { panels: n, ..Default::default() }))?;
                }
                if let Some(n) = name {
                    f.name = n;
                }
                let p = f.props();
                eprintln!("  {}: {} points, t/c {:.2}% at {:.3}, camber {:.2}% at {:.3}", f.name, p.points, p.thickness * 100.0, p.x_thickness, p.camber * 100.0, p.x_camber);
                match &out {
                    Some(o) => publish(o, f.to_dat().as_bytes(), &[&src.project, &src.foil_file()])?,
                    None => print!("{}", f.to_dat()),
                }
            }
        },
        Cmd::Plane(pc) => match pc {
            PlaneCmd::Info { src } => {
                let (proj, plane) = load_plane(&src)?;
                let db = proj.foil_db();
                println!("plane '{}'", plane.name);
                for w in &plane.wings {
                    println!(
                        "  {:14} {:10} span {:.4} m  area {:.4} m2  MAC {:.4} m  AR {:.2}  taper {:.3}  sweep {:.2} deg  sections {}",
                        w.name,
                        w.kind.label(),
                        w.planform_span(),
                        w.planform_area(),
                        w.mac(),
                        w.aspect_ratio(),
                        w.taper(),
                        w.sweep(),
                        w.sections.len()
                    );
                }
                for f in &plane.fuses {
                    println!("  fuselage {:10} length {:.3} m  wetted area {:.4} m2", f.name, f.length(), f.wetted_area());
                }
                let i = plane.inertia(&db);
                println!("  mass {:.4} kg  CoG ({:.4}, {:.4}, {:.4}) m", i.mass, i.cog.x, i.cog.y, i.cog.z);
                println!("  inertia about CoG: Ixx {:.5}  Iyy {:.5}  Izz {:.5}  Ixz {:.5} kg.m2", i.ixx, i.iyy, i.izz, i.ixz);
                let (h, v) = plane.tail_volumes();
                println!("  tail volumes: horizontal {h:.3}, vertical {v:.4}");
                println!("  foils: {}", plane.foil_names().join(", "));
            }
            PlaneCmd::Export { src, avl, mass, stl, thin, xml } => {
                let plane_in = Some(src.plane.clone());
                guard_paths(&[&avl, &mass, &stl, &xml], &[&plane_in])?;
                let (proj, plane) = load_plane(&src)?;
                let db = proj.foil_db();
                if let Some(p) = &avl {
                    publish(p, foiley_plane::export::avl(&plane, &db, 0.0).as_bytes(), &[&plane_in])?;
                    let dir = p.parent().unwrap_or(Path::new("."));
                    for (name, text) in foiley_plane::export::avl_foil_files(&plane, &proj.foils) {
                        publish(&dir.join(name), text.as_bytes(), &[&plane_in, &avl, &mass, &stl, &xml])?;
                    }
                    eprintln!("  wrote {}", p.display());
                }
                if let Some(p) = &mass {
                    publish(p, foiley_plane::export::avl_mass(&plane, &db).as_bytes(), &[&plane_in])?;
                    eprintln!("  wrote {}", p.display());
                }
                if let Some(p) = &stl {
                    publish(p, &foiley_plane::export::stl_mesh(&plane, &db, !thin).map_err(|e| e.to_string())?, &[&plane_in])?;
                    eprintln!("  wrote {}", p.display());
                }
                if let Some(p) = &xml {
                    publish(p, foiley_plane::xml::write_plane(&plane).as_bytes(), &[&plane_in])?;
                    eprintln!("  wrote {}", p.display());
                }
            }
            PlaneCmd::ImportFuselage { src, file, units, triangles, mass, save } => {
                let (mut proj, plane) = load_plane(&src)?;
                let idx = match proj.planes.iter().position(|p| p.name == plane.name) {
                    Some(i) => i,
                    None => {
                        proj.planes.push(plane.clone());
                        proj.planes.len() - 1
                    }
                };
                let scale = match units.to_lowercase().as_str() {
                    "auto" => None,
                    "m" => Some(1.0),
                    "mm" => Some(1e-3),
                    "cm" => Some(1e-2),
                    "in" | "inch" => Some(0.0254),
                    "ft" | "foot" => Some(0.3048),
                    u => return Err(format!("unknown unit '{u}'")),
                };
                let msg = proj.import_fuselage(&file, idx, scale, triangles)?;
                if let Some(f) = proj.planes[idx].fuses.first_mut() {
                    f.mass = mass;
                }
                eprintln!("  {msg}");
                proj.save(&save)?;
                eprintln!("  saved {}", save.display());
            }
            PlaneCmd::Analyze { src, ptype, method, free_wake, wake_nseg, wake_relax, wake_tol, response, response_amp, response_time, response_out, range, speed, alpha, beta, list, inviscid, altitude, water, mass, cog, ground, derivatives, strict_envelope, flaps, gains, elevator, reference, auto_polars, llt_stations, strips, save, out } => {
                // --save may name the input project (the polar is added to it);
                // the other outputs may not overwrite either
                let plane_in = Some(src.plane.clone());
                guard_paths(&[&out.out, &response_out, &strips], &[&plane_in, &save])?;
                let (mut proj, plane) = load_plane(&src)?;
                let kind = match ptype.to_lowercase().trim_start_matches('t') {
                    "1" => PolarKind::FixedSpeed,
                    "2" => PolarKind::FixedLift,
                    "3" => PolarKind::Glide,
                    "4" => PolarKind::FixedAlpha,
                    "5" => PolarKind::Sideslip,
                    "6" => return Err("T6 control polars are defined in JSON job scripts (`foiley run`), since they need several ranges".into()),
                    "7" => PolarKind::Stability,
                    "8" => PolarKind::List,
                    "9" => PolarKind::TrimmedGlide,
                    _ => return Err("--type must be t1..t9".into()),
                };
                let method = match method.to_lowercase().as_str() {
                    "llt" => Method::Llt,
                    "vlm1" => Method::Vlm1,
                    "vlm2" | "vlm" => Method::Vlm2,
                    "panel" | "panels" | "3dpanel" => Method::Panel,
                    "tripanel" | "triangles" | "tri" => Method::TriPanel,
                    "trilinear" => Method::TriLinear,
                    m => return Err(format!("unknown method '{m}' (llt, vlm1, vlm2, panel, tripanel, trilinear)")),
                };
                let (a, b, s) = parse_range(range.as_deref().unwrap_or("-4:10:1"))?;
                let fluid = if water { Fluid::water() } else { let air = isa(altitude, 0.0); Fluid { rho: air.rho, mu: air.mu, a: air.a } };
                let mut def = PlanePolarDef { kind, method, velocity: speed, alpha, beta, range: Range { from: a, to: b, step: s }, viscous: !inviscid, fluid, ground_height: ground, derivatives, ..Default::default() };
                def.llt.stations = llt_stations;
                def.free_wake = free_wake;
                def.wake_nseg = wake_nseg;
                def.wake_relax = wake_relax;
                def.wake_tol = wake_tol;
                def.strict_envelope = strict_envelope;
                if kind == PolarKind::Stability && a == -4.0 && b == 10.0 {
                    def.range = Range { from: 0.0, to: 0.0, step: 1.0 };
                }
                if kind == PolarKind::TrimmedGlide && range.is_none() {
                    def.range = Range::TRIMMED_GLIDE_DEFAULT;
                }
                if let Some(spec) = elevator {
                    if kind != PolarKind::TrimmedGlide {
                        return Err("--elevator requires --type t9".into());
                    }
                    let fields: Vec<_> = spec.split(',').map(str::trim).collect();
                    let [wing, min, max] = fields.as_slice() else { return Err("--elevator needs wing,min_deg,max_deg".into()) };
                    def.elevator_trim = Some(ElevatorTrim {
                        wing: wing.parse().map_err(|_| "--elevator wing must be a zero-based integer index")?,
                        min_deg: min.parse().map_err(|_| "invalid minimum elevator deflection")?,
                        max_deg: max.parse().map_err(|_| "invalid maximum elevator deflection")?,
                    });
                }
                if let Some(l) = list {
                    def.list = l
                        .split(';')
                        .filter(|t| !t.trim().is_empty())
                        .map(|t| {
                            let v = parse_list(t)?;
                            if v.len() != 3 {
                                return Err(format!("t8 point '{t}' needs alpha,beta,V"));
                            }
                            Ok((v[0], v[1], v[2]))
                        })
                        .collect::<Result<_, String>>()?;
                }
                def.reference = match reference.to_lowercase().as_str() {
                    "projected" => RefDims::Projected,
                    "planform" => RefDims::Planform,
                    r => {
                        let v = parse_list(r)?;
                        if v.len() != 3 {
                            return Err("--reference must be projected, planform or area,span,chord".into());
                        }
                        RefDims::Custom { area: v[0], span: v[1], chord: v[2] }
                    }
                };
                if mass.is_some() || cog.is_some() {
                    let mut i: Inertia = plane.inertia(&proj.foil_db());
                    if let Some(m) = mass {
                        let k = if i.mass > 0.0 { m / i.mass } else { 1.0 };
                        i.ixx *= k;
                        i.iyy *= k;
                        i.izz *= k;
                        i.ixz *= k;
                        i.mass = m;
                    }
                    if let Some(c) = cog {
                        let v = parse_list(&c)?;
                        if v.len() != 3 {
                            return Err("--cog needs x,y,z".into());
                        }
                        i.cog = Vec3::new(v[0], v[1], v[2]);
                    }
                    def.inertia = Some(i);
                }
                use foiley_plane::analysis::ControlTarget;
                for f in &flaps {
                    let v = parse_list(f)?;
                    if v.len() != 3 {
                        return Err("--flap needs wing,flap,deg".into());
                    }
                    def.flaps.push(((v[0] as usize, v[1] as usize), v[2]));
                }
                for g in &gains {
                    let v = parse_list(g)?;
                    if v.len() != 3 {
                        return Err("--gain needs wing,flap,deg_per_unit".into());
                    }
                    def.gains.push((ControlTarget::Flap { wing: v[0] as usize, index: v[1] as usize }, v[2]));
                }
                def.name = def.auto_name();
                // the shared Method::supports table, before any 2D polar work
                def.validate()?;
                ensure_polars(&mut mgr, &mut ui, &mut proj, &plane, &def, auto_polars)?;
                let db = proj.foil_db();
                let title = format!("{} {}", plane.name, def.name);
                if let JobOutput::PlanePolar(pol) = run_job(&mut mgr, &mut ui, &title, JobKind::PlanePolar { plane: plane.clone(), db, def })? {
                    let text = match out.format {
                        Format::Table | Format::Xfoil => plane_polar_table(&pol),
                        Format::Csv => pol.to_csv(),
                        Format::Json => serde_json::to_string_pretty(&pol).unwrap(),
                    };
                    write_out(&out, &text, &[&plane_in, &save])?;
                    if let Some(spec) = &response {
                        use foiley_plane::stability::{forced_response, ControlInput};
                        let (kind, arg) = spec.split_once(':').unwrap_or((spec.as_str(), "0.5"));
                        let a: f64 = arg.parse().map_err(|_| "bad --response argument")?;
                        let input = match kind {
                            "step" => ControlInput::Step,
                            "pulse" => ControlInput::Pulse { duration: a },
                            "doublet" => ControlInput::Doublet { duration: a },
                            "sine" => ControlInput::Sine { hz: a },
                            _ => return Err("--response must be step, pulse:T, doublet:T or sine:HZ".into()),
                        };
                        let s = pol.points.iter().find_map(|o| o.stability.as_ref()).ok_or("no stability results (use --type t7 with --gain)")?;
                        if s.control.is_none() {
                            return Err("no control derivatives: give --gain wing,flap,deg_per_unit".into());
                        }
                        let dt = (response_time / 2000.0).max(1e-4);
                        let rl = forced_response(&s.a_long, &s.b_long, input, response_amp, response_time, dt);
                        let rt = forced_response(&s.a_lat, &s.b_lat, input, response_amp, response_time, dt);
                        let mut csv = String::from("t,u_mps,w_mps,q_degps,theta_deg,v_mps,p_degps,r_degps,phi_deg,input\n");
                        let r2d = 180.0 / std::f64::consts::PI;
                        for ((t, a), (_, b)) in rl.iter().zip(&rt) {
                            csv.push_str(&format!("{t:.4},{:.5},{:.5},{:.5},{:.5},{:.5},{:.5},{:.5},{:.5},{:.4}\n", a[0], a[1], a[2] * r2d, a[3] * r2d, b[0], b[1] * r2d, b[2] * r2d, b[3] * r2d, response_amp * input.value(*t)));
                        }
                        match &response_out {
                            Some(p) => publish(p, csv.as_bytes(), &[&plane_in, &save, &out.out])?,
                            None => print!("{csv}"),
                        }
                    }
                    if let Some(sp) = &strips {
                        publish(sp, strips_csv(&pol).as_bytes(), &[&plane_in, &save, &out.out, &response_out])?;
                    }
                    if let Some(path) = save {
                        if proj.planes.iter().all(|p| p.name != plane.name) {
                            proj.planes.push(plane);
                        }
                        proj.add_plane_polar(*pol);
                        proj.save(&path)?;
                        eprintln!("  saved {}", path.display());
                    }
                }
            }
        },
        Cmd::Prop { blades, radius, velocity, rpm, thrust, kv, voltage, throttle, json } => {
            let spec = foiley_prop::QmilSpec {
                name: format!("QMIL {}b R={radius:.3}m", blades),
                blades,
                radius,
                hub_radius: 0.15 * radius,
                velocity,
                rpm,
                thrust_target: Some(thrust),
                power_target: None,
                design_cl: 0.55,
                rho: 1.225,
                nu: 1.5e-5,
                n_stations: 24,
                polar: foiley_prop::BladeSectionPolar::default(),
            };
            let rotor = foiley_prop::qmil_design(&spec)?;
            let res = if let Some(kv_v) = kv {
                let motor = foiley_prop::MotorModel { kv_rpm_per_v: kv_v, voltage, ..Default::default() };
                foiley_prop::qprop_coupled(&rotor, &motor, velocity, throttle, 1.225, 1.5e-5, 340.3)
            } else {
                foiley_prop::qprop_at_rpm(&rotor, velocity, rpm, 1.225, 1.5e-5, 340.3)
            };
            let spl_db = foiley_prop::xrotor_tonal_spl_db(&rotor, &res, 10.0, 90.0, 340.3);
            if json {
                println!("{}", serde_json::to_string_pretty(&serde_json::json!({ "rotor": rotor, "result": res, "spl_10m_db": spl_db })).unwrap());
            } else {
                println!("Propeller: {} ({} blades, R={:.4} m)", rotor.name, rotor.blades, rotor.radius);
                println!("  V={:.2} m/s  RPM={:.0}  J={:.3}  T={:.3} N  Q={:.4} N.m", res.velocity, res.rpm, res.advance_ratio_j, res.thrust, res.torque);
                println!("  P_shaft={:.2} W  P_elec={:.2} W  I={:.2} A  eta_prop={:.1}%  eta_tot={:.1}%  SPL@10m={:.1} dB", res.shaft_power, res.elec_power, res.current_amp, res.prop_eff * 100.0, res.total_eff * 100.0, spl_db);
            }
        }
        Cmd::Serve => {
            use std::io::{BufRead, Write};
            let stdin = std::io::stdin();
            let stdout = std::io::stdout();
            let mut out = stdout.lock();
            let mut prepared_cache: std::collections::HashMap<String, (Foil, foiley_foil::analysis::PreparedFoil)> = std::collections::HashMap::new();
            for line in stdin.lock().lines() {
                let Ok(raw) = line else { break };
                let trimmed = raw.trim();
                if trimmed.is_empty() { continue; }
                let req: serde_json::Value = match serde_json::from_str(trimmed) {
                    Ok(v) => v,
                    Err(e) => {
                        let _ = writeln!(out, "{}", serde_json::json!({ "ok": false, "error": e.to_string() }));
                        let _ = out.flush();
                        continue;
                    }
                };
                let op = req["op"].as_str().unwrap_or("");
                let resp = match op {
                    "ping" => serde_json::json!({ "ok": true, "pong": true }),
                    "quit" => {
                        let _ = writeln!(out, "{}", serde_json::json!({ "ok": true }));
                        let _ = out.flush();
                        break;
                    }
                    "foil_point" => {
                        let name = req["foil"].as_str().unwrap_or("NACA 2412");
                        let re = req["re"].as_f64().unwrap_or(5e5);
                        let alpha = req["alpha"].as_f64().unwrap_or(0.0);
                        let mach = req["mach"].as_f64().unwrap_or(0.0);
                        let st = AnalysisSettings { re, mach, ..Default::default() };
                        let entry = if let Some(pair) = prepared_cache.get(name) {
                            Ok(pair.clone())
                        } else {
                            Foil::naca(name).and_then(|f| {
                                let pf = foiley_foil::analysis::PreparedFoil::new(&f, &st.paneling, st.wake_length)?;
                                prepared_cache.insert(name.to_string(), (f.clone(), pf.clone()));
                                Ok((f, pf))
                            })
                        };
                        match entry {
                            Ok((f, pf)) => match foiley_foil::analysis::analyze_with_prepared(&f, &pf, &st, &Sweep::Alpha { from: alpha, to: alpha, step: 1.0 }, &foiley_core::Progress::none()) {
                                Ok((pol, _)) => serde_json::json!({ "ok": true, "point": pol.points.first() }),
                                Err(e) => serde_json::json!({ "ok": false, "error": e.to_string() }),
                            },
                            Err(e) => serde_json::json!({ "ok": false, "error": e.to_string() }),
                        }
                    }
                    _ => serde_json::json!({ "ok": false, "error": format!("unknown op '{op}'") }),
                };
                let _ = writeln!(out, "{resp}");
                let _ = out.flush();
            }
        }
        Cmd::Run { script } => run_script(&mut mgr, &mut ui, &script)?,
        #[cfg(feature = "gui")]
        Cmd::Studio { .. } => unreachable!("Studio returned above"),
        #[cfg(feature = "snap")]
        Cmd::Snap(_) => unreachable!("snap returned above"),
    }
    Ok(())
}

/// JSON job script.
#[derive(serde::Deserialize)]
struct Script {
    #[serde(default)]
    project: Option<PathBuf>,
    #[serde(default)]
    save: Option<PathBuf>,
    #[serde(default)]
    output_dir: Option<PathBuf>,
    steps: Vec<Step>,
}

#[derive(serde::Deserialize)]
#[serde(rename_all = "snake_case")]
enum Step {
    /// import a file (.dat, .xml, polar .txt, project)
    Import(PathBuf),
    /// add a NACA foil
    Naca(String),
    FoilPolar {
        foil: String,
        #[serde(default)]
        settings: AnalysisSettings,
        sweep: Sweep,
    },
    Batch {
        foils: Vec<String>,
        re: Vec<f64>,
        #[serde(default)]
        mach: Vec<f64>,
        #[serde(default)]
        ncrit: Vec<f64>,
        #[serde(default)]
        settings: AnalysisSettings,
        sweep: Sweep,
    },
    PlanePolar {
        #[serde(default)]
        plane: Option<String>,
        def: PlanePolarDef,
        #[serde(default = "six")]
        auto_polars: usize,
    },
    /// optimise a foil; the best design is added to the project as `name` or "<foil> opt"
    Optimize {
        foil: String,
        #[serde(default)]
        name: Option<String>,
        #[serde(default)]
        from_3d: Option<From3dSpec>,
        #[serde(default)]
        settings: foiley_foil::optim::OptimSettings,
    },
    /// copy a plane under a new name, optionally replacing a wing foil
    CopyPlane {
        #[serde(default)]
        plane: Option<String>,
        name: String,
        #[serde(default)]
        wing: Option<usize>,
        #[serde(default)]
        replace_foil: Option<(String, String)>,
    },
    /// replace a plane's fuselage with an STL / STEP surface
    ImportFuselage {
        file: PathBuf,
        #[serde(default)]
        plane: Option<String>,
        /// file-unit to metre factor (default: automatic)
        #[serde(default)]
        scale: Option<f64>,
    },
}

#[derive(serde::Deserialize)]
struct From3dSpec {
    #[serde(default)]
    polar: Option<String>,
    #[serde(default)]
    wing: usize,
    #[serde(default)]
    station_y: Option<f64>,
    #[serde(default)]
    station_frac: Option<f64>,
}

/// Escape a single CSV field per RFC 4180 (normalising newlines).
fn csv_escape(s: &str) -> String {
    let clean = s.replace(['\r', '\n'], " ");
    if clean.contains([',', '"']) {
        format!("\"{}\"", clean.replace('"', "\"\""))
    } else {
        clean
    }
}

/// Parse `--spar "x/c,min_tc"` (fraction or `%`).
fn parse_spar(spec: &str) -> Result<foiley_foil::optim::SparConstraint, String> {
    let parts: Vec<&str> = spec.split([',', ':']).map(|t| t.trim()).collect();
    if parts.len() != 2 || parts[0].is_empty() || parts[1].is_empty() {
        return Err("--spar needs x/c,min_tc (e.g. 0.30,0.115 or 0.30,11.5%)".into());
    }
    let sx: f64 = parts[0].parse().map_err(|_| format!("bad spar x/c '{}'", parts[0]))?;
    let mt: f64 = if let Some(pct) = parts[1].strip_suffix('%') {
        pct.trim().parse::<f64>().map_err(|_| format!("bad spar thickness '{}'", parts[1]))? / 100.0
    } else {
        parts[1].parse().map_err(|_| format!("bad spar thickness '{}'", parts[1]))?
    };
    if !sx.is_finite() || !mt.is_finite() {
        return Err("--spar values must be finite".into());
    }
    Ok(foiley_foil::optim::SparConstraint { x: sx, min_thickness: mt })
}

/// Resolve a 3D polar with strip results from `proj`.
/// `None` or `Some("auto")` selects the latest polar with strips; an explicit
/// name (`"Polar"` or `"Plane/Polar"`) must match uniquely.
fn select_3d_polar<'a>(proj: &'a Project, spec: Option<&str>) -> Result<&'a PlanePolar, String> {
    let with_strips: Vec<&PlanePolar> = proj.plane_polars.iter().filter(|p| p.points.iter().any(|o| !o.strips.is_empty())).collect();
    if with_strips.is_empty() {
        return Err("no 3D polar with strip results in project".into());
    }
    match spec {
        None => Ok(*with_strips.last().unwrap()),
        Some(s) if s.eq_ignore_ascii_case("auto") => Ok(*with_strips.last().unwrap()),
        Some(s) => {
            let hits: Vec<&PlanePolar> = with_strips
                .into_iter()
                .filter(|p| p.name == s || format!("{}/{}", p.plane, p.name) == s)
                .collect();
            match hits.len() {
                1 => Ok(hits[0]),
                0 => Err(format!("no 3D polar matching '{s}' with strip results in project")),
                n => {
                    let names: Vec<String> = hits.iter().map(|p| format!("{}/{}", p.plane, p.name)).collect();
                    Err(format!("{n} 3D polars match '{s}' ({}); disambiguate with 'Plane/Polar'", names.join(", ")))
                }
            }
        }
    }
}

/// Pick a wing station on `polar` and extract representative flight regimes.
fn extract_3d_station_regimes(
    proj: &Project,
    polar: &PlanePolar,
    wing: usize,
    station: Option<&str>,
) -> Result<(foiley_plane::WingStation, Vec<foiley_plane::StationPoint>), String> {
    let plane = proj.planes.iter().find(|pl| pl.name == polar.plane);
    let stations = polar.wing_stations(plane, wing);
    if stations.is_empty() {
        return Err(format!("polar '{}' has no stations on wing {wing}", polar.name));
    }
    let chosen = match station {
        Some(st_str) if st_str.trim().ends_with('%') => {
            let pct: f64 = st_str
                .trim()
                .trim_end_matches('%')
                .trim()
                .parse()
                .map_err(|_| format!("bad --station '{st_str}'"))?;
            if !pct.is_finite() || !(0.0..=100.0).contains(&pct) {
                return Err(format!("--station '{st_str}' percentage must be between 0% and 100%"));
            }
            let frac = pct / 100.0;
            stations
                .iter()
                .filter(|s| s.span_pos >= 0.0)
                .min_by(|a, b| (a.span_frac - frac).abs().total_cmp(&(b.span_frac - frac).abs()))
                .unwrap_or(&stations[stations.len() / 2])
        }
        Some(st_str) => {
            let y: f64 = st_str.trim().parse().map_err(|_| format!("bad --station '{st_str}'"))?;
            if !y.is_finite() {
                return Err(format!("--station '{st_str}' must be a finite span position"));
            }
            stations.iter().min_by(|a, b| (a.span_pos - y).abs().total_cmp(&(b.span_pos - y).abs())).unwrap()
        }
        None => stations
            .iter()
            .filter(|s| s.span_pos >= 0.0)
            .min_by(|a, b| (a.span_frac - 0.45).abs().total_cmp(&(b.span_frac - 0.45).abs()))
            .unwrap_or(&stations[stations.len() / 2]),
    }
    .clone();
    let regimes = polar.pick_flight_regimes(wing, chosen.span_pos);
    if regimes.is_empty() {
        return Err(format!("could not extract valid operating points from 3D polar '{}' at y = {:.3} m", polar.name, chosen.span_pos));
    }
    Ok((chosen, regimes))
}

/// Parse `--op "[label:]Re:CL[:goal[:weight]]"`.
fn parse_op_point(spec: &str) -> Result<foiley_foil::optim::OperatingPoint, String> {
    use foiley_foil::optim::{DragGoal, OperatingPoint};
    let parts: Vec<&str> = spec.split(':').map(|t| t.trim()).collect();
    if parts.len() < 2 {
        return Err(format!("--op '{spec}' needs [label:]Re:CL[:min|max-orig|<=CD|=CD[:weight]]"));
    }
    let (label, rest) = if parts[0].parse::<f64>().is_ok() {
        (String::new(), &parts[..])
    } else {
        (parts[0].to_string(), &parts[1..])
    };
    if rest.len() < 2 || rest.len() > 4 {
        return Err(format!("--op '{spec}' needs [label:]Re:CL[:min|max-orig|<=CD|=CD[:weight]] (got {} trailing fields)", rest.len()));
    }
    let re: f64 = rest[0].parse().map_err(|_| format!("bad Reynolds number '{}' in --op '{spec}'", rest[0]))?;
    let cl: f64 = rest[1].parse().map_err(|_| format!("bad target CL '{}' in --op '{spec}'", rest[1]))?;
    if !re.is_finite() || !cl.is_finite() {
        return Err(format!("Re and CL in --op '{spec}' must be finite"));
    }
    let goal = match rest.get(2).map(|s| s.to_lowercase()) {
        None => DragGoal::Minimise,
        Some(g) if g.is_empty() || g == "min" || g == "minimise" || g == "minimize" || g == "min-drag" => DragGoal::Minimise,
        Some(g) if g == "max-orig" || g == "<=orig" || g == "<=original" || g == "orig" || g == "keep" => DragGoal::AtMostOriginal,
        Some(g) if g.starts_with("<=") => DragGoal::AtMost { cd: g[2..].trim().parse().map_err(|_| format!("bad max CD '{g}'"))? },
        Some(g) if g.starts_with('=') => DragGoal::Target { cd: g[1..].trim().parse().map_err(|_| format!("bad target CD '{g}'"))? },
        Some(g) if g.starts_with("target=") => DragGoal::Target { cd: g[7..].trim().parse().map_err(|_| format!("bad target CD '{g}'"))? },
        Some(g) => return Err(format!("unknown drag goal '{g}' in --op '{spec}' (use min, max-orig, <=CD or =CD)")),
    };
    let weight: f64 = match rest.get(3) {
        Some(w) if !w.is_empty() => w.parse().map_err(|_| format!("bad weight '{w}' in --op '{spec}'"))?,
        _ => 1.0,
    };
    if !weight.is_finite() {
        return Err(format!("weight in --op '{spec}' must be finite"));
    }
    Ok(OperatingPoint { label, enabled: true, re, cl, goal, weight })
}

fn print_multipoint_summary(r: &foiley_foil::optim::OptimResult, spar: Option<foiley_foil::optim::SparConstraint>) {
    eprintln!("  {} evaluations, {} Pareto design(s)", r.evaluations, r.pareto.len());
    eprintln!("  {:14} {:>9} {:>7} {:>11} {:>9} {:>9} {:>16} {:>7}", "Point", "Re", "CL", "Goal", "Orig CD", "Cand CD", "Delta", "alpha");
    let base_ops = r.baseline.as_ref().map(|b| b.op_points.as_slice()).unwrap_or(&[]);
    let cand = r.best.as_ref();
    let cand_ops = cand.map(|c| c.op_points.as_slice()).unwrap_or(&[]);
    for i in 0..base_ops.len().max(cand_ops.len()) {
        let bo = base_ops.get(i);
        let co = cand_ops.get(i);
        let lbl = co.or(bo).map(|e| e.label.as_str()).unwrap_or("-");
        let re = co.or(bo).map(|e| e.re).unwrap_or(0.0);
        let cl = co.or(bo).map(|e| e.target_cl).unwrap_or(0.0);
        let goal = co.or(bo).map(|e| e.goal.label()).unwrap_or("-");
        let o_str = bo.filter(|b| b.converged).map(|b| format!("{:.5}", b.cd)).unwrap_or_else(|| "-".into());
        let c_str = co.filter(|c| c.converged).map(|c| format!("{:.5}", c.cd)).unwrap_or_else(|| "-".into());
        let d_str = match (bo, co) {
            (Some(b), Some(c)) if b.converged && c.converged && b.cd > 1e-9 => format!("{:+.5} ({:+.1}%)", c.cd - b.cd, (c.cd - b.cd) / b.cd * 100.0),
            _ => "-".into(),
        };
        let a_str = co.filter(|c| c.converged).map(|c| format!("{:.2}°", c.alpha)).unwrap_or_else(|| "-".into());
        eprintln!("  {:14} {:>9.0} {:>7.3} {:>11} {:>9} {:>9} {:>16} {:>7}", lbl, re, cl, goal, o_str, c_str, d_str, a_str);
    }
    if let Some(sp) = spar {
        let bt = r.baseline.as_ref().and_then(|b| b.spar_thickness);
        let ct = cand.and_then(|c| c.spar_thickness);
        if let (Some(b), Some(c)) = (bt, ct) {
            eprintln!(
                "  spar t/c @ x/c {:.2}: orig {:.2}% -> cand {:.2}% (min {:.2}% {})",
                sp.x,
                b * 100.0,
                c * 100.0,
                sp.min_thickness * 100.0,
                if c + 1e-6 >= sp.min_thickness { "OK" } else { "TOO THIN" }
            );
        }
    }
}

fn six() -> usize {
    6
}

fn run_script(mgr: &mut JobManager, ui: &mut Ui, path: &Path) -> Result<(), String> {
    let text = std::fs::read_to_string(path).map_err(|e| format!("{}: {e}", path.display()))?;
    let sc: Script = serde_json::from_str(&text).map_err(|e| format!("{}: {e}", path.display()))?;
    let base = path.parent().unwrap_or(Path::new("."));
    let rel = |p: &Path| if p.is_absolute() { p.to_path_buf() } else { base.join(p) };
    let mut proj = match &sc.project {
        Some(p) => Project::load(&rel(p))?,
        None => Project::new("script"),
    };
    let outdir = sc.output_dir.as_ref().map(|d| rel(d));
    if let Some(d) = &outdir {
        std::fs::create_dir_all(d).map_err(|e| e.to_string())?;
    }
    let n = sc.steps.len();
    for (k, step) in sc.steps.into_iter().enumerate() {
        eprintln!("step {}/{n}", k + 1);
        match step {
            Step::Import(p) => eprintln!("  imported {}", import_file(&mut proj, &rel(&p))?),
            Step::Naca(c) => {
                let f = Foil::naca(&c).map_err(|e| e.to_string())?;
                eprintln!("  added {}", f.name);
                proj.upsert_foil(f);
            }
            Step::FoilPolar { foil, settings, sweep } => {
                let f = resolve_foil(&foil, &proj)?;
                if let JobOutput::FoilPolar { polar, .. } = run_job(mgr, ui, &format!("{} polar", f.name), JobKind::FoilPolar { foil: f, settings, sweep })? {
                    if let Some(d) = &outdir {
                        std::fs::write(d.join(format!("{}.csv", polar.export_stem())), polar.to_csv()).map_err(|e| e.to_string())?;
                    }
                    proj.add_foil_polar(polar);
                }
            }
            Step::Batch { foils, re, mach, ncrit, settings, sweep } => {
                let fs: Vec<Foil> = foils.iter().map(|s| resolve_foil(s, &proj)).collect::<Result<_, _>>()?;
                let mach = if mach.is_empty() { vec![0.0] } else { mach };
                let ncrit = if ncrit.is_empty() { vec![9.0] } else { ncrit };
                let mut cases = Vec::new();
                for &r in &re {
                    for &m in &mach {
                        for &nc in &ncrit {
                            cases.push(BatchCase { re: r, mach: m, ncrit: nc });
                        }
                    }
                }
                if let JobOutput::Batch(pols) = run_job(mgr, ui, "batch", JobKind::Batch { foils: fs, cases, settings, sweep })? {
                    for p in pols {
                        if let Some(d) = &outdir {
                            std::fs::write(d.join(format!("{}.csv", p.export_stem())), p.to_csv()).map_err(|e| e.to_string())?;
                        }
                        proj.add_foil_polar(p);
                    }
                }
            }
            Step::Optimize { foil, name, from_3d, mut settings } => {
                let f = resolve_foil(&foil, &proj)?;
                if let Some(ref explicit) = name {
                    if proj.foil(explicit).is_some() {
                        return Err(format!("optimize: foil '{explicit}' already exists in the project (choose a distinct name)"));
                    }
                }
                if let Some(spec) = from_3d {
                    let polar = select_3d_polar(&proj, spec.polar.as_deref())?;
                    let station_str = if let Some(y) = spec.station_y {
                        if !y.is_finite() {
                            return Err("from_3d: station_y must be finite".into());
                        }
                        Some(format!("{y}"))
                    } else if let Some(frac) = spec.station_frac {
                        if !frac.is_finite() || !(0.0..=1.0).contains(&frac) {
                            return Err(format!("from_3d: station_frac {frac} must be between 0 and 1"));
                        }
                        Some(format!("{}%", frac * 100.0))
                    } else {
                        None
                    };
                    let (chosen, regimes) = extract_3d_station_regimes(&proj, polar, spec.wing, station_str.as_deref())?;
                    settings.operating_points = regimes.iter().map(|sp| sp.to_default_operating_point()).collect();
                    eprintln!("  3D station: {} {} y = {:.3} m ({:.0}% span, c = {:.3} m)", polar.plane, chosen.wing_name, chosen.span_pos, chosen.span_frac * 100.0, chosen.chord);
                }
                settings.validate()?;
                settings.analysis.validate()?;
                let spar_opt = settings.spar;
                if let JobOutput::Optimise(r) = run_job(mgr, ui, &format!("optimise {}", f.name), JobKind::Optimise { foil: f.clone(), settings })? {
                    let b = r.best.as_ref().filter(|c| c.constraints_met()).ok_or("optimize: no feasible design satisfied all constraints")?;
                    if !b.op_points.is_empty() {
                        print_multipoint_summary(&r, spar_opt);
                    }
                    let mut g = b.foil.clone();
                    g.name = name.unwrap_or_else(|| proj.unique_foil_name(&format!("{} opt", f.name)));
                    eprintln!("  best -> foil '{}'", g.name);
                    proj.foils.push(g);
                }
            }
            Step::CopyPlane { plane, name, wing, replace_foil } => {
                if proj.planes.iter().any(|p| p.name == name) {
                    return Err(format!("copy_plane: plane '{name}' already exists in the project"));
                }
                let src_pl = match &plane {
                    Some(n) => proj.planes.iter().find(|p| &p.name == n).cloned().ok_or_else(|| format!("no plane '{n}'"))?,
                    None => proj.planes.first().cloned().ok_or("no plane loaded")?,
                };
                let mut copy = src_pl;
                copy.name = name.clone();
                if let Some(target) = wing {
                    if target >= copy.wings.len() {
                        return Err(format!("copy_plane: wing index {target} out of range (plane '{}' has {} wing(s))", copy.name, copy.wings.len()));
                    }
                }
                if let Some((old_f, new_f)) = replace_foil {
                    if proj.foil(&new_f).is_none() {
                        return Err(format!("copy_plane: replacement foil '{new_f}' is not in the project"));
                    }
                    let mut replaced = 0usize;
                    for (iw, w) in copy.wings.iter_mut().enumerate() {
                        if wing.is_some_and(|target| target != iw) {
                            continue;
                        }
                        for sec in &mut w.sections {
                            if sec.foil_right == old_f {
                                sec.foil_right = new_f.clone();
                                replaced += 1;
                            }
                            if sec.foil_left == old_f {
                                sec.foil_left = new_f.clone();
                                replaced += 1;
                            }
                        }
                    }
                    if replaced == 0 {
                        return Err(format!("copy_plane: no section matched foil '{old_f}'"));
                    }
                }
                eprintln!("  added plane '{}'", copy.name);
                proj.planes.push(copy);
            }
            Step::ImportFuselage { file, plane, scale } => {
                let idx = match &plane {
                    Some(n) => proj.planes.iter().position(|p| &p.name == n).ok_or_else(|| format!("no plane '{n}'"))?,
                    None => 0,
                };
                eprintln!("  {}", proj.import_fuselage(&rel(&file), idx, scale, 3000)?);
            }
            Step::PlanePolar { plane, def, auto_polars } => {
                let pl = match &plane {
                    Some(n) => proj.planes.iter().find(|p| &p.name == n).cloned().ok_or_else(|| format!("no plane '{n}'"))?,
                    None => proj.planes.first().cloned().ok_or("no plane loaded")?,
                };
                for name in pl.foil_names() {
                    if proj.foil(&name).is_none() {
                        if let Some(r) = naca::foil_from_name(&name) {
                            let mut f = r.map_err(|e| e.to_string())?;
                            f.name = name.clone();
                            proj.foils.push(f);
                        }
                    }
                }
                let mut def = def;
                if def.name.is_empty() {
                    def.name = def.auto_name();
                }
                ensure_polars(mgr, ui, &mut proj, &pl, &def, auto_polars)?;
                let db = proj.foil_db();
                if let JobOutput::PlanePolar(pol) = run_job(mgr, ui, &format!("{} {}", pl.name, def.name), JobKind::PlanePolar { plane: pl, db, def })? {
                    print!("{}", plane_polar_table(&pol));
                    if let Some(d) = &outdir {
                        std::fs::write(d.join(format!("{}_{}.csv", pol.plane.replace(' ', "_"), pol.name)), pol.to_csv()).map_err(|e| e.to_string())?;
                        if pol.points.iter().any(|q| !q.strips.is_empty()) {
                            std::fs::write(d.join(format!("{}_{}_strips.csv", pol.plane.replace(' ', "_"), pol.name)), strips_csv(&pol)).map_err(|e| e.to_string())?;
                        }
                    }
                    proj.add_plane_polar(*pol);
                }
            }
        }
    }
    if let Some(s) = &sc.save {
        proj.save(&rel(s))?;
        eprintln!("saved {}", rel(s).display());
    }
    Ok(())
}

fn main() {
    match real_main() {
        Ok(()) => {}
        Err(e) => {
            eprintln!("error: {e}");
            std::process::exit(if e == "cancelled" { 130 } else { 1 });
        }
    }
}

#[cfg(test)]
mod parse_tests {
    use super::*;
    use foiley_foil::optim::DragGoal;

    #[test]
    fn parse_op_point_and_spar_and_csv_escape() {
        let p = parse_op_point("Slow:1.2e5:0.9:<=orig:1.5").unwrap();
        assert_eq!(p.label, "Slow");
        assert!((p.re - 1.2e5).abs() < 1.0);
        assert!((p.cl - 0.9).abs() < 1e-9);
        assert_eq!(p.goal, DragGoal::AtMostOriginal);
        assert!((p.weight - 1.5).abs() < 1e-9);

        let p2 = parse_op_point("2e5:0.5:<=0.011").unwrap();
        assert!(p2.label.is_empty());
        assert_eq!(p2.goal, DragGoal::AtMost { cd: 0.011 });

        let p3 = parse_op_point("Cruise:1.8e5:0.5:=0.009:2").unwrap();
        assert_eq!(p3.goal, DragGoal::Target { cd: 0.009 });

        // Extra trailing fields and non-finite inputs must be rejected
        assert!(parse_op_point("cruise:175000:0.50:min:1:extra").is_err());
        assert!(parse_op_point("cruise:NaN:0.50:min").is_err());
        assert!(parse_op_point("cruise:1.8e5:0.50:min:inf").is_err());

        // Spar parser
        let sp = parse_spar("0.30,11.5%").unwrap();
        assert!((sp.x - 0.30).abs() < 1e-9 && (sp.min_thickness - 0.115).abs() < 1e-9);
        assert!(parse_spar("0.30,0.115,extra").is_err());
        assert!(parse_spar("NaN,0.115").is_err());

        // CSV escaping
        assert_eq!(csv_escape("cd_0_Cruise"), "cd_0_Cruise");
        assert_eq!(csv_escape("cd_0_a,b\"c"), "\"cd_0_a,b\"\"c\"");
    }
}

#[cfg(all(test, feature = "snap"))]
mod tests {
    use super::*;

    fn args(line: &str) -> Vec<OsString> {
        std::iter::once("foiley").chain(line.split_whitespace()).map(OsString::from).collect()
    }

    #[test]
    fn the_invoked_subcommand_follows_the_global_options() {
        let sub = |line| invoked_subcommand(&args(line));
        assert_eq!(sub("snap --bogus").as_deref(), Some("snap"));
        assert_eq!(sub("--threads 2 -qv snap --bogus").as_deref(), Some("snap"));
        assert_eq!(sub("--threads=2 --json-progress snap").as_deref(), Some("snap"));
        // a file or value called "snap" is not the snap command
        assert_eq!(sub("run snap --bogus").as_deref(), Some("run"));
        assert_eq!(sub("plane polar snap --bogus").as_deref(), Some("plane"));
        assert_eq!(sub("--threads snap run").as_deref(), None);
        assert_eq!(sub("").as_deref(), None);
    }
}
