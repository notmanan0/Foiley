use crate::io::parse_list;
use clap::{Args, Parser, Subcommand, ValueEnum};
use foiley_foil2d::foil::Paneling;
use foiley_foil2d::AnalysisSettings;
use std::ffi::OsString;
use std::path::PathBuf;

/// Subcommand names and aliases, for telling a command from a file name
/// without building the full `clap::Command` tree twice on every invocation.
pub const COMMAND_NAMES: &[&str] = &[
    "xfoil", "avl", "foil", "plane", "prop", "run", "project", "serve", "studio", "gui", "snap", "help",
];

#[derive(Parser)]
#[command(name = "foiley", version, about = "Foiley: airfoil, wing and plane analysis (XFoil 2D, VLM/PanelP1 3D, stability)", long_about = None)]
pub struct Cli {
    /// compute threads (0 = all cores but one)
    #[arg(long, global = true, default_value_t = 0)]
    pub threads: usize,
    /// only print warnings and errors on stderr
    #[arg(short, long, global = true)]
    pub quiet: bool,
    /// print per-point solver details
    #[arg(short, long, global = true)]
    pub verbose: bool,
    /// machine-readable progress events (JSON lines on stderr)
    #[arg(long, global = true)]
    pub json_progress: bool,
    #[command(subcommand)]
    pub cmd: Option<Cmd>,
}

#[derive(Subcommand)]
#[allow(clippy::large_enum_variant)]
pub enum Cmd {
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
    /// Propeller design (QMIL), motor-propeller analysis (QPROP) and tonal noise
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
    /// Answer JSON requests on stdin, one per line, with JSON lines on stdout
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
    /// Capture Foiley Studio images and motion traces without opening a window (`foiley snap --help`)
    #[command(disable_help_flag = true)]
    Snap {
        /// arguments of `foiley-studio snap`
        #[arg(trailing_var_arg = true, allow_hyphen_values = true)]
        args: Vec<OsString>,
    },
}

#[derive(Clone, Copy, ValueEnum)]
pub enum StudioModule {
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

#[derive(Clone, Copy, ValueEnum, PartialEq)]
pub enum Format {
    Table,
    Csv,
    Json,
    /// XFoil polar text format (2D polars only)
    Xfoil,
}

#[derive(Args, Clone)]
pub struct Out {
    /// output file (default: stdout)
    #[arg(short, long)]
    pub out: Option<PathBuf>,
    /// output format
    #[arg(short, long, value_enum, default_value_t = Format::Table)]
    pub format: Format,
}

#[derive(Args, Clone)]
pub struct FoilSrc {
    /// airfoil: a .dat file, "NACA 2412" / "naca4412", or a foil name in --project
    pub foil: String,
    /// project file to look the foil up in
    #[arg(long)]
    pub project: Option<PathBuf>,
}

impl FoilSrc {
    /// The foil argument when it names a file on disk (an input to protect).
    pub fn foil_file(&self) -> Option<PathBuf> {
        let p = PathBuf::from(&self.foil);
        p.is_file().then_some(p)
    }
}

#[derive(Args, Clone)]
pub struct XfoilOpts {
    /// Reynolds number (type 2: Re*sqrt(CL); type 3: Re*CL)
    #[arg(long, default_value_t = 1e6)]
    pub re: f64,
    /// Mach number
    #[arg(long, default_value_t = 0.0)]
    pub mach: f64,
    /// e^N transition criterion (9 = wind tunnel, 11-12 = quiet free air, 4-6 = turbulent)
    #[arg(long, default_value_t = 9.0)]
    pub ncrit: f64,
    /// Bottom Ncrit (defaults to --ncrit on both surfaces)
    #[arg(long)]
    pub ncrit_bot: Option<f64>,
    #[command(flatten)]
    pub solver: SolverOpts,
}

impl XfoilOpts {
    pub fn settings(&self) -> Result<AnalysisSettings, String> {
        Ok(AnalysisSettings { re: self.re, mach: self.mach, ncrit: self.ncrit, ncrit_bot: self.ncrit_bot, ..self.solver.settings()? })
    }
}

#[derive(Args, Clone)]
pub struct SolverOpts {
    /// Wake length in chord lengths (1..20)
    #[arg(long, default_value_t = 1.0)]
    pub wake_length: f64,
    /// Wake inverse dissipation-length factor (VPAR LAG's third constant)
    #[arg(long, default_value_t = 0.9)]
    pub wake_dissipation: f64,
    /// forced transition x/c "top,bottom" (1 = free transition)
    #[arg(long, default_value = "1,1")]
    pub xtr: String,
    /// inviscid analysis (no boundary layer)
    #[arg(long)]
    pub inviscid: bool,
    /// Newton iteration limit per point
    #[arg(long, default_value_t = 100)]
    pub iter: usize,
    /// number of panel nodes (XFoil PANGEN, max 364)
    #[arg(long, default_value_t = 160)]
    pub panels: usize,
    /// solve on the foil's own coordinates (XFoil LOAD + PCOP) instead of PANGEN
    #[arg(long)]
    pub keep_nodes: bool,
    /// do not try to recover unconverged points
    #[arg(long)]
    pub no_recover: bool,
    /// march in the given order instead of outwards from zero lift
    #[arg(long)]
    pub no_from_zero: bool,
    /// single-threaded sweep (still marches out from zero and retries failed
    /// points; for XFoil's own sequence use `foiley xfoil` with FOILEY_JOBS=1)
    #[arg(long)]
    pub sequential: bool,
}

impl SolverOpts {
    pub fn settings(&self) -> Result<AnalysisSettings, String> {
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
            paneling: if self.keep_nodes { foiley_foil2d::foil::NodeInput::Preserve } else { foiley_foil2d::foil::NodeInput::Pangen(Paneling { panels: self.panels, ..Default::default() }) },
            recover: !self.no_recover,
            from_zero: !self.no_from_zero,
            parallel: !self.sequential,
            ..Default::default()
        })
    }
}

#[derive(Subcommand)]
pub enum FoilCmd {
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
pub enum GenFamily {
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

#[derive(Args, Clone)]
pub struct PlaneSrc {
    /// plane: xflr5/flow5 .xml file, .foiley project, or .xfl / .fl5 / .avl file
    pub plane: PathBuf,
    /// plane name inside a project (default: first plane)
    #[arg(long)]
    pub name: Option<String>,
    /// extra directory to look for foil .dat files
    #[arg(long)]
    pub foils: Option<PathBuf>,
}

#[derive(Subcommand)]
#[allow(clippy::large_enum_variant)]
pub enum PlaneCmd {
    /// Geometry, reference dimensions and mass properties
    Info {
        #[command(flatten)]
        src: PlaneSrc,
    },
    /// Export: AVL geometry and mass files, STL mesh, xflr5 XML
    Export {
        #[command(flatten)]
        src: PlaneSrc,
        /// AVL geometry; the foils go beside it as .dat files
        #[arg(long)]
        avl: Option<PathBuf>,
        /// with --avl: replace foil .dat files that hold something else
        #[arg(long)]
        force: bool,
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
        /// unit of the file's coordinates: m, mm, cm, in, ft or metres per unit;
        /// auto takes the unit a STEP file declares, and metres for STL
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
        /// vlm1, vlm2, panelp1 (Galerkin linear doublets; legacy aliases llt/panel/tripanel/trilinear accepted)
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
        /// use the 2D polars at this Mach number, where the foils have several
        #[arg(long)]
        family_mach: Option<f64>,
        /// use the 2D polars at this Ncrit, where the foils have several
        #[arg(long)]
        family_ncrit: Option<f64>,
        /// use the 2D polars at this bottom-surface Ncrit
        #[arg(long)]
        family_ncrit_bot: Option<f64>,
        /// use the 2D polars with these trips "x/c top,x/c bottom"
        #[arg(long)]
        family_xtr: Option<String>,
        /// span distribution output (CSV, one block per point)
        #[arg(long)]
        strips: Option<PathBuf>,
        /// add plane, foils, 2D and 3D polars to this project (created if missing)
        #[arg(long)]
        save: Option<PathBuf>,
        #[command(flatten)]
        out: Out,
    },
}
