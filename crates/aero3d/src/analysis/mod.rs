//! 3D aerodynamic analysis drivers (T1..T9 polars, viscous strip coupling, stability).

mod context;
mod results;
mod runner;
mod types;

pub use context::{make_system, make_system_at, mesh_options, system_mach, wind_dir, wind_normal, wind_side, Ctx, StripViscous, System};
pub use results::{PlaneOpp, PlanePolar, PointDiagnostics, RawLoads, StationPoint, StripResult, WingStation};
pub(crate) use results::trefftz_force;
pub(crate) use runner::evaluate;
pub use runner::{envelope_failure, envelope_warning, nonfinite_reason, run_polar, wake_failure, GLIDE_TOL};
pub use types::{
    take_legacy_notes, ControlRange, ControlTarget, ElevatorTrim, ExtraDrag, Method, PlanePolarDef, PolarKind, Range, RefDims, Setting, G,
};
