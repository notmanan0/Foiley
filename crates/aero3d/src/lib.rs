//! 3D layer of Foiley: planes made of wings and fuselages, meshing, and the
//! potential-flow solvers.
//!
//! * [`geom`]: plane / wing / fuselage definitions, reference dimensions,
//!   inertia.
//! * [`mesh`]: panel meshes (thin mid-surface for VLM, closed surfaces for
//!   the panel method), strips, flaps.
//! * [`vlm`]: vortex-lattice (horseshoe VLM1 and ring VLM2).
//! * [`linear_panel`]: PanelP1, Galerkin linear-doublet triangles and a
//!   linear TE wake (the thick-panel engine).
//! * [`avl`]: the AVL 3.52 solver, its file formats, dynamics and CLI.
//! * [`analysis`]: polar definitions and the drivers.
//! * [`evaluator`]: the wake-aware load evaluator every driver goes through.
//! * [`stability`]: stability derivatives, state matrices, modes, time response.
//! * [`xml`]: import of xflr5 / flow5 plane XML files.

pub mod air_mass;
pub mod analysis;
pub mod avl;
pub mod cad;
pub mod evaluator;
pub mod export;
pub mod foildb;
pub mod geom;
pub mod linear_panel;
pub mod mesh;
pub mod provenance;
mod section_cm;
pub mod stability;
mod trimmed_glide;
pub mod vlm;
pub mod wake;
pub mod xml;

/// Highest Mach number the Prandtl-Glauert correction is used at.  Faster
/// points are computed at this Mach number, with a warning; from Mach 1 they
/// fail.
pub const MACH_LIMIT: f64 = 0.85;

pub use analysis::{run_polar, Method, PlaneOpp, PlanePolar, PlanePolarDef, PolarKind, StationPoint, WingStation};
pub use foildb::{FamilyId, FamilySelector, FoilDb};
pub use geom::{Fuse, NurbsBody, NurbsFrame, Plane, PointMass, Wing, WingKind, WingSection};

/// Error type for the 3D layer.
#[derive(Debug, Clone, PartialEq)]
pub enum PlaneError {
    Geometry(String),
    MissingFoil(String),
    Solver(String),
    Input(String),
    Cancelled,
}

impl std::fmt::Display for PlaneError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            PlaneError::Geometry(s) => write!(f, "geometry error: {s}"),
            PlaneError::MissingFoil(s) => write!(f, "foil '{s}' is used by the plane but is not loaded"),
            PlaneError::Solver(s) => write!(f, "solver error: {s}"),
            PlaneError::Input(s) => write!(f, "invalid analysis settings: {s}"),
            PlaneError::Cancelled => write!(f, "cancelled by user"),
        }
    }
}
impl std::error::Error for PlaneError {}

impl From<foiley_core::Cancelled> for PlaneError {
    fn from(_: foiley_core::Cancelled) -> Self {
        PlaneError::Cancelled
    }
}
impl From<foiley_core::linalg::LinalgError> for PlaneError {
    fn from(e: foiley_core::linalg::LinalgError) -> Self {
        match e {
            foiley_core::linalg::LinalgError::Cancelled => PlaneError::Cancelled,
            e => PlaneError::Solver(e.to_string()),
        }
    }
}
