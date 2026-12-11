//! Foiley's 2D engine and airfoil layer.
//!
//! **Engine** (a line-by-line port of Mark Drela's XFoil 6.99): panel method
//! ([`panel`]), boundary layer ([`bl`], [`blsys`], [`blsolv`]), the XFoil state
//! ([`xfoil`]), sweeps ([`sweep`]) and the XFoil-compatible batch script
//! runner ([`script`]).  The regression tests can still select 6.97 numerics to
//! compare with the 6.97 Fortran (F015).
//!
//! **Airfoil layer**:
//!
//! * [`Foil`]: airfoil geometry, file I/O, NACA generation, geometric
//!   properties and all XFoil GDES design operations (flap, TE gap, LE
//!   radius, thickness/camber scaling, ...), exposed as plain functions.
//! * [`analysis`]: operating points and polars (types 1-4) solved by the
//!   XFoil engine, with progress reporting, cancellation, panic isolation
//!   and an automatic recovery strategy for unconverged points.
//! * [`gen`]: airfoil generators: the NACA families (4/5-digit, 4-digit
//!   modified, 16-, 6- and 6A-series), CST, PARSEC, Karman-Trefftz and
//!   cambered plates.
//! * [`batch`]: multithreaded polar meshes (Re x Mach x Ncrit grids) used to
//!   feed the 3D viscous analyses.


// Style lints allowed crate-wide: this crate is a line-by-line port of the
// Fortran, and keeping the code shaped like the Fortran is what lets it be
// checked against the reference bit for bit.
// - 1-based `DO I = 1, N` loops over several parallel arrays stay index loops
#![allow(clippy::needless_range_loop)]
// - element-wise copy loops mirror the Fortran DO loops they port
#![allow(clippy::manual_memcpy)]
// - routine signatures follow the Fortran SUBROUTINE argument lists
#![allow(clippy::too_many_arguments)]

pub mod bl;
pub mod blsolv;
pub mod blsys;
pub mod fmt;
pub mod gdes;
pub mod gdes_geom;
pub mod geom;
pub mod panel;
#[cfg(feature = "phase-timing")]
pub mod phase_timing;
pub mod xpol;
pub mod rawdump;
pub mod script;
pub mod simd;
pub mod spline;
pub mod sweep;
pub mod wake_cache;
pub mod xfoil;


pub mod analysis;
pub mod batch;
pub mod foil;
pub mod gen;
pub mod inverse;
pub mod optim;
pub mod polar;

pub use analysis::{analyze, AnalysisSettings, PointDetail, PolarType, Sweep};
pub use foil::{Foil, FoilProps};
pub use gen::Recipe;
pub use polar::{FoilPoint, FoilPolar, Recovery};

/// Error type for the 2D layer.
#[derive(Debug, Clone, PartialEq)]
pub enum FoilError {
    Io(String),
    Parse(String),
    Geometry(String),
    Cancelled,
}

impl std::fmt::Display for FoilError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            FoilError::Io(s) => write!(f, "I/O error: {s}"),
            FoilError::Parse(s) => write!(f, "could not read airfoil: {s}"),
            FoilError::Geometry(s) => write!(f, "invalid airfoil geometry: {s}"),
            FoilError::Cancelled => write!(f, "cancelled by user"),
        }
    }
}
impl std::error::Error for FoilError {}

impl From<foiley_core::Cancelled> for FoilError {
    fn from(_: foiley_core::Cancelled) -> Self {
        FoilError::Cancelled
    }
}

use std::sync::atomic::{AtomicBool, Ordering};

static VERBOSE: AtomicBool = AtomicBool::new(false);

/// Global verbosity for low-level diagnostics (TRCHEK2 failures etc.).
pub fn verbose() -> bool {
    VERBOSE.load(Ordering::Relaxed)
}
pub fn set_verbose(v: bool) {
    VERBOSE.store(v, Ordering::Relaxed);
}

use std::cell::RefCell;
use std::io::{BufWriter, IsTerminal, Stdout, Write};

thread_local! {
    static OUT: RefCell<BufWriter<Stdout>> = RefCell::new(BufWriter::with_capacity(1 << 16, std::io::stdout()));
    static QUIET: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}

/// Suppress console output from this thread (library / worker use).
pub fn set_quiet(q: bool) {
    QUIET.with(|c| c.set(q));
}

/// Whether console output is suppressed on this thread.
pub fn is_quiet() -> bool {
    QUIET.with(|c| c.get())
}

/// Silence engine console output until the guard is dropped.
pub struct QuietGuard(bool);
impl Drop for QuietGuard {
    fn drop(&mut self) {
        set_quiet(self.0);
    }
}
pub fn quiet_scope() -> QuietGuard {
    let g = QuietGuard(is_quiet());
    set_quiet(true);
    g
}

#[doc(hidden)]
pub fn out_write(args: std::fmt::Arguments, nl: bool) {
    if QUIET.with(|c| c.get()) {
        return;
    }
    OUT.with(|o| {
        let mut o = o.borrow_mut();
        let _ = o.write_fmt(args);
        if nl {
            let _ = o.write_all(b"\n");
        }
    });
}

/// Flush buffered console output.
pub fn flush_out() {
    OUT.with(|o| {
        let _ = o.borrow_mut().flush();
    });
}

/// Flush only when talking to a human (keeps batch runs fast).
pub fn flush_if_tty() {
    if std::io::stdin().is_terminal() {
        flush_out();
    }
}

/// Buffered println (stdout is block-buffered like gfortran, not line-buffered).
#[macro_export]
macro_rules! outln {
    () => { $crate::out_write(format_args!(""), true) };
    ($($t:tt)*) => { $crate::out_write(format_args!($($t)*), true) };
}
/// Buffered print.
#[macro_export]
macro_rules! out {
    ($($t:tt)*) => { $crate::out_write(format_args!($($t)*), false) };
}

/// Whether to use fine-grained (intra-Newton-iteration) parallelism.
/// Off by default: on hybrid CPUs the fork/join overhead exceeds the gain
/// for these microsecond-scale kernels. Enable with FOILEY_FINE_PAR=1.
pub fn par_fine() -> bool {
    static F: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *F.get_or_init(|| std::env::var("FOILEY_FINE_PAR").map(|v| v == "1").unwrap_or(false))
}
