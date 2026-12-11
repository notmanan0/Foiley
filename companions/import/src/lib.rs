//! `foiley-import`: the converters the core `foiley` binary leaves to a
//! companion so that it links neither a Qt-archive reader nor a STEP kernel.
//!
//! * [`legacy_io`]: xflr5 v6 `.xfl`, flow5 `.fl5` and `.plr` archives;
//! * [`step`]: STEP B-rep bodies, trimmed and tessellated watertight.
//!
//! `foiley` runs the binary (`src/main.rs`); Foiley Studio and tests can
//! link this library directly.

// the readers mirror the C++ loading code statement by statement
#![allow(clippy::too_many_arguments)]

pub mod legacy_io;
pub mod step;
