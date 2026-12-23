//! XFoil-compatible menu mode: reads XFoil commands from stdin, exactly like
//! the original program.  Commands Foiley does not have are reported.

use foiley_foil2d::script::{Input, Session};

/// Runs the script; an error if any of its commands was not carried out.
pub fn run(file: Option<String>, verbose: bool) -> Result<(), String> {
    if verbose {
        foiley_foil2d::set_verbose(true);
    }
    let mut s = Session::new(Input::stdin());
    s.run(file);
    foiley_foil2d::flush_out();
    match s.problems {
        0 => Ok(()),
        n => Err(format!("{n} script command(s) unknown or failed (see the output); the results may not be what the script asks for")),
    }
}
