//! XFoil-compatible menu mode: reads XFoil commands from stdin, exactly like
//! the original program (existing batch scripts run unchanged).

use foiley_foil2d::script::{Input, Session};

pub fn run(file: Option<String>, verbose: bool) {
    if verbose {
        foiley_foil2d::set_verbose(true);
    }
    let mut s = Session::new(Input::stdin());
    s.run(file);
    foiley_foil2d::flush_out();
}
