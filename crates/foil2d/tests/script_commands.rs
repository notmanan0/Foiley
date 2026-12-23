//! Script mode: design commands, save files and what is reported.

use foiley_foil2d::script::{Input, Session};
use foiley_foil2d::{Foil, FoilPolar};
use std::path::PathBuf;

fn dir(name: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!("foiley_script_{name}_{}", std::process::id()));
    std::fs::create_dir_all(&d).unwrap();
    d
}

fn run(script: &str) -> usize {
    foiley_foil2d::set_quiet(true);
    let mut s = Session::new(Input::from_string(script));
    s.run(None);
    s.problems
}

fn polar(path: &std::path::Path) -> FoilPolar {
    FoilPolar::from_xfoil_text(&std::fs::read_to_string(path).unwrap(), "x").unwrap()
}

#[test]
fn a_flap_set_in_gdes_reaches_the_polar_and_the_saved_foil() {
    let d = dir("flap");
    let (pol, dat, cp) = (d.join("flap.pol"), d.join("flap.dat"), d.join("flap.cp"));
    let script = |answers: &str| {
        format!(
            "NACA 0012\nGDES\n{answers}EXEC\n\nPANE\nSAVE {}\nOPER\nVISC 1e6\nPACC\n{}\n\nALFA 0\nCPWR {}\nCPMN\n\nQUIT\n",
            dat.display(),
            pol.display(),
            cp.display()
        )
    };
    // hinge on the camber line, deflection 10 degrees: XFoil 6.99 gives CL 0.6568
    assert_eq!(run(&script("FLAP\n0.75\n0\n10\n")), 0);
    let cl = polar(&pol).points[0].cl;
    assert!((cl - 0.6568).abs() < 5e-4, "{cl}");
    let f = Foil::load(&dat).unwrap();
    assert!(f.y[0] < -0.03 && f.n() == 160, "{} {}", f.y[0], f.n());
    assert_eq!(std::fs::read_to_string(&cp).unwrap().lines().count(), 161);
    std::fs::remove_dir_all(&d).unwrap();
}

#[test]
fn unknown_commands_are_counted() {
    assert_eq!(run("NACA 0012\nOPER\nALFA 1\n\nQUIT\n"), 0);
    assert_eq!(run("NACA 0012\nXXXX\nOPER\nYYYY\nALFA 1\n\nQUIT\n"), 2);
}

#[test]
fn a_save_file_takes_points_of_its_own_polar_only() {
    let d = dir("pacc");
    let p = d.join("p.txt");
    let script = |foil: &str, re: &str, a: &str| format!("NACA {foil}\nOPER\nVISC {re}\nPACC\n{}\n\nALFA {a}\n\nQUIT\n", p.display());
    assert_eq!(run(&script("0012", "1e6", "1")), 0);
    // the same polar continues
    assert_eq!(run(&script("0012", "1e6", "2")), 0);
    assert_eq!(polar(&p).points.len(), 2);
    // another foil or Reynolds number does not
    assert_eq!(run(&script("4415", "1e6", "3")), 1);
    assert_eq!(run(&script("0012", "3e5", "3")), 1);
    assert_eq!(polar(&p).points.len(), 2);
    std::fs::remove_dir_all(&d).unwrap();
}
