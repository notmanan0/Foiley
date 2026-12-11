use foiley_foil2d::script::{Input, Session};
use foiley_foil2d::xfoil::{SolverVersion, XFoil};
use std::path::{Path, PathBuf};

fn rows(text: &str) -> Vec<Vec<f64>> {
    text.lines()
        .skip_while(|l| !l.trim_start().starts_with("------"))
        .skip(1)
        .filter_map(|l| {
            let row: Option<Vec<f64>> = l.split_whitespace().map(|v| v.parse().ok()).collect();
            row.filter(|r| r.len() >= 9)
        })
        .collect()
}

/// A per-test directory under `work/` (XFoil filenames are limited to 64
/// characters, so paths stay relative), removed when dropped.
struct Scratch(PathBuf);
impl Scratch {
    fn new(tag: &str) -> Scratch {
        let dir = Path::new("work").join(format!("{tag}-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        Scratch(dir)
    }
    fn path(&self, name: &str) -> String {
        self.0.join(name).to_string_lossy().into_owned()
    }
}
impl Drop for Scratch {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.0);
    }
}

#[test]
fn polars_match_mit_699_including_split_ncrit_wake_lag_and_transition_indices() {
    let root = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../tests/data/xfoil699");
    let scratch = Scratch::new("t699");
    let _quiet = foiley_foil2d::quiet_scope();
    for name in ["n0012", "n0012_240", "n23012", "n2412_split", "n2412_wake", "n2412_lag"] {
        let output = scratch.path(&format!("{name}.pol"));
        let script = std::fs::read_to_string(root.join(format!("{name}.in"))).unwrap().replace("@POL", &output);
        let mut s = Session::new(Input::from_string(&script));
        s.run(None);
        let expected = rows(&std::fs::read_to_string(root.join(format!("{name}.pol"))).unwrap());
        let actual = rows(&std::fs::read_to_string(&output).unwrap());
        assert_eq!(expected.len(), 5, "{name} reference");
        assert_eq!(actual.len(), expected.len(), "{name} convergence");
        // every column as printed: half a unit in its last digit
        let tolerances = [5e-4, 5e-5, 5e-6, 5e-6, 5e-5, 5e-5, 5e-5, 5e-5, 5e-5];
        for (r, a) in expected.iter().zip(&actual) {
            for (column, (&x, &y)) in r.iter().zip(a).enumerate() {
                assert!((x - y).abs() <= tolerances[column], "{name} alpha={} column {column}: reference {x}, Foiley {y}", r[0]);
            }
        }
    }
}

#[test]
fn vpar_controls_follow_xfoil_699() {
    let mut s = Session::new(Input::from_string("NACA 2412\nOPER\nVPAR\nNT 5\nNB 11\nWAKE 2.5\nLAG 5.6 1 1.1\n\n\nQUIT\n"));
    s.run(None);
    assert_eq!((s.xf.ncrit(1), s.xf.ncrit(2)), (5.0, 11.0));
    assert_eq!(s.xf.waklen, 2.5);
    assert_eq!(s.xf.bl.par.dlcon, 1.1);
    // N sets both surfaces; NT then changes only the top
    s.input = Input::from_string("OPER\nVPAR\nN 7\nNT 3\n\n\nQUIT\n");
    s.run(None);
    assert_eq!((s.xf.ncrit(1), s.xf.ncrit(2)), (3.0, 7.0));
    // values XFoil accepts are not range-checked
    s.input = Input::from_string("OPER\nVPAR\nN 0.05\nWAKE 0.5\n\n\nQUIT\n");
    s.run(None);
    assert_eq!((s.xf.ncrit(1), s.xf.ncrit(2)), (0.05, 0.05));
    assert_eq!(s.xf.waklen, 0.5);
}

#[test]
fn wake_length_invalidates_the_wake_and_bl_state() {
    let mut xf = XFoil::new();
    (xf.lwake, xf.lblini, xf.lipan, xf.lvconv, xf.lwdij) = (true, true, true, true, true);
    xf.set_wake_length(3.0);
    assert!(!xf.lwake && !xf.lblini && !xf.lipan && !xf.lvconv && !xf.lwdij);
}

#[test]
fn wake_count_follows_each_versions_rule_and_array_cap() {
    for (version, length, panels, expected) in [
        (SolverVersion::Xfoil697, 1.0, 160, 22),
        (SolverVersion::Xfoil699, 1.0, 160, 23),
        (SolverVersion::Xfoil699, 1.0, 240, 30),
        (SolverVersion::Xfoil699, 2.5, 160, 33),
        (SolverVersion::Xfoil699, 20.0, 160, foiley_foil2d::xfoil::IWX),
    ] {
        let mut xf = XFoil::new();
        xf.solver_version = version;
        xf.npan = panels;
        xf.naca(12);
        xf.set_wake_length(length);
        xf.specal();
        xf.xywake();
        assert_eq!(xf.nw, expected);
        assert!(xf.x[xf.n + xf.nw].is_finite());
    }
}

#[test]
fn naca_seed_count_follows_the_solver_version() {
    for (version, nb) in [(SolverVersion::Xfoil697, 239), (SolverVersion::Xfoil699, 245)] {
        let mut xf = XFoil::new();
        xf.solver_version = version;
        xf.naca(12);
        assert_eq!(xf.nb, nb);
    }
}

#[test]
fn repeated_endpoint_input_collapses_without_underflow() {
    let mut n = 7;
    let mut x = [0.0, 0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0];
    let mut y = [0.0, 10.0, 11.0, 12.0, 20.0, 30.0, 31.0, 32.0];
    foiley_foil2d::gdes_geom::fixdup(&mut n, &mut x, &mut y);
    assert_eq!(&x[1..=n], &[0.0, 0.5, 1.0]);
    assert_eq!(&y[1..=n], &[12.0, 20.0, 32.0]);
    n = 3;
    x[1..=3].fill(0.0);
    foiley_foil2d::gdes_geom::fixdup(&mut n, &mut x, &mut y);
    assert_eq!(n, 1);
}

#[test]
fn opposite_corner_normals_get_a_finite_fallback() {
    let x = [0.0, 1.0, 0.3, 0.3, 1.0];
    let y = [0.0; 5];
    let s = [0.0, 0.0, 0.7, 0.7, 1.4];
    let (mut nx, mut ny) = ([0.0; 5], [0.0; 5]);
    foiley_foil2d::panel::ncalc(&x, &y, &s, 4, &mut nx, &mut ny);
    assert_eq!((nx[2], ny[2]), (-1.0, 0.0));
    assert_eq!((nx[3], ny[3]), (-1.0, 0.0));
}

#[test]
fn bl_dump_uses_the_699_layout() {
    let scratch = Scratch::new("e699");
    let base = scratch.path("e");
    let script = format!("NACA 2412\nOPER\nVISC 1e6\nITER 100\nALFA 4\nDUMP {base}.dump\n\nQUIT\n");
    let _quiet = foiley_foil2d::quiet_scope();
    let mut s = Session::new(Input::from_string(&script));
    s.run(None);
    assert!(s.xf.lvconv);
    let data = std::fs::read_to_string(format!("{base}.dump")).unwrap();
    let columns: Vec<usize> = data.lines().filter(|l| !l.starts_with('#') && !l.trim().is_empty()).map(|l| l.split_whitespace().count()).collect();
    // H*, P, m and K on the surface rows only, as BLDUMP writes them
    assert_eq!(columns.iter().filter(|&&c| c == 12).count(), s.xf.n);
    assert_eq!(columns.iter().filter(|&&c| c == 8).count(), s.xf.nw);
    let first = data.lines().nth(1).unwrap().trim_end_matches('\r').to_string();
    assert_eq!(first.len(), 1 + 4 * 9 + 3 * 10 + 10 + 10 + 3 * 9, "FORMAT(1X, 4F9.5, 3F10.6, F10.4, F10.4, 3F9.5)");
}
