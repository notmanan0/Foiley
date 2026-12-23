//! What commands do to files that exist, to bad input and to results when
//! something fails late.
use serde_json::{json, Value};
use std::path::{Path, PathBuf};
use std::process::Command;
use std::sync::atomic::{AtomicU64, Ordering};

struct Folder(PathBuf);

impl Folder {
    fn new() -> Folder {
        static N: AtomicU64 = AtomicU64::new(0);
        let d = std::env::temp_dir().join(format!("foiley cli {}_{}", std::process::id(), N.fetch_add(1, Ordering::Relaxed)));
        std::fs::create_dir_all(&d).unwrap();
        Folder(d)
    }
    /// Run `foiley` here: (exit code, everything printed).
    fn run(&self, args: &[&str]) -> (i32, String) {
        let o = Command::new(env!("CARGO_BIN_EXE_foiley")).args(args).current_dir(&self.0).output().unwrap();
        (o.status.code().unwrap(), format!("{}{}", String::from_utf8_lossy(&o.stdout), String::from_utf8_lossy(&o.stderr)))
    }
    fn ok(&self, args: &[&str]) -> String {
        let (code, text) = self.run(args);
        assert_eq!(code, 0, "{args:?}: {text}");
        text
    }
    /// The command fails and says why.
    fn refused(&self, args: &[&str], why: &str) {
        let (code, text) = self.run(args);
        assert!(code != 0 && text.contains(why), "{args:?}: exit {code}, no '{why}' in: {text}");
    }
    fn write(&self, name: &str, text: &str) {
        std::fs::write(self.0.join(name), text).unwrap();
    }
    fn read(&self, name: &str) -> String {
        std::fs::read_to_string(self.0.join(name)).unwrap_or_else(|e| panic!("{name}: {e}"))
    }
    fn project(&self, name: &str) -> Value {
        serde_json::from_str(&self.read(name)).unwrap()
    }
    fn copy(&self, from: &str, to: &str) {
        std::fs::copy(Path::new(env!("CARGO_MANIFEST_DIR")).join("../..").join(from), self.0.join(to)).unwrap();
    }
    fn files(&self, dir: &str) -> Vec<String> {
        let mut v: Vec<String> = std::fs::read_dir(self.0.join(dir)).map(|d| d.map(|f| f.unwrap().file_name().into_string().unwrap()).collect()).unwrap_or_default();
        v.sort();
        v
    }
}

impl Drop for Folder {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.0);
    }
}

fn count(p: &Value, key: &str) -> usize {
    p[key].as_array().unwrap().len()
}

const GLIDER: &str = "docs/examples/glider.xml";

#[test]
fn plane_analyze_adds_to_a_project() {
    let f = Folder::new();
    f.copy("tests/data/projects/starter.foiley", "mine.foiley");
    f.copy(GLIDER, "glider.xml");
    let before = f.project("mine.foiley");
    for speed in ["15", "20"] {
        f.ok(&["plane", "analyze", "glider.xml", "--range", "0:2:2", "--inviscid", "--speed", speed, "--save", "mine.foiley"]);
    }
    let after = f.project("mine.foiley");
    assert_eq!(after["name"], before["name"]);
    assert_eq!(count(&after, "foil_polars"), count(&before, "foil_polars"));
    assert_eq!(count(&after, "planes"), count(&before, "planes") + 1);
    assert_eq!(count(&after, "plane_polars"), count(&before, "plane_polars") + 2);
}

#[test]
fn inputs_are_never_overwritten() {
    let f = Folder::new();
    f.copy(GLIDER, "glider.xml");
    let xml = f.read("glider.xml");
    f.refused(&["plane", "analyze", "glider.xml", "--range", "0:0:1", "--inviscid", "--save", "glider.xml"], "input file");
    f.refused(&["project", "glider.xml", "--save", "glider.xml"], "input file");
    f.write("body.stl", "solid x\nfacet normal 0 0 1\nouter loop\nvertex 0 0 0\nvertex 1 0 0\nvertex 0 1 0\nendloop\nendfacet\nendsolid x\n");
    f.refused(&["plane", "import-fuselage", "glider.xml", "--file", "body.stl", "--save", "body.stl"], "input file");
    assert!(f.read("glider.xml") == xml && f.read("body.stl").starts_with("solid"));
    // foil files beside an AVL export
    f.copy("tests/data/projects/flapped.foiley", "flapped.foiley");
    let text = f.ok(&["plane", "export", "flapped.foiley", "--avl", "q.avl"]);
    let foils: Vec<String> = f.files(".").into_iter().filter(|n| n.ends_with(".dat")).collect();
    assert!(!foils.is_empty() && foils.iter().all(|n| text.contains(n.as_str())), "{foils:?}: {text}");
    f.write(&foils[0], "my own foil\n");
    f.refused(&["plane", "export", "flapped.foiley", "--avl", "q.avl"], "--force");
    assert_eq!(f.read(&foils[0]), "my own foil\n");
    f.ok(&["plane", "export", "flapped.foiley", "--avl", "q.avl", "--force"]);
    assert_ne!(f.read(&foils[0]), "my own foil\n");
}

#[test]
fn options_are_checked_before_the_run() {
    let f = Folder::new();
    f.copy(GLIDER, "glider.xml");
    let run = |extra: &[&str], why: &str| f.refused(&[&["plane", "analyze", "glider.xml", "--range", "0:0:1", "--inviscid", "--save", "x.foiley"], extra].concat(), why);
    run(&["--response", "bogus"], "--response must be");
    run(&["--strips", "nodir/x.csv"], "nodir");
    run(&["--flap=-1,0,10"], "-1");
    run(&["--flap=1.9,0,10"], "1.9");
    run(&["--threads", "100000"], "threads");
    f.refused(&["plane", "analyze", "glider.xml", "--range", "0:1e9:1", "--inviscid"], "points");
    f.refused(&["plane", "analyze", "glider.xml", "--range", "0:4:0", "--inviscid"], "step");
    assert_eq!(f.files("."), ["glider.xml"], "nothing is written");
    f.refused(&["foil", "polar", "naca2412", "--type", "4", "--re", "3e5"], "--re-sweep");
    f.refused(&["foil", "polar", "naca2412", "--type", "6", "--re", "3e5"], "--flap-sweep");
    f.refused(&["foil", "polar", "naca2412", "--cl", "0:1:0.5", "--alpha", "0:1:1"], "--alpha");
    f.refused(&["foil", "optimize", "naca2412", "--inviscid", "--objectives", "cl/cd:max", "-o", "x.dat"], "viscous");
    f.ok(&["foil", "optimize", "naca2412", "--inviscid", "--objectives", "cl:max", "--population", "4", "--iterations", "1", "-o", "x.dat"]);
}

#[test]
fn batches_fail_when_a_polar_fails() {
    let f = Folder::new();
    for (option, value) in [("--re", "nan"), ("--re", "2e5,-1e5"), ("--mach", "1.5")] {
        for viscous in [true, false] {
            let args = ["foil", "batch", "naca2412", "--alpha", "0:1:1", option, value, "--inviscid"];
            let (code, text) = f.run(&args[..if viscous { 7 } else { 8 }]);
            assert_ne!(code, 0, "{option} {value}: {text}");
        }
    }
    f.refused(&["foil", "batch", "naca2412", "--re", "1e5", "--alpha", "nan", "--save", "p.foiley"], "finite numbers");
    assert!(!f.0.join("p.foiley").exists());
}

/// A foil with the name of another one gets its own place and polars.
#[test]
fn batch_keeps_different_foils_of_one_name_apart() {
    let f = Folder::new();
    let args = |foil: &'static str| ["foil", "batch", foil, "--inviscid", "--re", "2e5", "--alpha", "0:0:1", "--save", "p.foiley"];
    f.ok(&args("naca2412"));
    f.ok(&["foil", "gen", "naca", "4412", "-o", "my.dat"]);
    let dat = f.read("my.dat");
    f.write("my.dat", &dat.replacen(dat.lines().next().unwrap(), "NACA 2412", 1));
    let text = f.ok(&args("my.dat"));
    let p = f.project("p.foiley");
    let names: Vec<&str> = p["foils"].as_array().unwrap().iter().map(|f| f["name"].as_str().unwrap()).collect();
    let owners: Vec<&str> = p["foil_polars"].as_array().unwrap().iter().map(|q| q["foil"].as_str().unwrap()).collect();
    assert_eq!(names.len(), 2, "{names:?}");
    assert!(names[0] != names[1] && owners == names && text.contains(names[1]), "{names:?} {owners:?}: {text}");
}

/// Polars at two Ncrit values: the analysis asks which, and can be told.
#[test]
fn a_polar_family_can_be_chosen() {
    let f = Folder::new();
    f.copy(GLIDER, "glider.xml");
    let xml = f.read("glider.xml");
    let mut foils: Vec<&str> = xml.split("<Right_Side_FoilName>").skip(1).map(|r| r.split('<').next().unwrap()).collect();
    foils.sort_unstable();
    foils.dedup();
    let sweep = ["--re", "4e4:4e5:3", "--ncrit", "9,11", "--alpha", "0:3:1", "--save", "mesh.foiley"];
    f.ok(&[&["foil", "batch"], &foils[..], &sweep].concat());
    f.ok(&["plane", "analyze", "glider.xml", "--inviscid", "--range", "0:0:1", "--save", "mesh.foiley"]);
    let run = |extra: &[&str]| f.run(&[&["plane", "analyze", "mesh.foiley", "--range", "1:1:1", "--auto-polars", "0"], extra].concat());
    let (code, text) = run(&[]);
    assert!(code != 0 && text.contains("--family-ncrit"), "{text}");
    let (code, text) = run(&["--family-ncrit", "11"]);
    assert_eq!(code, 0, "{text}");
}

fn step_polar(name: &str) -> Value {
    json!({"plane_polar": {"def": {"name": name, "viscous": false, "range": {"from": 0.0, "to": 0.0, "step": 1.0}}}})
}

#[test]
fn scripts_write_every_polar_and_keep_partial_results() {
    let f = Folder::new();
    f.copy(GLIDER, "glider.xml");
    let import = json!({"import": "glider.xml"});
    let mut named = step_polar("");
    named["plane_polar"]["def"].as_object_mut().unwrap().remove("name");
    // the automatic name holds "m/s"; the others would hit one file or a device
    let steps = json!([import, named, step_polar("x:y"), step_polar("x/y"), step_polar("con")]);
    f.write("good.json", &json!({"output_dir": "out", "save": "all.foiley", "steps": steps}).to_string());
    f.ok(&["run", "good.json"]);
    assert_eq!(count(&f.project("all.foiley"), "plane_polars"), 4);
    let csv: Vec<String> = f.files("out").into_iter().filter(|n| n.ends_with(".csv") && !n.ends_with("_strips.csv")).collect();
    assert!(csv.len() == 4 && csv.iter().all(|n| f.read(&format!("out/{n}")).lines().count() >= 2), "{csv:?}");

    f.write("late.json", &json!({"save": "some.foiley", "steps": [import, step_polar("first"), {"import": "missing.xml"}]}).to_string());
    f.refused(&["run", "late.json"], "missing.xml");
    assert!(!f.0.join("some.foiley").exists());
    let part = f.files(".").into_iter().find(|n| n.contains("partial")).expect("partial results");
    assert_eq!(count(&f.project(&part), "plane_polars"), 1);
}

#[test]
fn scripts_name_their_mistakes() {
    let f = Folder::new();
    f.copy(GLIDER, "glider.xml");
    let polar = |settings: Value| json!({"foil_polar": {"foil": "naca0012", "settings": settings, "sweep": {"Alpha": {"from": 0.0, "to": 0.0, "step": 1.0}}}});
    for (script, key) in [
        (json!({"sav": "x.foiley", "steps": []}), "sav"),
        (json!({"steps": [{"foil_polar": {"foil": "naca0012", "setings": {}}}]}), "setings"),
        (json!({"steps": [polar(json!({"ncritt": 5.0}))]}), "ncritt"),
        (json!({"steps": [{"import": "glider.xml"}, {"plane_polar": {"def": {"velocty": 30.0}}}]}), "velocty"),
    ] {
        f.write("s.json", &script.to_string());
        f.refused(&["run", "s.json"], key);
    }
    // a foil that a step names is stored with its polar
    f.write("s.json", &json!({"save": "p.foiley", "steps": [polar(json!({"viscous": false}))]}).to_string());
    f.ok(&["run", "s.json"]);
    assert_eq!((count(&f.project("p.foiley"), "foils"), count(&f.project("p.foiley"), "foil_polars")), (1, 1));
}

/// Things that are no project, and files `plane` can and cannot read.
#[test]
fn wrong_files_are_refused_and_avl_files_read() {
    let f = Folder::new();
    for (name, text) in [("list.foiley", "[]"), ("nothing.foiley", "{}")] {
        f.write(name, text);
        f.refused(&["project", name], "not a Foiley project");
    }
    f.copy(GLIDER, "glider.xml");
    f.ok(&["plane", "export", "glider.xml", "--avl", "g.avl"]);
    assert!(f.ok(&["plane", "info", "g.avl"]).contains("Main wing"));
}

/// With --json-progress every line on stderr is a JSON object.
#[test]
fn json_progress_is_only_json() {
    let f = Folder::new();
    f.copy(GLIDER, "glider.xml");
    for args in [&["plane", "analyze", "glider.xml", "--range", "0:1:1", "--inviscid", "--json-progress", "--save", "x.foiley"][..], &["foil", "polar", "nofoil.dat", "--json-progress"]] {
        let o = Command::new(env!("CARGO_BIN_EXE_foiley")).args(args).current_dir(&f.0).output().unwrap();
        let err = String::from_utf8(o.stderr).unwrap();
        assert!(!err.is_empty());
        for line in err.lines() {
            assert!(serde_json::from_str::<Value>(line).is_ok_and(|v| v.is_object()), "{args:?}: {line}");
        }
    }
}
