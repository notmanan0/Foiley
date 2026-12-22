//! `foiley` imports archives and STEP bodies by running this binary: the
//! result must equal the in-process import exactly (the wire is lossless).

use foiley_app::Project;
use foiley_core::Progress;
use std::path::PathBuf;

fn data(dir: &str, name: &str) -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../tests/data").join(dir).join(name)
}

#[test]
fn archives_and_step_through_the_binary_match_the_library() {
    std::env::set_var("FOILEY_IMPORT", env!("CARGO_BIN_EXE_foiley-import"));
    for name in ["minimal_v6.xfl", "minimal_v7.fl5"] {
        let path = data("interchange", name);
        let (mut a, mut b) = (Project::new("a"), Project::new("a"));
        let ra = foiley_import::legacy_io::import_into(&mut a, &path).unwrap();
        let rb = foiley_app::interchange::import_into(&mut b, &path).unwrap();
        assert_eq!(ra, rb, "{name}: report");
        assert_eq!(serde_json::to_string(&a).unwrap(), serde_json::to_string(&b).unwrap(), "{name}: project");
    }
    let step = data("cad", "torus.stp");
    let text = std::fs::read_to_string(&step).unwrap();
    let lib = foiley_import::step::read_step_target(&text, 500).unwrap();
    let exe = foiley_app::companion::step_triangles(&step, 500, None, &Progress::none()).unwrap();
    assert_eq!(lib.1, exe.1);
    assert_eq!(lib.0.len(), exe.0.len());
    assert!(lib.0.iter().zip(&exe.0).all(|(x, y)| x == y), "triangles are bit-identical");
    // a missing file reports the reader's error through foiley
    let err = foiley_app::companion::import_legacy(&data("interchange", "missing.xfl")).unwrap_err();
    assert!(err.contains("missing.xfl"), "{err}");
}
