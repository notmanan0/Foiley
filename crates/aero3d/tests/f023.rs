//! F023: retired methods in saved definitions: the lifting line reads as
//! viscous VLM2 and the constant-doublet panel methods as PanelP1, each with
//! one deprecation note.
use foiley_aero3d::analysis::{take_legacy_notes, Method, PlanePolarDef};

fn read(method: &str, viscous: bool) -> PlanePolarDef {
    let mut v = serde_json::to_value(PlanePolarDef::default()).unwrap();
    v["method"] = method.into();
    v["viscous"] = viscous.into();
    serde_json::from_value(v).unwrap()
}

#[test]
fn f023_retired_methods_read_as_their_replacements() {
    let _ = take_legacy_notes();
    let d = read("Llt", false);
    assert_eq!((d.method, d.viscous), (Method::Vlm2, true), "LLT used the 2D polars: viscous VLM2");
    // the flag does not leak into the next definition
    assert!(!read("Vlm2", false).viscous);
    for old in ["Panel", "TriPanel", "TriLinear"] {
        assert_eq!(read(old, false).method, Method::PanelP1, "{old}");
    }
    assert_eq!(read("PanelP1", true).method, Method::PanelP1);
    let notes = take_legacy_notes();
    assert_eq!(notes.len(), 2, "{notes:?}");
    assert!(notes.iter().any(|n| n.contains("LLT")) && notes.iter().any(|n| n.contains("PanelP1")));
    assert!(take_legacy_notes().is_empty());
    // the current names round-trip; unknown names fail
    for m in Method::ALL {
        let d = PlanePolarDef { method: m, ..Default::default() };
        assert_eq!(serde_json::from_str::<PlanePolarDef>(&serde_json::to_string(&d).unwrap()).unwrap().method, m);
    }
    assert!(serde_json::from_str::<Method>("\"Bogus\"").is_err());
}
