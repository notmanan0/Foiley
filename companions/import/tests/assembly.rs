//! STEP assemblies, units and encodings.  `assembly.stp` and
//! `assembly_mapped.stp` are written by tests/data/cad/make_fixtures.py; the
//! expected boxes follow from the placements described there.

use foiley_app::companion::step_triangles;
use foiley_core::{Progress, Vec3};
use foiley_import::step::{import_step, read_step_target, StepImport, StepOptions};
use std::f64::consts::PI;
use std::path::{Path, PathBuf};

#[path = "common/cad_check.rs"]
mod cad_check;

const BOX: f64 = 0.4 * 0.2 * 0.1;
const ROD: f64 = PI * 0.05 * 0.05 * 0.3;

fn path(name: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../../tests/data/cad").join(name)
}

fn text(name: &str) -> String {
    std::fs::read_to_string(path(name)).unwrap()
}

fn import(text: &str) -> StepImport {
    import_step(text, &StepOptions { rel_chord_tol: 1e-5, ..Default::default() }, &Progress::none()).unwrap()
}

/// Bounding box and volume of every body, in order of the box's corner.
fn bodies(r: &StepImport) -> Vec<([f64; 6], f64)> {
    let n = r.mesh.shell.iter().max().unwrap() + 1;
    let mut out: Vec<([f64; 6], f64)> = (0..n)
        .map(|b| {
            let mut e = [f64::INFINITY, f64::INFINITY, f64::INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY];
            let mut vol = 0.0;
            for (t, _) in r.mesh.triangles.iter().zip(&r.mesh.shell).filter(|(_, &s)| s == b) {
                let p = t.map(|i| r.mesh.vertices[i as usize]);
                vol += p[0].dot(p[1].cross(p[2])) / 6.0;
                for q in p {
                    for (k, c) in [q.x, q.y, q.z].into_iter().enumerate() {
                        e[k] = e[k].min(c);
                        e[k + 3] = e[k + 3].max(c);
                    }
                }
            }
            (e, vol)
        })
        .collect();
    out.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap());
    out
}

fn assert_bodies(r: &StepImport, mut want: Vec<([f64; 6], f64)>) {
    want.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap());
    let got = bodies(r);
    assert_eq!(got.len(), want.len(), "{got:?}");
    for (g, w) in got.iter().zip(&want) {
        // round sides are chords of the circle, up to 1e-4 inside it
        assert!(g.0.iter().zip(&w.0).all(|(a, b)| (a - b).abs() < 1e-4), "{g:?} vs {w:?}");
        assert!((g.1 / w.1 - 1.0).abs() < 2e-3, "volume {} vs {}", g.1, w.1);
    }
    let rep = cad_check::check_mesh(&r.mesh);
    assert!(rep.watertight() && rep.oriented() && rep.components == want.len(), "{}", rep.summary());
}

fn expected() -> Vec<([f64; 6], f64)> {
    vec![
        // the pair where it was drawn: box turned about z, rod along -z
        ([0.3, -0.1, 0.0, 0.5, 0.3, 0.1], BOX),
        ([-0.05, -0.05, 0.7, 0.05, 0.05, 1.0], ROD),
        // the pair again, (x, y, z) -> (3 + x, -z, y)
        ([3.3, -0.1, -0.1, 3.5, 0.0, 0.3], BOX),
        ([2.95, -1.0, -0.05, 3.05, -0.7, 0.05], ROD),
        // the box alone, its relationship written assembly first
        ([-2.1, 0.0, 0.0, -1.7, 0.2, 0.1], BOX),
    ]
}

#[test]
fn nested_assembly_with_repeats_and_two_units() {
    let r = import(&text("assembly.stp"));
    assert_bodies(&r, expected());
    assert!(r.notes[0].contains("5 body(ies)"), "{:?}", r.notes);
    assert!(r.notes.iter().any(|n| n.contains("2 part(s) placed 5 time(s)")), "{:?}", r.notes);
}

#[test]
fn mapped_items_move_scale_and_mirror() {
    let r = import(&text("assembly_mapped.stp"));
    assert_bodies(
        &r,
        vec![
            ([0.0, 0.0, 0.0, 0.4, 0.2, 0.1], BOX),
            ([0.8, -0.1, 0.0, 1.0, 0.3, 0.1], BOX),
            ([-0.6, -0.1, 0.9, 0.0, 0.1, 1.1], 8.0 * ROD),
        ],
    );
}

/// Tolerances follow the size of the whole assembly, but a rod 1/300 of it
/// long is still round.
#[test]
fn small_parts_of_a_wide_assembly_keep_their_shape() {
    let far = text("assembly.stp").replace("(3.,0.,0.)", "(90.,0.,0.)");
    let r = import_step(&far, &StepOptions::default(), &Progress::none()).unwrap();
    let rods: Vec<f64> = bodies(&r).into_iter().map(|b| b.1).filter(|v| *v < 0.5 * BOX).collect();
    assert_eq!(rods.len(), 2);
    assert!(rods.iter().all(|v| (v / ROD - 1.0).abs() < 0.06), "{rods:?} vs {ROD}");
}

/// Replace the one entity line that contains `key`.
fn edit(text: &str, key: &str, f: impl Fn(&str) -> String) -> String {
    let hits: Vec<&str> = text.lines().filter(|l| l.contains(key)).collect();
    assert!(!hits.is_empty(), "no {key}");
    text.replacen(hits[0], &f(hits[0]), 1)
}

#[test]
fn odd_assembly_files() {
    let good = text("assembly.stp");
    // the axis systems listed in the wrong order for their representations
    let swapped = edit(&good, "ITEM_DEFINED_TRANSFORMATION", |l| {
        let (head, args) = l.split_once("'','',").unwrap();
        let (a, b) = args.trim_end_matches(");").split_once(',').unwrap();
        format!("{head}'','',{b},{a});")
    });
    assert_ne!(swapped, good);
    assert_bodies(&import(&swapped), expected());

    // the same occurrence twice is one body
    let rel = good.lines().rfind(|l| l.contains("REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION")).unwrap();
    let pds = good.lines().rfind(|l| l.contains("CONTEXT_DEPENDENT_SHAPE_REPRESENTATION")).unwrap().rsplit(',').next().unwrap();
    let copy = format!("#9001={}\n#9002=CONTEXT_DEPENDENT_SHAPE_REPRESENTATION(#9001,{pds}\nENDSEC;\nEND-ISO", rel.split_once('=').unwrap().1);
    let r = import(&good.replace("ENDSEC;\nEND-ISO", &copy).replace("ENDSEC;\r\nEND-ISO", &copy));
    assert_bodies(&r, expected());
    assert!(r.notes.iter().any(|n| n.contains("1 part(s) repeated at the same place")), "{:?}", r.notes);

    // a placement that cannot be read is reported
    let r = import(&edit(&good, "ITEM_DEFINED_TRANSFORMATION", |l| format!("{}=ITEM_DEFINED_TRANSFORMATION('','',$,$);", l.split_once('=').unwrap().0)));
    assert!(r.notes.iter().any(|n| n.contains("1 part position(s) could not be read")), "{:?}", r.notes);

    // an occurrence without a position is reported
    let r = import(&edit(&good, "CONTEXT_DEPENDENT_SHAPE_REPRESENTATION", |_| String::new()));
    assert!(r.notes.iter().any(|n| n.contains("1 assembly component(s) have no position")), "{:?}", r.notes);
}

#[test]
fn an_assembly_inside_itself_is_an_error() {
    let good = text("assembly_mapped.stp");
    // the mapped box representation shows the assembly's own map
    let id = |key: &str| good.lines().find(|l| l.contains(key)).unwrap().split_once('=').unwrap().0.to_string();
    let top = id("REPRESENTATION('top'");
    let axis = id("AXIS2_PLACEMENT_3D");
    let box_rep = good.lines().find(|l| l.contains("REPRESENTATION('box'")).unwrap();
    let looped = good.replace(box_rep, &format!("{}\n#9001=REPRESENTATION_MAP({axis},{top});\n#9002=MAPPED_ITEM('',#9001,{axis});", box_rep.replacen("(#", "(#9002,#", 1)));
    let e = read_step_target(&looped, 500).unwrap_err();
    assert!(e.contains("contains itself"), "{e}");
}

fn length(t: &[[Vec3; 3]]) -> f64 {
    let (lo, hi) = foiley_aero3d::cad::bbox(t);
    hi.x - lo.x
}

/// A chosen unit is the unit of the file's numbers: it replaces the declared
/// one instead of multiplying it.
#[test]
fn chosen_unit_replaces_the_declared_one() {
    std::env::set_var("FOILEY_IMPORT", env!("CARGO_BIN_EXE_foiley-import"));
    let read = |name: &str, unit| step_triangles(&path(name), 500, unit, &Progress::none()).unwrap();
    // 2000 mm long
    let (auto, notes) = read("box_hole.stp", None);
    assert!((length(&auto) - 2.0).abs() < 1e-12);
    assert_eq!(read("box_hole.stp", Some(1e-3)), (auto, notes));
    let (inch, notes) = read("box_hole.stp", Some(0.0254));
    assert!((length(&inch) - 50.8).abs() < 1e-9);
    assert!(notes.iter().any(|n| n.contains("says its unit is 0.001 m; read as 0.0254 m")), "{notes:?}");
    // parts in other units keep their size relative to the rest
    let (auto, half) = (read("assembly.stp", None).0, read("assembly.stp", Some(0.5)).0);
    assert!((length(&half) / length(&auto) - 0.5).abs() < 1e-9);
    // the flow5 fuselage is in feet, and flow5's STL of it has no unit
    let step = read("pw5_2024-06-27T20_19_49.010Z.stp", None).0;
    assert_eq!(read("pw5_2024-06-27T20_19_49.010Z.stp", Some(0.3048)).0.len(), step.len());
    let mut p = foiley_app::Project::new("p");
    p.planes.push(foiley_aero3d::Plane::default_plane("n0012", "n0012"));
    p.import_fuselage(&path("pw5_fuse.stl"), 0, Some(0.3048), 500).unwrap();
    assert!((p.planes[0].fuses[0].length() / length(&step) - 1.0).abs() < 5e-3);
    p.import_fuselage(&path("pw5_2024-06-27T20_19_49.010Z.stp"), 0, Some(0.3048), 500).unwrap();
    assert!((p.planes[0].fuses[0].length() - length(&step)).abs() < 1e-9);
}

#[test]
fn names_in_other_encodings_and_missing_units() {
    std::env::set_var("FOILEY_IMPORT", env!("CARGO_BIN_EXE_foiley-import"));
    let dir = std::env::temp_dir().join(format!("foiley-step-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    // "Flügel" in Latin-1
    let mut bytes = Vec::new();
    for (i, part) in text("box_hole.stp").split("('box_hole'").enumerate() {
        if i > 0 {
            bytes.extend(b"('Fl\xfcgel'");
        }
        bytes.extend(part.as_bytes());
    }
    assert!(String::from_utf8(bytes.clone()).is_err());
    let file = dir.join("latin1.stp");
    std::fs::write(&file, bytes).unwrap();
    let got = step_triangles(&file, 500, None, &Progress::none()).unwrap();
    let want = step_triangles(&path("box_hole.stp"), 500, None, &Progress::none()).unwrap();
    assert_eq!(got, want);
    std::fs::remove_dir_all(&dir).unwrap();

    let plain = text("sphere.stp").replace("GLOBAL_UNIT_ASSIGNED_CONTEXT", "OTHER_CONTEXT");
    let (_, notes) = read_step_target(&plain, 500).unwrap();
    assert!(notes.iter().any(|n| n.contains("does not say its length unit")), "{notes:?}");
}
