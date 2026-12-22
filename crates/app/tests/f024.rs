//! F024: CAD import (STL here; STEP through the foiley-import companion, whose
//! own tests cover STEP jobs) runs as a job in
//! the job manager, with owned input bytes, progress, cancel, and errors and
//! notes reported through the job instead of being swallowed on the UI thread.

use foiley_app::jobs::{CadFormat, CadImport, JobKind, JobManager, JobOutput, JobStatus};
use foiley_core::{LogLevel, Vec3};
use foiley_aero3d::{Fuse, Plane};

const BOX_STEP: &str = "ISO-10303-21;\nHEADER;\nENDSEC;\nDATA;\n\
#1=CARTESIAN_POINT('',(0.,0.,0.));#2=CARTESIAN_POINT('',(0.,1.,0.));#3=CARTESIAN_POINT('',(1.,0.,0.));#4=CARTESIAN_POINT('',(1.,1.,0.5));\n\
#5=B_SPLINE_SURFACE_WITH_KNOTS('',1,1,((#1,#2),(#3,#4)),.UNSPECIFIED.,.F.,.F.,.F.,(2,2),(2,2),(0.,1.),(0.,1.),.UNSPECIFIED.);\n\
ENDSEC;\nEND-ISO-10303-21;\n";

fn request(format: CadFormat, bytes: &[u8], body: usize) -> CadImport {
    CadImport { name: "part".into(), format, bytes: bytes.to_vec(), unit: None, target_triangles: 200, body }
}

#[test]
fn f024_cad_import_is_job() {
    let mut m = JobManager::new(2);

    // a bad file fails visibly: terminal Failed status with the reader's message, logged as an error
    let bad = m.submit("import garbage.stl", JobKind::CadImport(request(CadFormat::Stl, b"garbage", 0)));
    let st = m.wait(bad.id, |_| {});
    let JobStatus::Failed(msg) = st else { panic!("bad file must fail, got {st:?}") };
    assert!(msg.contains("STL") || msg.contains("triangle"), "error names the problem: {msg}");
    let log = bad.progress.drain_log();
    assert!(log.iter().any(|l| l.level == LogLevel::Error && l.text.contains(&msg)), "error reaches the log: {log:?}");
    assert!(bad.take_output().is_none());

    // STEP bodies are read by the foiley-import companion: without it the
    // job fails with a message that names it
    std::env::set_var("FOILEY_IMPORT", std::env::temp_dir().join("no-such-foiley-import"));
    let step = m.submit("import part.step", JobKind::CadImport(request(CadFormat::Step, BOX_STEP.as_bytes(), 0)));
    let JobStatus::Failed(msg) = m.wait(step.id, |_| {}) else { panic!("STEP without the companion must fail") };
    assert!(msg.contains("foiley-import"), "{msg}");

    // an STL body fills the requested body and keeps body 0
    let tet = foiley_aero3d::cad::write_stl(&[[Vec3::ZERO, Vec3::Y, Vec3::X], [Vec3::ZERO, Vec3::X, Vec3::Z], [Vec3::X, Vec3::Y, Vec3::Z], [Vec3::ZERO, Vec3::Z, Vec3::Y]], "tet");
    let good = m.submit("import part.stl", JobKind::CadImport(request(CadFormat::Stl, &tet, 1)));
    assert_eq!(m.wait(good.id, |_| {}), JobStatus::Done);
    let Some(JobOutput::CadImport(r)) = good.take_output() else { panic!("expected a CAD import output") };
    let mut p = Plane::default_plane("n0012", "n0012");
    p.fuses = vec![Fuse::default_pod()];
    let pod = p.fuses[0].clone();
    let summary = r.apply(&mut p).unwrap();
    assert!(summary.contains("triangles"));
    assert_eq!(p.fuses.len(), 2);
    assert_eq!(p.fuses[0], pod);

    // STL has no unit: taking metres is said in the summary and the log, and
    // is not repeated once a unit is chosen
    assert!(summary.contains("read as metres, 1.000 m long") && summary.contains("inches 0.025 m"), "{summary}");
    assert!(good.progress.drain_log().iter().any(|l| l.level == LogLevel::Warn && l.text.contains("read as metres")));
    let j = m.submit("import part.stl", JobKind::CadImport(CadImport { unit: Some(0.3048), ..request(CadFormat::Stl, &tet, 1) }));
    assert_eq!(m.wait(j.id, |_| {}), JobStatus::Done);
    let Some(JobOutput::CadImport(r)) = j.take_output() else { panic!("expected a CAD import output") };
    assert!(!r.apply(&mut p).unwrap().contains("read as metres"));
    assert!((p.fuses[1].length() - 0.3048).abs() < 1e-7);
    assert_eq!(foiley_app::jobs::parse_unit("FT"), Ok(Some(0.3048)));
    assert_eq!(foiley_app::jobs::parse_unit("auto"), Ok(None));
    assert!(foiley_app::jobs::parse_unit("-1").is_err() && foiley_app::jobs::parse_unit("yard").is_err());

    // a cancelled import ends Cancelled, not Done
    let big: Vec<u8> = {
        let t: Vec<[Vec3; 3]> = (0..200_000).map(|i| {
            let x = i as f64 * 1e-3;
            [Vec3::new(x, 0.0, 0.0), Vec3::new(x + 1e-3, 0.0, 0.0), Vec3::new(x, 1.0, 0.0)]
        }).collect();
        foiley_aero3d::cad::write_stl(&t, "big")
    };
    let j = m.submit("import big.stl", JobKind::CadImport(request(CadFormat::Stl, &big, 0)));
    j.cancel();
    assert_eq!(m.wait(j.id, |_| {}), JobStatus::Cancelled);

    // the format comes from the file extension
    assert_eq!(CadFormat::from_path(std::path::Path::new("a/b.STP")), Some(CadFormat::Step));
    assert_eq!(CadFormat::from_path(std::path::Path::new("b.stl")), Some(CadFormat::Stl));
    assert_eq!(CadFormat::from_path(std::path::Path::new("b.obj")), None);
}
