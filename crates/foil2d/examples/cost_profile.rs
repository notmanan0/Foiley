//! Run one production workload per process. Optional timings are nanoseconds.
use foiley_foil2d::batch::{re_list_geometric, run_batch, BatchCase};
use foiley_foil2d::{analyze, AnalysisSettings, Foil, Sweep};
use foiley_core::Progress;
use std::time::Instant;

fn main() {
    let workload = std::env::args().nth(1).expect("short, mesh, or script");
    let start = Instant::now();
    if workload == "script" {
        let mut session = foiley_foil2d::script::Session::new(foiley_foil2d::script::Input::stdin());
        session.run(None);
        foiley_foil2d::flush_out();
    } else {
        let settings = AnalysisSettings::default();
        let progress = Progress::new();
        let polars = match workload.as_str() {
            "short" => vec![analyze(&Foil::naca("4412").unwrap(), &AnalysisSettings { re: 3e5, ..settings },
                &Sweep::Alpha { from: -4.0, to: 15.0, step: 1.0 }, &progress).unwrap().0],
            "mesh" => {
                let foils = [Foil::naca("0012").unwrap(), Foil::naca("4412").unwrap()];
                let cases: Vec<_> = re_list_geometric(2e5, 1e6, 6).into_iter()
                    .map(|re| BatchCase { re, mach: 0.0, ncrit: 9.0 }).collect();
                run_batch(&foils, &cases, &settings, &Sweep::Alpha { from: -4.0, to: 10.25, step: 0.25 },
                    &progress, &|_| {}).into_iter().map(|r| r.polar.unwrap()).collect()
            }
            _ => panic!("use short, mesh, or script"),
        };
        let mut dump = String::new();
        let mut signature = 0u64;
        let mut saved = 0;
        let mut failed = 0;
        for polar in polars {
            saved += polar.points.len();
            failed += polar.failed.len();
            for p in &polar.points {
                dump += &format!("{}|{} {:?} {:?} {:?} {:?} {:?} {:?}\n", polar.foil, polar.re, p.alpha, p.cl, p.cd, p.cm, p.xtr_top, p.xtr_bot);
            }
            for p in polar.points {
                for x in [p.alpha, p.cl, p.cd, p.cm, p.xtr_top, p.xtr_bot] {
                    signature = signature.wrapping_mul(1099511628211).wrapping_add(x.to_bits());
                }
            }
        }
        println!("rows {saved} failed {failed} signature {signature:016x}");
        if let Ok(path) = std::env::var("FOILEY_DUMP_POINTS") {
            std::fs::write(path, dump).unwrap();
        }
    }
    println!("wall_ns {}", start.elapsed().as_nanos());
    #[cfg(feature = "phase-timing")]
    foiley_foil2d::phase_timing::report();
}
