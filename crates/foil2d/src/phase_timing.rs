//! Exclusive, per-thread phase timings for the performance-review example.
//! Compiled out of normal builds. Worker totals can exceed elapsed wall time.
use std::cell::Cell;
use std::sync::atomic::{AtomicU64, Ordering::Relaxed};
use std::time::Instant;
use std::collections::HashMap;
use std::sync::{Arc, Mutex, OnceLock};
use crate::xfoil::{WakePack, XFoil};

#[derive(Clone, Copy)]
pub enum Phase {
    Geometry, Spec, Wake, WakeVelocity, Influence, SetBl, MarchUe, MarchDu,
    BuildUem, Ueset, Solve, Update, Viscal, Point, Wait, Pack,
}
pub const NAMES: [&str; 16] = [
    "ggcalc", "spec", "xywake", "qwcalc", "qdcalc", "setbl", "mrchue", "mrchdu",
    "build_uem", "ueset_m", "blsolv", "update", "viscal_rest", "point_rest", "recv", "wake_pack",
];
const N: usize = NAMES.len();
static NS: [AtomicU64; N] = [const { AtomicU64::new(0) }; N];
static CALLS: [AtomicU64; N] = [const { AtomicU64::new(0) }; N];
thread_local! {
    static CHILD_NS: Cell<u64> = const { Cell::new(0) };
    static LOCAL: Cell<[u64; N]> = const { Cell::new([0; N]) };
}
pub struct Timer {
    start: Instant,
    phase: Phase,
    parent_ns: u64,
}
pub fn enter(phase: Phase) -> Timer {
    Timer { start: Instant::now(), phase, parent_ns: CHILD_NS.replace(0) }
}
impl Drop for Timer {
    fn drop(&mut self) {
        let ns = self.start.elapsed().as_nanos() as u64;
        let exclusive = ns.saturating_sub(CHILD_NS.replace(self.parent_ns + ns));
        let index = self.phase as usize;
        NS[index].fetch_add(exclusive, Relaxed);
        CALLS[index].fetch_add(1, Relaxed);
        LOCAL.with(|cell| {
            let mut values = cell.get();
            values[index] += exclusive;
            cell.set(values);
        });
    }
}
pub fn local() -> [u64; N] {
    LOCAL.get()
}
pub fn merge_worker(values: [u64; N]) {
    LOCAL.with(|cell| {
        let mut total = cell.get();
        for (sum, value) in total.iter_mut().zip(values) { *sum += value; }
        cell.set(total);
    });
}
pub fn report() {
    for (i, name) in NAMES.iter().enumerate() {
        println!("{name} {} {} {}", CALLS[i].load(Relaxed), NS[i].load(Relaxed), local()[i]);
    }
    for (name, count) in [
        ("wake_hit", &HITS), ("wake_saved", &SAVED), ("conv_iters", &CONV_ITERS),
        ("failed_iters", &FAILED_ITERS), ("failed_solves", &FAILED_SOLVES),
    ] {
        println!("{name} {} 0 0", count.load(Relaxed));
    }
}

static HITS: AtomicU64 = AtomicU64::new(0);
static SAVED: AtomicU64 = AtomicU64::new(0);
static CONV_ITERS: AtomicU64 = AtomicU64::new(0);
static FAILED_ITERS: AtomicU64 = AtomicU64::new(0);
static FAILED_SOLVES: AtomicU64 = AtomicU64::new(0);
pub fn iterations(converged: bool, n: usize) {
    if converged {
        CONV_ITERS.fetch_add(n as u64, Relaxed);
    } else {
        FAILED_ITERS.fetch_add(n as u64, Relaxed);
        FAILED_SOLVES.fetch_add(1, Relaxed);
    }
}

// Experimental, process-lifetime table only enabled by the mesh example.
// Register a fixed geometry once per fresh engine. No geometry is mutable
// after setup in the fixed-speed workloads admitted by that example.
#[derive(Debug, Default)]
pub struct ReviewWakes(Mutex<HashMap<u64, Arc<WakePack>>>);
impl ReviewWakes {
    pub fn for_fixed_geometry(xf: &XFoil) -> Arc<Self> {
        static FOILS: OnceLock<Mutex<HashMap<Vec<u64>, Arc<ReviewWakes>>>> = OnceLock::new();
        let mut key = vec![xf.n as u64, xf.solver_version as u64, xf.sharp as u64,
                           xf.waklen.to_bits(), xf.chord.to_bits(), xf.qinf.to_bits()];
        for field in [&xf.x, &xf.y, &xf.xp, &xf.yp, &xf.nx, &xf.ny, &xf.s, &xf.apanel] {
            key.extend(field[1..=xf.n].iter().map(|v| v.to_bits()));
        }
        FOILS.get_or_init(Default::default).lock().unwrap().entry(key).or_default().clone()
    }
    pub fn get(&self, alfa: f64) -> Option<Arc<WakePack>> {
        let found = self.0.lock().unwrap().get(&alfa.to_bits()).cloned();
        if found.is_some() { HITS.fetch_add(1, Relaxed); }
        found
    }
    pub fn save(&self, xf: &XFoil) {
        self.0.lock().unwrap().entry(xf.alfa.to_bits()).or_insert_with(|| {
            SAVED.fetch_add(1, Relaxed);
            Arc::new(xf.wake_pack())
        });
    }
}
