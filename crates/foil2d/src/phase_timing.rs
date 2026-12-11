//! Exclusive, per-thread phase timings for the performance-review example.
//! Compiled out of normal builds. Worker totals can exceed elapsed wall time.
use std::cell::Cell;
use std::sync::atomic::{AtomicU64, Ordering::Relaxed};
use std::time::Instant;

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

pub fn wake_hit() {
    HITS.fetch_add(1, Relaxed);
}
