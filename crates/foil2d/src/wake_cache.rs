//! Wake packets (wake trajectory, wake-panel velocities and the full DIJ
//! source-influence matrix) shared between engines on one fixed geometry.
//!
//! In a fixed-speed polar mesh every Reynolds number of a foil revisits the
//! same angles of attack; the wake and DIJ at an angle depend only on the
//! geometry, the wake length and the angle, so the first engine to build
//! them stores a copy and the others install it instead of repeating
//! XYWAKE / QWCALC / QDCALC.  Installed packets are the exact bits the
//! engine would compute (validated on the 696-point review mesh: all 805
//! attempts byte-identical).
//!
//! Bounded LRU: the least recently used packets are dropped once the
//! stored matrices exceed the byte budget.  Concurrent builds of one angle
//! may race; the first stored copy wins and the results are identical.

use crate::xfoil::{WakePack, XFoil};
use std::collections::HashMap;
use std::sync::{Arc, Mutex};

/// Default budget: 64 MB of stored wake data per prepared foil.
pub const DEFAULT_BYTES: usize = 64 << 20;

#[derive(Debug)]
pub struct WakeCache {
    cap: usize,
    inner: Mutex<Inner>,
}

#[derive(Debug, Default)]
struct Inner {
    /// (angle bits, Mach bits) -> packet and last use
    map: HashMap<(u64, u64), (Arc<WakePack>, u64)>,
    tick: u64,
    bytes: usize,
}

fn bytes_of(p: &WakePack) -> usize {
    8 * (p.dij.d.len() + 8 * p.nw) + 128
}

impl WakeCache {
    pub fn new(cap_bytes: usize) -> Arc<Self> {
        Arc::new(WakeCache { cap: cap_bytes, inner: Mutex::new(Inner::default()) })
    }

    /// The packet for this engine's angle and Mach number, if stored.
    pub fn get(&self, xf: &XFoil) -> Option<Arc<WakePack>> {
        let mut g = self.inner.lock().unwrap_or_else(|e| e.into_inner());
        g.tick += 1;
        let t = g.tick;
        g.map.get_mut(&(xf.alfa.to_bits(), xf.minf.to_bits())).map(|e| {
            e.1 = t;
            e.0.clone()
        })
    }

    /// Store the engine's freshly built wake (no-op when already stored).
    pub fn save(&self, xf: &XFoil) {
        let key = (xf.alfa.to_bits(), xf.minf.to_bits());
        let mut g = self.inner.lock().unwrap_or_else(|e| e.into_inner());
        if g.map.contains_key(&key) {
            return;
        }
        let p = Arc::new(xf.wake_pack());
        let b = bytes_of(&p);
        g.tick += 1;
        let t = g.tick;
        g.bytes += b;
        g.map.insert(key, (p, t));
        while g.bytes > self.cap && g.map.len() > 1 {
            let oldest = *g.map.iter().min_by_key(|(_, (_, t))| *t).map(|(k, _)| k).unwrap();
            if let Some((p, _)) = g.map.remove(&oldest) {
                g.bytes -= bytes_of(&p);
            }
        }
    }

    /// Stored packets and their bytes.
    pub fn stats(&self) -> (usize, usize) {
        let g = self.inner.lock().unwrap_or_else(|e| e.into_inner());
        (g.map.len(), g.bytes)
    }
}

/// When a library analysis abandons a Newton iteration that has stalled:
/// after `after` iterations, if the residual is still above `floor` and the
/// best of the last `window` iterations is not below `gain` times the best
/// before them (or the residual is not finite).  The point then goes to the
/// recovery strategies sooner; a converged point is converged by XFoil's own
/// test (RMSBL < 1e-4) whatever this does.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Stall {
    pub after: usize,
    pub window: usize,
    pub floor: f64,
    pub gain: f64,
}

impl Default for Stall {
    fn default() -> Self {
        let env = |k: &str, d: f64| std::env::var(k).ok().and_then(|v| v.parse().ok()).unwrap_or(d);
        Stall { after: env("FOILEY_STALL_AFTER", 20.0) as usize, window: env("FOILEY_STALL_WINDOW", 10.0) as usize, floor: env("FOILEY_STALL_FLOOR", 1e-3), gain: env("FOILEY_STALL_GAIN", 0.5) }
    }
}

impl Stall {
    /// Whether the residual history (one entry per iteration) is hopeless.
    pub fn hopeless(&self, h: &[f64]) -> bool {
        let last = *h.last().unwrap_or(&0.0);
        if !last.is_finite() {
            return true;
        }
        let k = h.len();
        if k < self.after.max(self.window + 1) || last < self.floor {
            return false;
        }
        let min = |s: &[f64]| s.iter().copied().fold(f64::INFINITY, f64::min);
        min(&h[k - self.window..]) >= self.gain * min(&h[..k - self.window])
    }
}

/// `FOILEY_EXACT=1`: keep XFoil's own iteration and recompute everything
/// (disables the wake cache and early abandoning of hopeless iterations).
pub fn exact_mode() -> bool {
    static F: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *F.get_or_init(|| std::env::var("FOILEY_EXACT").is_ok_and(|v| v.trim() == "1"))
}
