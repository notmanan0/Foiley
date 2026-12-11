//! Epsilon and psi functions of the NACA 6- and 6A-series thickness forms,
//! 201 points each at phi = 0, pi/200, ..., pi.
//!
//! The values are the 1995 NASA Langley tables as distributed with Ralph
//! Carmichael's public-domain NACA456 program (Public Domain Aeronautical
//! Software, module `EpsilonPsi`, AIAA 2001-5235).  Index order:
//! 63, 64, 65, 66, 67, 63A, 64A, 65A.

//! Stored losslessly as little-endian `u16` hundred-thousandths (every value
//! has five decimals and lies in 0 ..= 0.25269): EPS for the eight series,
//! then PSI.

const N: usize = 201 * 8;
static RAW: &[u8; 4 * N] = include_bytes!("naca6_data.bin");

fn tables() -> &'static [[[f64; 201]; 8]; 2] {
    static T: std::sync::OnceLock<Box<[[[f64; 201]; 8]; 2]>> = std::sync::OnceLock::new();
    T.get_or_init(|| {
        let mut t = Box::new([[[0.0; 201]; 8]; 2]);
        for (k, &bytes) in RAW.as_chunks::<2>().0.iter().enumerate() {
            t[k / N][(k % N) / 201][k % 201] = u16::from_le_bytes(bytes) as f64 / 100_000.0;
        }
        t
    })
}

/// Epsilon function of series `k` (63, 64, 65, 66, 67, 63A, 64A, 65A).
pub(super) fn eps(k: usize) -> &'static [f64; 201] {
    &tables()[0][k]
}

/// Psi function of series `k`.
pub(super) fn psi(k: usize) -> &'static [f64; 201] {
    &tables()[1][k]
}
