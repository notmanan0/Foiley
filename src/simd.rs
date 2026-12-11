//! Explicit SIMD kernels (AVX2 with runtime detection, scalar fallback).
//! Multiplication and subtraction are kept as separate instructions (no FMA
//! contraction) so results are bit-identical to the scalar Fortran.
//!
//! `FOILEY_SIMD=0` forces the scalar path.  It is honoured only in builds
//! without compile-time AVX2: `.cargo/config.toml`'s `target-cpu=native`
//! hard-enables AVX2 on an AVX2 machine, and such a build always takes the
//! AVX2 path (see [`mode`]).

#[cfg(target_arch = "x86_64")]
use std::arch::x86_64::*;

#[inline(always)]
fn has_avx2() -> bool {
    #[cfg(all(target_arch = "x86_64", target_feature = "avx2"))]
    {
        true
    }
    #[cfg(all(target_arch = "x86_64", not(target_feature = "avx2")))]
    {
        static F: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
        *F.get_or_init(|| !simd_off() && is_x86_feature_detected!("avx2"))
    }
    #[cfg(not(target_arch = "x86_64"))]
    {
        false
    }
}

/// `FOILEY_SIMD=0` in the environment.
fn simd_off() -> bool {
    std::env::var("FOILEY_SIMD").is_ok_and(|v| v.trim() == "0")
}

/// Which kernels this process uses: "avx2 (compile-time)" (FOILEY_SIMD is
/// ignored), "avx2 (runtime)", "scalar (FOILEY_SIMD=0)" or "scalar".
pub fn mode() -> &'static str {
    if cfg!(all(target_arch = "x86_64", target_feature = "avx2")) {
        "avx2 (compile-time)"
    } else if has_avx2() {
        "avx2 (runtime)"
    } else if simd_off() {
        "scalar (FOILEY_SIMD=0)"
    } else {
        "scalar"
    }
}

/// d[l] = (((d[l] - c0*p0[l]) - c1*p1[l]) - ...)  for l in 0..n
///
/// # Safety
/// `d` must be valid for n writes, each `ps[o]` valid for n reads, and `d`
/// must not overlap any `ps[o]`.
#[inline]
pub unsafe fn multi_axmy(d: *mut f64, cs: &[f64], ps: &[*const f64], n: usize) {
    #[cfg(target_arch = "x86_64")]
    if has_avx2() {
        return multi_axmy_avx2(d, cs, ps, n);
    }
    multi_axmy_scalar(d, cs, ps, n, 0);
}

#[inline(always)]
unsafe fn multi_axmy_scalar(d: *mut f64, cs: &[f64], ps: &[*const f64], n: usize, start: usize) {
    for l in start..n {
        let mut x = *d.add(l);
        for (c, p) in cs.iter().zip(ps.iter()) {
            x -= *c * *p.add(l);
        }
        *d.add(l) = x;
    }
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
unsafe fn multi_axmy_avx2(d: *mut f64, cs: &[f64], ps: &[*const f64], n: usize) {
    let nop = cs.len();
    let mut l = 0;
    while l + 16 <= n {
        let mut x0 = _mm256_loadu_pd(d.add(l));
        let mut x1 = _mm256_loadu_pd(d.add(l + 4));
        let mut x2 = _mm256_loadu_pd(d.add(l + 8));
        let mut x3 = _mm256_loadu_pd(d.add(l + 12));
        for o in 0..nop {
            let c = _mm256_set1_pd(*cs.get_unchecked(o));
            let p = ps.get_unchecked(o).add(l);
            x0 = _mm256_sub_pd(x0, _mm256_mul_pd(c, _mm256_loadu_pd(p)));
            x1 = _mm256_sub_pd(x1, _mm256_mul_pd(c, _mm256_loadu_pd(p.add(4))));
            x2 = _mm256_sub_pd(x2, _mm256_mul_pd(c, _mm256_loadu_pd(p.add(8))));
            x3 = _mm256_sub_pd(x3, _mm256_mul_pd(c, _mm256_loadu_pd(p.add(12))));
        }
        _mm256_storeu_pd(d.add(l), x0);
        _mm256_storeu_pd(d.add(l + 4), x1);
        _mm256_storeu_pd(d.add(l + 8), x2);
        _mm256_storeu_pd(d.add(l + 12), x3);
        l += 16;
    }
    while l + 4 <= n {
        let mut x0 = _mm256_loadu_pd(d.add(l));
        for o in 0..nop {
            let c = _mm256_set1_pd(*cs.get_unchecked(o));
            x0 = _mm256_sub_pd(x0, _mm256_mul_pd(c, _mm256_loadu_pd(ps.get_unchecked(o).add(l))));
        }
        _mm256_storeu_pd(d.add(l), x0);
        l += 4;
    }
    multi_axmy_scalar(d, cs, ps, n, l);
}

/// x[j] -= c * p[j] for j in 0..16 (separate mul and sub).
///
/// # Safety
/// `p` must be valid for 16 reads.
#[inline(always)]
pub unsafe fn axmy16(x: &mut [f64; 16], c: f64, p: *const f64) {
    #[cfg(target_arch = "x86_64")]
    if has_avx2() {
        return axmy16_avx2(x, c, p);
    }
    for j in 0..16 {
        x[j] -= c * *p.add(j);
    }
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
unsafe fn axmy16_avx2(x: &mut [f64; 16], c: f64, p: *const f64) {
    let cv = _mm256_set1_pd(c);
    let xp = x.as_mut_ptr();
    for k in 0..4 {
        let v = _mm256_loadu_pd(xp.add(4 * k));
        let w = _mm256_mul_pd(cv, _mm256_loadu_pd(p.add(4 * k)));
        _mm256_storeu_pd(xp.add(4 * k), _mm256_sub_pd(v, w));
    }
}
