use super::{par, DenseMatrix, LinalgError};
use crate::progress::Progress;
use faer::dyn_stack::{MemBuffer, MemStack};
use faer::linalg::lu::partial_pivoting::{factor, solve};
use faer::reborrow::{Reborrow, ReborrowMut};
use faer::{Accum, MatMut, MatRef};
use rayon::prelude::*;

/// LU factorisation with partial pivoting (in place).
pub struct Lu {
    lu: DenseMatrix,
    fwd: Vec<usize>,
    bwd: Vec<usize>,
    /// min|u_ii| / max|u_ii| over the diagonal of U.  This is only a crude
    /// warning sign: it is neither a pivot-growth factor nor a condition
    /// number (use `cond1_estimate`).  Formerly `pivot_ratio`.
    pub diag_ratio: f64,
    /// ||A||_1 of the matrix before factorisation (max column sum).
    pub norm1: f64,
}

/// Below this size `Lu::factor_with` uses the single faer call.
pub const BLOCKED_LU_MIN: usize = 2000;

static BLOCKED_MIN: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(BLOCKED_LU_MIN);

/// Override the size from which `Lu::factor_with` uses the blocked LU
/// (process-wide; for tests and benchmarks: `usize::MAX` = never).
pub fn set_blocked_lu_min(n: usize) {
    BLOCKED_MIN.store(n, std::sync::atomic::Ordering::Relaxed);
}
/// Column panel width of the blocked LU.
pub const BLOCKED_LU_PANEL: usize = 128;
/// Work per uninterruptible Schur-update tile, in flops (sets the tile
/// width from the trailing height, so the longest step stays a few tens of
/// milliseconds on a desktop CPU).
pub const BLOCKED_LU_TILE_FLOPS: f64 = 4e9;

/// Transpositions (i, j), i < j, that turn the identity into `target` when
/// applied in order to an array (so `a[i]` becomes `a[target[i]]`).
fn transpositions(target: &[usize]) -> Vec<(usize, usize)> {
    let m = target.len();
    let mut cur: Vec<usize> = (0..m).collect();
    let mut pos: Vec<usize> = (0..m).collect();
    let mut out = Vec::new();
    for i in 0..m {
        let v = target[i];
        let p = pos[v];
        if p != i {
            let u = cur[i];
            cur.swap(i, p);
            pos[u] = p;
            pos[v] = i;
            out.push((i, p));
        }
    }
    out
}

/// Right-looking blocked LU with partial pivoting, cancellable between
/// steps.  For each column panel: faer LU of the tall panel, the panel's row
/// swaps on the other columns (column-parallel), then for each tile of
/// trailing columns a unit-lower triangular solve for U12 and the Schur
/// update A22 -= L21 U12 as one parallel faer matmul, with a cancellation
/// check between tiles.  Leaves P A = L U in `a`; returns the row order
/// (`perm[i]` = original row now at position i).
fn blocked_lu(a: &mut DenseMatrix, nb: usize, tile_flops: f64, prog: &Progress) -> Result<Vec<usize>, LinalgError> {
    let n = a.rows;
    let p = par();
    let mut perm: Vec<usize> = (0..n).collect();
    let (mut pf, mut pb) = (vec![0usize; n], vec![0usize; n]);
    let mut mem = MemBuffer::new(factor::lu_in_place_scratch::<usize, f64>(n, nb.min(n), p, Default::default()));
    let mut k = 0;
    while k < n {
        if prog.is_cancelled() {
            return Err(LinalgError::Cancelled);
        }
        let b = nb.min(n - k);
        let m = n - k;
        {
            let panel = a.as_mut().submatrix_mut(k, k, m, b);
            factor::lu_in_place(panel, &mut pf[..m], &mut pb[..m], p, MemStack::new(&mut mem), Default::default());
        }
        let swaps = transpositions(&pf[..m]);
        if !swaps.is_empty() {
            a.data.par_chunks_mut(n).enumerate().filter(|(j, _)| *j < k || *j >= k + b).for_each(|(_, col)| {
                for &(i, j) in &swaps {
                    col.swap(k + i, k + j);
                }
            });
            for &(i, j) in &swaps {
                perm.swap(k + i, k + j);
            }
        }
        let rest = n - k - b;
        if rest > 0 {
            let t = ((tile_flops / (2.0 * m as f64 * b as f64)) as usize).max(64).min(rest);
            let mut c0 = k + b;
            while c0 < n {
                if prog.is_cancelled() {
                    return Err(LinalgError::Cancelled);
                }
                let w = t.min(n - c0);
                let am = a.as_mut();
                let (left, right) = am.split_at_col_mut(c0);
                let lp = left.rb().submatrix(k, k, m, b);
                let (l11, l21) = (lp.submatrix(0, 0, b, b), lp.submatrix(b, 0, m - b, b));
                let tile = right.submatrix_mut(k, 0, m, w);
                let (mut a12, a22) = tile.split_at_row_mut(b);
                faer::linalg::triangular_solve::solve_unit_lower_triangular_in_place(l11, a12.rb_mut(), p);
                faer::linalg::matmul::matmul(a22, Accum::Add, l21, a12.rb(), -1.0, p);
                c0 += w;
            }
        }
        k += b;
    }
    Ok(perm)
}

impl Lu {
    /// Factor a square matrix, consuming it.
    pub fn factor(a: DenseMatrix) -> Result<Lu, LinalgError> {
        Self::factor_with(a, &Progress::none())
    }

    /// Factor, cancellable through `prog` (blocked above `BLOCKED_LU_MIN`
    /// unknowns; below it the single faer call is fast enough).
    pub fn factor_with(a: DenseMatrix, prog: &Progress) -> Result<Lu, LinalgError> {
        let blocked = a.rows >= BLOCKED_MIN.load(std::sync::atomic::Ordering::Relaxed);
        Self::factor_impl(a, prog, blocked, BLOCKED_LU_PANEL, BLOCKED_LU_TILE_FLOPS)
    }

    /// Always use the blocked algorithm with these block sizes (tests, tuning).
    pub fn factor_blocked(a: DenseMatrix, prog: &Progress, nb: usize, tile_flops: f64) -> Result<Lu, LinalgError> {
        Self::factor_impl(a, prog, true, nb.max(1), tile_flops)
    }

    // `!(d > 0.0)` deliberately also catches a NaN pivot
    #[allow(clippy::neg_cmp_op_on_partial_ord)]
    fn factor_impl(mut a: DenseMatrix, prog: &Progress, blocked: bool, nb: usize, tile_flops: f64) -> Result<Lu, LinalgError> {
        assert_eq!(a.rows, a.cols, "LU needs a square matrix");
        let n = a.rows;
        // one O(N^2) pass: finiteness and the 1-norm (max column sum)
        let colsum = |c: &[f64]| c.iter().try_fold(0.0f64, |s, v| if v.is_finite() { Some(s + v.abs()) } else { None });
        let norm1 = match a.data.par_chunks(n.max(1)).map(colsum).try_reduce(|| 0.0, |x, y| Some(x.max(y))) {
            Some(v) => v,
            None => return Err(LinalgError::NonFinite),
        };
        let mut fwd = vec![0usize; n];
        let mut bwd = vec![0usize; n];
        if blocked {
            fwd = match blocked_lu(&mut a, nb, tile_flops, prog) {
                Ok(f) => f,
                Err(e) => {
                    // Releasing a multi-GB buffer can take tens of ms (page
                    // decommit); do it off the cancelling thread.
                    let data = std::mem::take(&mut a.data);
                    if data.len() > 1 << 24 {
                        std::thread::spawn(move || drop(data));
                    }
                    return Err(e);
                }
            };
            for (i, &f) in fwd.iter().enumerate() {
                bwd[f] = i;
            }
        } else {
            if prog.is_cancelled() {
                return Err(LinalgError::Cancelled);
            }
            let p = par();
            let mut mem = MemBuffer::new(factor::lu_in_place_scratch::<usize, f64>(n, n, p, Default::default()));
            let stack = MemStack::new(&mut mem);
            factor::lu_in_place(a.as_mut(), &mut fwd, &mut bwd, p, stack, Default::default());
        }
        let mut dmax = 0.0f64;
        let mut dmin = f64::INFINITY;
        let mut bad = None;
        for i in 0..n {
            let d = a.at(i, i).abs();
            if !(d > 0.0) && bad.is_none() {
                bad = Some(i);
            }
            dmax = dmax.max(d);
            dmin = dmin.min(d);
        }
        if let Some(col) = bad {
            return Err(LinalgError::Singular { col });
        }
        if n > 0 && dmin <= dmax * 1e-14 {
            let col = (0..n).find(|&i| a.at(i, i).abs() <= dmax * 1e-14).unwrap_or(0);
            return Err(LinalgError::Singular { col });
        }
        Ok(Lu { lu: a, fwd, bwd, diag_ratio: if dmax > 0.0 { dmin / dmax } else { 0.0 }, norm1 })
    }

    pub fn n(&self) -> usize {
        self.lu.rows
    }

    fn perm(&self) -> faer::perm::PermRef<'_, usize> {
        faer::perm::PermRef::new_checked(&self.fwd, &self.bwd, self.lu.rows)
    }

    /// Solve `A x = b` in place for one right-hand side.
    pub fn solve(&self, b: &mut [f64]) {
        let n = self.lu.rows;
        let rhs = MatMut::from_column_major_slice_mut(b, n, 1);
        self.solve_mat(rhs);
    }

    /// Solve for several right-hand sides at once (columns of `b`).
    pub fn solve_many(&self, b: &mut DenseMatrix) {
        assert_eq!(b.rows, self.lu.rows);
        let r = b.rows;
        let c = b.cols;
        let rhs = MatMut::from_column_major_slice_mut(&mut b.data, r, c);
        self.solve_mat(rhs);
    }

    /// Solve `A^T x = b` in place for one right-hand side.
    pub fn solve_transpose(&self, b: &mut [f64]) {
        let n = self.lu.rows;
        let rhs = MatMut::from_column_major_slice_mut(b, n, 1);
        let p = par();
        let mut mem = MemBuffer::new(solve::solve_transpose_in_place_scratch::<usize, f64>(n, 1, p));
        let stack = MemStack::new(&mut mem);
        let lu = self.lu.as_ref();
        solve::solve_transpose_in_place(lu, lu, self.perm(), rhs, p, stack);
    }

    /// Hager-Higham estimate of ||A^-1||_1 (LAPACK xLACN2 iteration plus
    /// Higham's alternative vector): at most 5 solves with A and 4 with A^T
    /// using the existing factors, O(N^2).  A lower bound, usually within a
    /// small factor of the exact value.
    pub fn inv_norm1_estimate(&self) -> f64 {
        let n = self.n();
        if n == 0 {
            return 0.0;
        }
        let norm1 = |v: &[f64]| v.iter().map(|x| x.abs()).sum::<f64>();
        let sign = |v: &[f64]| v.iter().map(|x| if *x >= 0.0 { 1.0 } else { -1.0 }).collect::<Vec<f64>>();
        let argmax = |v: &[f64]| (0..v.len()).max_by(|&a, &b| v[a].abs().total_cmp(&v[b].abs())).unwrap_or(0);
        let mut x = vec![1.0 / n as f64; n];
        self.solve(&mut x);
        let mut est = norm1(&x);
        if n > 1 {
            let mut xi = sign(&x);
            let mut z = xi.clone();
            self.solve_transpose(&mut z);
            let mut j = argmax(&z);
            for _ in 0..4 {
                let mut y = vec![0.0; n];
                y[j] = 1.0;
                self.solve(&mut y);
                let old = est;
                est = norm1(&y);
                let s = sign(&y);
                if s == xi || est <= old {
                    est = est.max(old);
                    break;
                }
                xi = s;
                z.clone_from(&xi);
                self.solve_transpose(&mut z);
                let jl = j;
                j = argmax(&z);
                if z[jl].abs() == z[j].abs() {
                    break;
                }
            }
        }
        // alternative estimate: x_i = (-1)^i (1 + i/(n-1))
        let mut alt: Vec<f64> = (0..n).map(|i| (if i % 2 == 0 { 1.0 } else { -1.0 }) * (1.0 + i as f64 / (n.max(2) - 1) as f64)).collect();
        self.solve(&mut alt);
        est.max(2.0 * norm1(&alt) / (3.0 * n as f64))
    }

    /// Estimated 1-norm condition number ||A||_1 ||A^-1||_1.
    pub fn cond1_estimate(&self) -> f64 {
        self.norm1 * self.inv_norm1_estimate()
    }

    fn solve_mat(&self, rhs: MatMut<'_, f64>) {
        let n = self.lu.rows;
        let p = par();
        let mut mem = MemBuffer::new(solve::solve_in_place_scratch::<usize, f64>(n, rhs.ncols(), p));
        let stack = MemStack::new(&mut mem);
        let lu = self.lu.as_ref();
        solve::solve_in_place(lu, lu, self.perm(), rhs, p, stack);
    }
}

/// Mixed-precision LU factorization (`f32` faer LU + `f64` iterative refinement).
///
/// Cuts factorization time and memory bandwidth roughly in half for large
/// well-conditioned potential-flow matrices while converging to full `f64`
/// machine precision (`~1e-14`) in 1-3 refinement steps. Automatically falls
/// back to exact `f64` LU if refinement does not reach `tol`.
pub struct MixedLu {
    n: usize,
    lu32: Vec<f32>,
    fwd: Vec<usize>,
    bwd: Vec<usize>,
}

impl MixedLu {
    /// Factor a downcast `f32` copy of `a` (preserving `a` in `f64` for exact
    /// residual evaluation during iterative refinement).
    pub fn factor_f32(a: &DenseMatrix) -> Result<Self, LinalgError> {
        assert_eq!(a.rows, a.cols);
        let n = a.rows;
        let mut lu32: Vec<f32> = a.data.par_iter().map(|&v| v as f32).collect();
        if lu32.iter().any(|v| !v.is_finite()) {
            return Err(LinalgError::NonFinite);
        }
        let mut fwd = vec![0usize; n];
        let mut bwd = vec![0usize; n];
        let p = par();
        let mut mem = MemBuffer::new(factor::lu_in_place_scratch::<usize, f32>(n, n, p, Default::default()));
        let mat = MatMut::from_column_major_slice_mut(&mut lu32, n, n);
        factor::lu_in_place(mat, &mut fwd, &mut bwd, p, MemStack::new(&mut mem), Default::default());
        for i in 0..n {
            let d = lu32[i * n + i].abs();
            if !d.is_finite() || d <= 0.0 {
                return Err(LinalgError::Singular { col: i });
            }
        }
        Ok(MixedLu { n, lu32, fwd, bwd })
    }

    fn solve_f32_cols(&self, rhs: &mut [f32], nrhs: usize) {
        let n = self.n;
        let p = par();
        let mut mem = MemBuffer::new(solve::solve_in_place_scratch::<usize, f32>(n, nrhs, p));
        let lu = MatRef::from_column_major_slice(&self.lu32, n, n);
        let perm = unsafe { faer::perm::PermRef::new_unchecked(&self.fwd, &self.bwd, n) };
        let rhs_m = MatMut::from_column_major_slice_mut(rhs, n, nrhs);
        solve::solve_in_place(lu, lu, perm, rhs_m, p, MemStack::new(&mut mem));
    }

    /// Solve `A X = B` in full `f64` using `f32` LU + up to `max_ref` exact `f64`
    /// iterative-refinement steps. Returns `Ok(max_rel_residual)` or `Err(())`
    /// if the matrix is too ill-conditioned (caller falls back to exact `f64` LU).
    pub fn solve_many_refined(&self, a: &DenseMatrix, rhs: &mut DenseMatrix, tol: f64, max_ref: usize) -> Result<f64, LinalgError> {
        let n = self.n;
        let nrhs = rhs.cols;
        if n == 0 || nrhs == 0 {
            return Ok(0.0);
        }
        // Initial f32 guess
        let mut x32: Vec<f32> = rhs.data.iter().map(|&v| v as f32).collect();
        self.solve_f32_cols(&mut x32, nrhs);
        let mut x = DenseMatrix::zeros(n, nrhs);
        for (dst, &src) in x.data.iter_mut().zip(&x32) {
            *dst = src as f64;
        }
        let b_norm: Vec<f64> = (0..nrhs)
            .map(|k| rhs.col(k).iter().fold(0.0f64, |acc, v| acc.max(v.abs())).max(1e-300))
            .collect();
        let mut res = DenseMatrix::zeros(n, nrhs);
        let p = par();
        let mut worst = f64::INFINITY;
        for _step in 0..max_ref {
            // Exact f64 residual: res = rhs - A * x
            res.data.copy_from_slice(&rhs.data);
            faer::linalg::matmul::matmul(res.as_mut(), Accum::Add, a.as_ref(), x.as_ref(), -1.0, p);
            let mut max_rel = 0.0f64;
            for (k, &bn) in b_norm.iter().enumerate() {
                let rn = res.col(k).iter().fold(0.0f64, |acc, v| acc.max(v.abs()));
                max_rel = max_rel.max(rn / bn);
            }
            worst = max_rel;
            if !max_rel.is_finite() {
                return Err(LinalgError::NonFinite);
            }
            if max_rel <= tol {
                rhs.data.copy_from_slice(&x.data);
                return Ok(max_rel);
            }
            // Solve L32 U32 dx = res (in f32) and accumulate in f64
            for (dst, &src) in x32.iter_mut().zip(&res.data) {
                *dst = src as f32;
            }
            self.solve_f32_cols(&mut x32, nrhs);
            for (xi, &dxi) in x.data.iter_mut().zip(&x32) {
                *xi += dxi as f64;
            }
        }
        // Final exact f64 residual check
        res.data.copy_from_slice(&rhs.data);
        faer::linalg::matmul::matmul(res.as_mut(), Accum::Add, a.as_ref(), x.as_ref(), -1.0, p);
        let mut max_rel = 0.0f64;
        for (k, &bn) in b_norm.iter().enumerate() {
            let rn = res.col(k).iter().fold(0.0f64, |acc, v| acc.max(v.abs()));
            max_rel = max_rel.max(rn / bn);
        }
        if max_rel <= tol * 10.0 && max_rel.is_finite() {
            rhs.data.copy_from_slice(&x.data);
            Ok(max_rel)
        } else {
            let _ = worst;
            Err(LinalgError::NoConvergence)
        }
    }
}

