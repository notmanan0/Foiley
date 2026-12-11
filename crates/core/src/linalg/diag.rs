use super::{DenseMatrix, Lu};
use rayon::prelude::*;

/// A square matrix whose rows can be re-assembled on demand in f64, in
/// blocks of `block_size()` consecutive rows.  Used for residuals that must
/// not come from a rounded or factored copy of the operator.
pub trait RowOperator: Sync {
    fn dim(&self) -> usize;
    fn block_size(&self) -> usize {
        1
    }
    /// Fill block `b` (rows `b*bs .. b*bs+bs`) row-major: `out[r*n + j] = A[b*bs + r][j]`.
    fn fill_block(&self, b: usize, out: &mut [f64]);
}

impl RowOperator for DenseMatrix {
    fn dim(&self) -> usize {
        self.rows
    }
    fn fill_block(&self, b: usize, out: &mut [f64]) {
        for (j, o) in out.iter_mut().enumerate() {
            *o = self.at(b, j);
        }
    }
}

/// A `RowOperator` from a closure.
pub struct FnRows<F: Fn(usize, &mut [f64]) + Sync> {
    pub n: usize,
    pub block: usize,
    pub fill: F,
}

impl<F: Fn(usize, &mut [f64]) + Sync> RowOperator for FnRows<F> {
    fn dim(&self) -> usize {
        self.n
    }
    fn block_size(&self) -> usize {
        self.block
    }
    fn fill_block(&self, b: usize, out: &mut [f64]) {
        (self.fill)(b, out)
    }
}

/// How much checking of a linear solve to do (off by default).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
pub enum Diagnostics {
    #[default]
    Off,
    /// condition estimate plus a residual on sampled rows: O(N^2)
    Cheap,
    /// exact residual on every row (operator re-assembled in f64) and one
    /// step of iterative refinement, kept only if it lowers the residual
    Full,
}

/// Residuals of the solutions `x` (columns) on some rows of `op`.
#[derive(Clone, Debug, Default)]
pub struct RowResiduals {
    /// rows checked, ascending
    pub rows: Vec<usize>,
    /// max abs row sum of `op` over those rows (||A||_inf when all rows)
    pub a_inf: f64,
    /// per right-hand side: b at those rows, and r = b - A x there
    pub b: Vec<Vec<f64>>,
    pub r: Vec<Vec<f64>>,
}

/// Re-assemble blocks `blocks` of `op` (in parallel) and evaluate the
/// residual of every column of `x` against the same column of `b`.
pub fn row_residuals(op: &dyn RowOperator, blocks: &[usize], x: &DenseMatrix, b: &DenseMatrix) -> RowResiduals {
    let n = op.dim();
    let bs = op.block_size();
    let k = x.cols;
    let per: Vec<(usize, f64, Vec<f64>)> = blocks
        .par_iter()
        .flat_map_iter(|&blk| {
            let mut a = vec![0.0; bs * n];
            op.fill_block(blk, &mut a);
            (0..bs)
                .filter(move |r| blk * bs + r < n)
                .map(|r| {
                    let i = blk * bs + r;
                    let row = &a[r * n..(r + 1) * n];
                    let asum: f64 = row.iter().map(|v| v.abs()).sum();
                    let res: Vec<f64> = (0..k).map(|c| b.at(i, c) - row.iter().zip(x.col(c)).map(|(a, x)| a * x).sum::<f64>()).collect();
                    (i, asum, res)
                })
                .collect::<Vec<_>>()
        })
        .collect();
    let mut per = per;
    per.sort_by_key(|p| p.0);
    let rows: Vec<usize> = per.iter().map(|p| p.0).collect();
    RowResiduals {
        a_inf: per.iter().map(|p| p.1).fold(0.0, f64::max),
        b: (0..k).map(|c| rows.iter().map(|&i| b.at(i, c)).collect()).collect(),
        r: (0..k).map(|c| per.iter().map(|p| p.2[c]).collect()).collect(),
        rows,
    }
}

/// Normwise backward error ||r||_inf / (||A||_inf ||x||_inf + ||b||_inf).
pub fn backward_error(r_inf: f64, a_inf: f64, x_inf: f64, b_inf: f64) -> f64 {
    let d = a_inf * x_inf + b_inf;
    if d > 0.0 {
        r_inf / d
    } else {
        0.0
    }
}

fn inf_norm(v: &[f64]) -> f64 {
    v.iter().fold(0.0, |m, x| m.max(x.abs()))
}

/// What the diagnostics found for a factored system and its solutions.
#[derive(Clone, Debug, Default)]
pub struct SolveReport {
    pub level: Diagnostics,
    pub n: usize,
    pub diag_ratio: f64,
    pub cond1_estimate: Option<f64>,
    pub residuals: RowResiduals,
    /// per right-hand side: refinement step kept
    pub refined: Vec<bool>,
}

impl SolveReport {
    /// Backward error of the combination x = sum c_k x_k (b = sum c_k b_k)
    /// on the checked rows; `x_inf` is ||x||_inf of the combined solution.
    pub fn backward_error(&self, c: &[f64], x_inf: f64) -> Option<f64> {
        let res = &self.residuals;
        if res.rows.is_empty() {
            return None;
        }
        let comb = |v: &[Vec<f64>]| (0..res.rows.len()).map(|i| c.iter().zip(v).map(|(c, col)| c * col[i]).sum::<f64>()).collect::<Vec<f64>>();
        let (r, b) = (comb(&res.r), comb(&res.b));
        Some(backward_error(inf_norm(&r), res.a_inf, x_inf, inf_norm(&b)))
    }
    /// ||r||_inf of the combination on the checked rows.
    pub fn residual_inf(&self, c: &[f64]) -> Option<f64> {
        let res = &self.residuals;
        if res.rows.is_empty() {
            return None;
        }
        Some((0..res.rows.len()).map(|i| c.iter().zip(&res.r).map(|(c, col)| c * col[i]).sum::<f64>().abs()).fold(0.0, f64::max))
    }
}

/// Run the requested diagnostics on `lu` (the factors of `op`), the
/// right-hand sides `b` and their solutions `x` (refined in place for
/// `Full` when that lowers a column's residual).  `must_rows` are rows that
/// are always checked in `Cheap` mode (trailing-edge / Kutta rows).
pub fn diagnose(level: Diagnostics, lu: &Lu, op: &dyn RowOperator, b: &DenseMatrix, x: &mut DenseMatrix, must_rows: &[usize], samples: usize) -> SolveReport {
    let n = op.dim();
    let bs = op.block_size().max(1);
    let nb = n.div_ceil(bs);
    let mut rep = SolveReport { level, n, diag_ratio: lu.diag_ratio, ..Default::default() };
    if level == Diagnostics::Off || n == 0 {
        return rep;
    }
    rep.cond1_estimate = Some(lu.cond1_estimate());
    let blocks: Vec<usize> = match level {
        Diagnostics::Full => (0..nb).collect(),
        _ => {
            let mut v: Vec<usize> = must_rows.iter().map(|r| r / bs).collect();
            let rows = samples.min(n);
            v.extend((0..rows).map(|k| (k * n / rows.max(1)) / bs));
            v.sort_unstable();
            v.dedup();
            v
        }
    };
    let mut res = row_residuals(op, &blocks, x, b);
    rep.refined = vec![false; x.cols];
    if level == Diagnostics::Full {
        // one step of iterative refinement, in f64, against the re-assembled operator
        let mut d = DenseMatrix::zeros(n, x.cols);
        for c in 0..x.cols {
            for (k, &i) in res.rows.iter().enumerate() {
                d.set(i, c, res.r[c][k]);
            }
        }
        lu.solve_many(&mut d);
        let mut x2 = x.clone();
        for (v, dv) in x2.data.iter_mut().zip(&d.data) {
            *v += dv;
        }
        let res2 = row_residuals(op, &blocks, &x2, b);
        for c in 0..x.cols {
            if inf_norm(&res2.r[c]) < inf_norm(&res.r[c]) {
                x.col_mut(c).copy_from_slice(x2.col(c));
                res.r[c].clone_from(&res2.r[c]);
                rep.refined[c] = true;
            }
        }
    }
    rep.residuals = res;
    rep
}

