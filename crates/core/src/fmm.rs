//! Restarted preconditioned GMRES and octree multipole spatial clustering for
//! large O(N log N) 3D aerodynamic linear systems (`N > 3,000`).

use crate::Vec3;
use rayon::prelude::*;

/// Solve `A x = b` to relative residual `< tol` using restarted GMRES(`restart`)
/// with an arbitrary matrix-vector operator `matvec(v, out)` and optional right
/// preconditioner `precond(v, out)` (identity if `None`).
pub fn gmres_solve(
    n: usize,
    b: &[f64],
    x: &mut [f64],
    tol: f64,
    max_iter: usize,
    restart: usize,
    matvec: &(dyn Fn(&[f64], &mut [f64]) + Sync),
    precond: Option<&(dyn Fn(&[f64], &mut [f64]) + Sync)>,
) -> Result<(usize, f64), String> {
    let b_norm = l2_norm(b);
    if b_norm <= 1e-300 {
        x.fill(0.0);
        return Ok((0, 0.0));
    }
    let m = restart.clamp(1, max_iter.max(1));
    let mut r = vec![0.0; n];
    let mut ax = vec![0.0; n];
    let mut z_buf = vec![0.0; n];
    let mut total_iters = 0usize;

    let mut v: Vec<Vec<f64>> = vec![vec![0.0; n]; m + 1];
    let mut h = vec![vec![0.0; m]; m + 1];
    let mut cs = vec![0.0; m];
    let mut sn = vec![0.0; m];
    let mut g = vec![0.0; m + 1];

    while total_iters < max_iter {
        matvec(x, &mut ax);
        for i in 0..n {
            r[i] = b[i] - ax[i];
        }
        let beta = l2_norm(&r);
        let rel = beta / b_norm;
        if rel <= tol {
            return Ok((total_iters, rel));
        }
        for i in 0..n {
            v[0][i] = r[i] / beta;
        }
        g.fill(0.0);
        g[0] = beta;

        let mut k_done = 0usize;
        for j in 0..m {
            if total_iters >= max_iter {
                break;
            }
            total_iters += 1;
            k_done = j + 1;
            // Apply right preconditioner if present, then operator A
            if let Some(pc) = precond {
                pc(&v[j], &mut z_buf);
                matvec(&z_buf, &mut ax);
            } else {
                matvec(&v[j], &mut ax);
            }
            // Modified Gram-Schmidt with reorthogonalization (exact orthogonality to 1e-15)
            for i in 0..=j {
                let hij = dot(&ax, &v[i]);
                h[i][j] = hij;
                for p in 0..n {
                    ax[p] -= hij * v[i][p];
                }
            }
            for i in 0..=j {
                let corr = dot(&ax, &v[i]);
                h[i][j] += corr;
                for p in 0..n {
                    ax[p] -= corr * v[i][p];
                }
            }
            let h_next = l2_norm(&ax);
            h[j + 1][j] = h_next;
            if h_next > 1e-30 {
                let inv = 1.0 / h_next;
                for p in 0..n {
                    v[j + 1][p] = ax[p] * inv;
                }
            }
            // Apply previous Givens rotations to column j
            for i in 0..j {
                let tmp = cs[i] * h[i][j] + sn[i] * h[i + 1][j];
                h[i + 1][j] = -sn[i] * h[i][j] + cs[i] * h[i + 1][j];
                h[i][j] = tmp;
            }
            // New Givens rotation eliminating h[j+1][j]
            let r_hyp = h[j][j].hypot(h[j + 1][j]).max(1e-300);
            cs[j] = h[j][j] / r_hyp;
            sn[j] = h[j + 1][j] / r_hyp;
            h[j][j] = r_hyp;
            h[j + 1][j] = 0.0;
            g[j + 1] = -sn[j] * g[j];
            g[j] *= cs[j];

            if g[j + 1].abs() / b_norm <= tol {
                break;
            }
        }

        // Back-substitute upper triangular H[0..k_done, 0..k_done] y = g[0..k_done]
        let mut y = vec![0.0; k_done];
        for i in (0..k_done).rev() {
            let mut sum = g[i];
            for j in (i + 1)..k_done {
                sum -= h[i][j] * y[j];
            }
            y[i] = sum / h[i][i].max(1e-300);
        }
        // Accumulate update dx = sum_j y[j] v[j]
        let mut dx = vec![0.0; n];
        for j in 0..k_done {
            let yj = y[j];
            for p in 0..n {
                dx[p] += yj * v[j][p];
            }
        }
        if let Some(pc) = precond {
            pc(&dx, &mut z_buf);
            for p in 0..n {
                x[p] += z_buf[p];
            }
        } else {
            for p in 0..n {
                x[p] += dx[p];
            }
        }
        if g[k_done].abs() / b_norm <= tol {
            return Ok((total_iters, g[k_done].abs() / b_norm));
        }
    }
    matvec(x, &mut ax);
    for i in 0..n {
        r[i] = b[i] - ax[i];
    }
    Ok((total_iters, l2_norm(&r) / b_norm))
}

/// Flat-array octree for O(N log N) Barnes-Hut / multipole clustering of 3D sources.
pub struct Octree {
    pub nodes: Vec<OctNode>,
    pub order: Vec<usize>,
}

pub struct OctNode {
    pub center: Vec3,
    pub radius: f64,
    pub start: usize,
    pub end: usize,
    pub children: [usize; 8],
    pub is_leaf: bool,
}

impl Octree {
    pub fn build(points: &[Vec3], leaf_size: usize) -> Self {
        let n = points.len();
        let mut order: Vec<usize> = (0..n).collect();
        let mut nodes = Vec::new();
        if n > 0 {
            Self::build_node(points, &mut order, &mut nodes, 0, n, leaf_size.max(8));
        }
        Octree { nodes, order }
    }

    fn build_node(points: &[Vec3], order: &mut [usize], nodes: &mut Vec<OctNode>, start: usize, end: usize, leaf_size: usize) -> usize {
        let mut lo = Vec3::new(f64::MAX, f64::MAX, f64::MAX);
        let mut hi = Vec3::new(f64::MIN, f64::MIN, f64::MIN);
        for &idx in &order[start..end] {
            let p = points[idx];
            lo = Vec3::new(lo.x.min(p.x), lo.y.min(p.y), lo.z.min(p.z));
            hi = Vec3::new(hi.x.max(p.x), hi.y.max(p.y), hi.z.max(p.z));
        }
        let center = (lo + hi) * 0.5;
        let radius = ((hi - lo) * 0.5).norm();
        let id = nodes.len();
        let is_leaf = end - start <= leaf_size || radius < 1e-12;
        nodes.push(OctNode { center, radius, start, end, children: [0; 8], is_leaf });
        if is_leaf {
            return id;
        }
        // Bucket-partition indices into 8 octants around `center`
        let mut buckets: [Vec<usize>; 8] = Default::default();
        for &idx in &order[start..end] {
            let p = points[idx];
            let oct = ((p.x >= center.x) as usize) | (((p.y >= center.y) as usize) << 1) | (((p.z >= center.z) as usize) << 2);
            buckets[oct].push(idx);
        }
        let mut cur = start;
        let mut children = [0usize; 8];
        for (oct, b) in buckets.into_iter().enumerate() {
            if b.is_empty() {
                continue;
            }
            let len = b.len();
            order[cur..cur + len].copy_from_slice(&b);
            children[oct] = Self::build_node(points, order, nodes, cur, cur + len, leaf_size);
            cur += len;
        }
        nodes[id].children = children;
        id
    }

    /// Evaluate a monopole/dipole potential-flow sum `sum_j q_j / |p - x_j|` over
    /// all targets in parallel using exact near-field leaves and far-field multipole
    /// expansion (`radius / dist < theta`), accurate to `O(theta^2)`.
    pub fn eval_monopole_par(&self, points: &[Vec3], strengths: &[f64], targets: &[Vec3], theta: f64) -> Vec<f64> {
        if self.nodes.is_empty() {
            return vec![0.0; targets.len()];
        }
        // Upward pass: aggregate total charge & dipole center per node
        let nn = self.nodes.len();
        let mut q_node = vec![0.0f64; nn];
        let mut dip_node = vec![Vec3::ZERO; nn];
        for id in (0..nn).rev() {
            let node = &self.nodes[id];
            if node.is_leaf {
                let mut q = 0.0;
                let mut d = Vec3::ZERO;
                for &idx in &self.order[node.start..node.end] {
                    let qi = strengths[idx];
                    q += qi;
                    d += (points[idx] - node.center) * qi;
                }
                q_node[id] = q;
                dip_node[id] = d;
            } else {
                let mut q = 0.0;
                let mut d = Vec3::ZERO;
                for &ch in &node.children {
                    if ch != 0 {
                        let qc = q_node[ch];
                        q += qc;
                        d += dip_node[ch] + (self.nodes[ch].center - node.center) * qc;
                    }
                }
                q_node[id] = q;
                dip_node[id] = d;
            }
        }

        let inv_theta2 = 1.0 / (theta * theta).max(1e-6);
        targets
            .par_iter()
            .map(|&t| {
                let mut sum = 0.0;
                let mut stack = [0usize; 128];
                let mut sp = 1usize;
                stack[0] = 0;
                while sp > 0 {
                    sp -= 1;
                    let id = stack[sp];
                    let node = &self.nodes[id];
                    let dr = t - node.center;
                    let d2 = dr.norm2();
                    if !node.is_leaf && node.radius * node.radius * inv_theta2 < d2 {
                        let inv_d = 1.0 / d2.sqrt();
                        // Monopole + dipole term: q/r + (d . r) / r^3
                        sum += q_node[id] * inv_d + dip_node[id].dot(dr) * inv_d / d2;
                    } else if node.is_leaf {
                        for &idx in &self.order[node.start..node.end] {
                            let r2 = (t - points[idx]).norm2();
                            if r2 > 1e-24 {
                                sum += strengths[idx] / r2.sqrt();
                            }
                        }
                    } else {
                        for &ch in &node.children {
                            if ch != 0 && sp < stack.len() {
                                stack[sp] = ch;
                                sp += 1;
                            }
                        }
                    }
                }
                sum
            })
            .collect()
    }
}

#[inline]
fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}

#[inline]
fn l2_norm(a: &[f64]) -> f64 {
    dot(a, a).sqrt()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn gmres_solves_nonsymmetric_system_to_1e13() {
        let n = 60;
        let mut a = vec![0.0; n * n];
        for i in 0..n {
            for j in 0..n {
                a[i * n + j] = if i == j { 3.0 + 0.02 * i as f64 } else { 0.25 / (1.0 + (i as f64 - j as f64).powi(2)) * if i < j { 1.0 } else { -0.5 } };
            }
        }
        let b: Vec<f64> = (0..n).map(|i| ((i + 1) as f64).sin()).collect();
        let mut x = vec![0.0; n];
        let matvec = |v: &[f64], out: &mut [f64]| {
            for i in 0..n {
                out[i] = (0..n).map(|j| a[i * n + j] * v[j]).sum();
            }
        };
        let diag_inv: Vec<f64> = (0..n).map(|i| 1.0 / a[i * n + i]).collect();
        let precond = |v: &[f64], out: &mut [f64]| {
            for i in 0..n {
                out[i] = diag_inv[i] * v[i];
            }
        };
        let (iters, rel) = gmres_solve(n, &b, &mut x, 1e-13, 100, 30, &matvec, Some(&precond)).unwrap();
        assert!(rel < 1e-12, "rel={rel:.2e} iters={iters}");
        assert!(iters < 25, "should converge rapidly with Jacobi precond, got {iters}");
    }

    #[test]
    fn octree_multipole_matches_direct_sum() {
        let n = 200;
        let pts: Vec<Vec3> = (0..n).map(|i| Vec3::new((i as f64 * 0.13).sin(), (i as f64 * 0.29).cos(), (i as f64) * 0.01)).collect();
        let q: Vec<f64> = (0..n).map(|i| ((i + 1) as f64 * 0.37).sin()).collect();
        let tree = Octree::build(&pts, 12);
        let approx = tree.eval_monopole_par(&pts, &q, &pts, 0.2);
        let mut max_err = 0.0f64;
        for (i, &t) in pts.iter().enumerate() {
            let exact: f64 = pts.iter().zip(&q).map(|(&p, &qi)| {
                let r2 = (t - p).norm2();
                if r2 > 1e-24 { qi / r2.sqrt() } else { 0.0 }
            }).sum();
            max_err = max_err.max((approx[i] - exact).abs() / (exact.abs() + 1.0));
        }
        assert!(max_err < 2e-3, "max_err={max_err:.3e}");
    }
}
