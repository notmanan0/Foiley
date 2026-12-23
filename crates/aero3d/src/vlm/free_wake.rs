use super::lattice::{segment, semi_infinite};
use super::{body_velocity, body_velocity_on, unit_rhs, VlmSystem};
use crate::evaluator::WakeReport;
use crate::PlaneError;
use foiley_core::linalg::{DenseMatrix, Lu, SolveReport};
use foiley_core::{Progress, Vec3};
use rayon::prelude::*;

/// Relaxed (free) wake: polylines shed from the trailing-element corners.
#[derive(Clone, Debug, Default)]
pub struct FreeWake {
    pub lines: Vec<Vec<Vec3>>,
    /// per element: (line of corner A, line of corner B) for trailing elements
    pub legs: Vec<Option<(usize, usize)>>,
    /// direction of the semi-infinite tail of every line (the freestream
    /// direction the wake was relaxed in)
    pub dir: Vec3,
}

/// Solution of a relaxed-wake solve.
pub struct RelaxedWake {
    pub gamma: Vec<f64>,
    pub wake: FreeWake,
    pub report: WakeReport,
    /// velocities at the bound midpoints
    induced: Vec<Vec3>,
}

/// Settings of a relaxed-wake solve (`evaluator::WakeModel::Relaxed`).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct WakeSettings {
    /// relaxation steps at most (each re-builds and re-factors the matrix)
    pub max_iter: usize,
    /// stop when the max node displacement / `c_ref` and the relative
    /// circulation change are both below this
    pub tol: f64,
    /// segments per wake line
    pub nseg: usize,
    /// under-relaxation of the node update (1 = move fully onto the new streamline)
    pub relax: f64,
    /// wake length, m
    pub length: f64,
    /// reference chord for the displacement residual, m
    pub c_ref: f64,
}

impl<'a> VlmSystem<'a> {
    /// The same lattice with vortex rings, without unit solutions.
    ///
    /// A relaxed wake leaves the wing at the trailing edge, so the legs of a
    /// VLM1 horseshoe must run along its strip to the trailing edge before
    /// they follow a wake line.  A strip of such horseshoes is a strip of
    /// rings: the ring circulation is the running sum of the horseshoes'.
    fn as_rings(&self) -> VlmSystem<'a> {
        VlmSystem {
            lat: super::Lattice { rings: true, ..self.lat.clone() },
            cog: self.cog,
            unit: Default::default(),
            unit_velocity: Default::default(),
            body_segs: self.body_segs.clone(),
            report: SolveReport::default(),
        }
    }

    /// Corners of the trailing ring `j` where its trailing legs start.
    fn corners(&self, j: usize) -> (Vec3, Vec3) {
        let [la, ta, tb, lb] = self.lat.mesh.panels[j].nodes;
        (ta + (ta - la) * 0.25, tb + (tb - lb) * 0.25)
    }

    /// Velocity of ring `j` without its trailing legs, `p` and the result in
    /// Prandtl-Glauert coordinates.
    fn element_core(&self, j: usize, p: Vec3, rc: f64) -> Vec3 {
        let lat = &self.lat;
        let seg = |a: Vec3, b: Vec3| segment(p, lat.pg_point(a), lat.pg_point(b), rc);
        let pj = &lat.mesh.panels[j];
        let (va, vb) = (pj.va, pj.vb);
        match lat.next[j] {
            Some(k) => {
                let (na, nb) = (lat.mesh.panels[k].va, lat.mesh.panels[k].vb);
                seg(va, vb) + seg(vb, nb) + seg(nb, na) + seg(na, va)
            }
            None => {
                let (ca, cb) = self.corners(j);
                seg(va, vb) + seg(vb, cb) + seg(ca, va)
            }
        }
    }

    /// Velocity of one wake line of unit circulation, `p` and the result in
    /// Prandtl-Glauert coordinates.
    fn polyline(&self, line: &[Vec3], dir: Vec3, p: Vec3, rc: f64) -> Vec3 {
        let lat = &self.lat;
        let mut v = Vec3::ZERO;
        for w in line.windows(2) {
            v += segment(p, lat.pg_point(w[0]), lat.pg_point(w[1]), rc);
        }
        if let Some(last) = line.last() {
            v += semi_infinite(p, lat.pg_point(*last), lat.pg_point(dir).normalized(), rc);
        }
        v
    }

    /// `f` at the Prandtl-Glauert image of `p`, plus the ground image.
    fn with_images(&self, p: Vec3, f: impl Fn(Vec3) -> Vec3) -> Vec3 {
        self.lat.with_ground_fn(p, |q| self.lat.pg_velocity(f(self.lat.pg_point(q))))
    }

    /// Velocity at `p` of the wake legs `fw` gives element `j`.
    fn legs_velocity(&self, fw: &FreeWake, j: usize, p: Vec3, rc: f64) -> Vec3 {
        match fw.legs[j] {
            Some((la, lb)) => self.with_images(p, |q| self.polyline(&fw.lines[lb], fw.dir, q, rc) - self.polyline(&fw.lines[la], fw.dir, q, rc)),
            None => Vec3::ZERO,
        }
    }

    /// Velocity at `p` of element `j` with the wake `fw`.
    fn wake_element_velocity(&self, fw: &FreeWake, j: usize, p: Vec3, rc: f64) -> Vec3 {
        self.with_images(p, |q| self.element_core(j, q, rc)) + self.legs_velocity(fw, j, p, rc)
    }

    /// Loads of a relaxed solution scaled by `scale` (the wake shape does not
    /// depend on the speed).
    pub fn relaxed_loads(&self, sol: &RelaxedWake, scale: f64, vinf: Vec3, omega: Vec3) -> crate::analysis::RawLoads {
        let gamma: Vec<f64> = sol.gamma.iter().map(|g| g * scale).collect();
        let induced: Vec<Vec3> = sol.induced.iter().map(|v| *v * scale).collect();
        self.loads_from(&gamma, &induced, vinf, omega)
    }

    /// Segment lengths along a wake line (geometric, fine near the trailing edge).
    fn wake_segments(length: f64, nseg: usize) -> Vec<f64> {
        let nseg = nseg.max(2);
        let r: f64 = 1.15;
        let tot: f64 = (0..nseg).map(|k| r.powi(k as i32)).sum();
        (0..nseg).map(|k| length * r.powi(k as i32) / tot).collect()
    }

    /// Straight wake lines along `dir` from the trailing-element corners.
    pub fn rigid_wake(&self, dir: Vec3, length: f64, nseg: usize) -> FreeWake {
        let mesh = self.lat.mesh;
        let n = mesh.panels.len();
        let tol = 1e-9 * length.max(1e-9);
        let mut starts: Vec<Vec3> = Vec::new();
        let mut legs = vec![None; n];
        for (j, leg) in legs.iter_mut().enumerate() {
            if self.lat.next[j].is_none() {
                let (a, b) = self.corners(j);
                let mut idx = |p: Vec3| -> usize {
                    if let Some(i) = starts.iter().position(|q| (*q - p).norm() < tol) {
                        i
                    } else {
                        starts.push(p);
                        starts.len() - 1
                    }
                };
                let ia = idx(a);
                let ib = idx(b);
                *leg = Some((ia, ib));
            }
        }
        let seg_len = Self::wake_segments(length, nseg);
        let lines = starts
            .iter()
            .map(|s| {
                let mut l = vec![*s];
                for d in &seg_len {
                    let last = *l.last().unwrap();
                    l.push(last + dir * *d);
                }
                l
            })
            .collect();
        FreeWake { lines, legs, dir }
    }

    /// Influence matrix with the trailing legs replaced by the wake lines of `fw`.
    fn wake_matrix(&self, fw: &FreeWake) -> DenseMatrix {
        let mesh = self.lat.mesh;
        let n = mesh.panels.len();
        let mut a = DenseMatrix::zeros(n, n);
        a.fill_columns_par(|j, col| {
            for (i, v) in col.iter_mut().enumerate() {
                let p = &mesh.panels[i];
                *v = self.wake_element_velocity(fw, j, p.ctrl, self.lat.collocation_core(j, i)).dot(p.normal);
            }
        });
        a
    }

    /// Solve with a relaxed wake for one freestream `vinf` and body rates
    /// `omega`.  Only the trailing elements' columns change while the wake
    /// moves, so the matrix without wake legs is factored once and each
    /// iteration is a Sherman-Morrison-Woodbury update of those columns.
    pub fn solve_free_wake(&self, vinf: Vec3, omega: Vec3, ws: &WakeSettings, prog: &Progress) -> Result<RelaxedWake, PlaneError> {
        if !self.lat.rings {
            let rings = self.as_rings();
            let mut sol = rings.solve_free_wake(vinf, omega, ws, prog)?;
            sol.gamma = rings.lat.bound_circulation(&sol.gamma);
            return Ok(sol);
        }
        let mesh = self.lat.mesh;
        let n = mesh.panels.len();
        let dir = vinf.normalized();
        let seg_len = Self::wake_segments(ws.length, ws.nseg);
        let mut fw = self.rigid_wake(dir, ws.length, ws.nseg);
        // onset flow: freestream, rotation and slender bodies
        let free = |p: Vec3| vinf - omega.cross(p - self.cog);
        let onset = |p: Vec3| free(p) + body_velocity(&self.body_segs, &self.lat, self.cog, p, vinf, omega);
        let rhs0: Vec<f64> = mesh
            .panels
            .iter()
            .map(|p| -(free(p.ctrl) + body_velocity_on(&self.body_segs, &self.lat, self.cog, p.ctrl_line(), vinf, omega)).dot(p.normal))
            .collect();
        let c_ref = ws.c_ref.max(1e-12);
        let relax = ws.relax;

        let te_cols: Vec<usize> = (0..n).filter(|&j| fw.legs[j].is_some()).collect();
        let m_te = te_cols.len();

        // the matrix without wake legs
        let mut a0 = DenseMatrix::zeros(n, n);
        a0.fill_columns_par(|j, col| {
            if prog.is_cancelled() {
                return;
            }
            for (i, v) in col.iter_mut().enumerate() {
                let p = &mesh.panels[i];
                let rc = self.lat.collocation_core(j, i);
                *v = self.with_images(p.ctrl, |q| self.element_core(j, q, rc)).dot(p.normal);
            }
        });
        let lu0 = Lu::factor_with(a0, prog)?;
        let mut g0 = rhs0.clone();
        lu0.solve(&mut g0);

        let mut gamma = vec![0.0; n];
        let mut rep = WakeReport { relaxed: true, ..Default::default() };
        for it in 0..=ws.max_iter {
            prog.check()?;
            prog.stage(format!("Free wake iteration {}/{}", it, ws.max_iter));
            let g = if m_te == 0 {
                g0.clone()
            } else {
                // columns of the wake legs
                let mut z = DenseMatrix::zeros(n, m_te);
                z.data.par_chunks_mut(n).enumerate().for_each(|(c_idx, col)| {
                    if prog.is_cancelled() {
                        return;
                    }
                    let j = te_cols[c_idx];
                    for (i, v) in col.iter_mut().enumerate() {
                        let p = &mesh.panels[i];
                        *v = self.legs_velocity(&fw, j, p.ctrl, self.lat.collocation_core(j, i)).dot(p.normal);
                    }
                });
                prog.check()?;
                lu0.solve_many(&mut z);
                // capacitance matrix I + E^T Z
                let mut cap = DenseMatrix::zeros(m_te, m_te);
                for cj in 0..m_te {
                    let zcol = z.col(cj);
                    for ci in 0..m_te {
                        let diag = if ci == cj { 1.0 } else { 0.0 };
                        cap.set(ci, cj, diag + zcol[te_cols[ci]]);
                    }
                }
                let mut y: Vec<f64> = te_cols.iter().map(|&j| g0[j]).collect();
                if let Ok(lu_c) = Lu::factor(cap) {
                    lu_c.solve(&mut y);
                    let mut g = g0.clone();
                    for (cj, &yj) in y.iter().enumerate() {
                        if yj != 0.0 {
                            let zcol = z.col(cj);
                            for i in 0..n {
                                g[i] -= zcol[i] * yj;
                            }
                        }
                    }
                    g
                } else {
                    // singular capacitance matrix: factor the full one
                    let lu = Lu::factor_with(self.wake_matrix(&fw), prog)?;
                    let mut g = rhs0.clone();
                    lu.solve(&mut g);
                    g
                }
            };
            if it > 0 {
                let gmax = g.iter().fold(0.0f64, |a, x| a.max(x.abs())).max(1e-300);
                rep.circulation = g.iter().zip(&gamma).fold(0.0f64, |a, (x, y)| a.max((x - y).abs())) / gmax;
            }
            gamma = g;
            rep.iterations = it;
            if it > 0 && rep.displacement < ws.tol && rep.circulation < ws.tol {
                rep.converged = true;
                break;
            }
            if it == ws.max_iter {
                break;
            }
            // net circulation of each wake line
            let lines = &fw.lines;
            let mut lg = vec![0.0; lines.len()];
            for (j, &gj) in gamma[..n].iter().enumerate() {
                if let Some((la, lb)) = fw.legs[j] {
                    lg[lb] += gj;
                    lg[la] -= gj;
                }
            }
            let induced = |x: Vec3| -> Vec3 {
                self.with_images(x, |y| {
                    let mut v = Vec3::ZERO;
                    for (j, &gj) in gamma[..n].iter().enumerate() {
                        if gj != 0.0 {
                            v += self.element_core(j, y, self.lat.rc) * gj;
                        }
                    }
                    for (l, g) in lines.iter().zip(&lg) {
                        if *g != 0.0 {
                            v += self.polyline(l, dir, y, self.lat.rc) * *g;
                        }
                    }
                    v
                })
            };
            let new_lines: Vec<Vec<Vec3>> = lines
                .par_iter()
                .map(|l| {
                    let mut out = vec![l[0]];
                    for (k, d) in seg_len.iter().enumerate() {
                        if prog.is_cancelled() {
                            return out;
                        }
                        let v = onset(l[k]) + induced(l[k]);
                        let step = *out.last().unwrap() + v.normalized() * *d;
                        out.push(l[k + 1] * (1.0 - relax) + step * relax);
                    }
                    out
                })
                .collect();
            prog.check()?;
            let disp = new_lines.iter().zip(lines).flat_map(|(a, b)| a.iter().zip(b).map(|(p, q)| (*p - *q).norm())).fold(0.0f64, f64::max) / c_ref;
            rep.displacement = if disp.is_finite() { disp } else { f64::MAX };
            fw.lines = new_lines;
            prog.set((it + 1) as f64 / (ws.max_iter + 1) as f64);
        }
        if !rep.circulation.is_finite() {
            rep.circulation = f64::MAX;
        }
        let [induced] = self.velocities_of(&gamma, vinf, omega, |j, p, rc| self.wake_element_velocity(&fw, j, p, rc), prog)?;
        Ok(RelaxedWake { gamma, induced, wake: fw, report: rep })
    }

    /// A system whose wake is frozen in the shape `fw`: the matrix with
    /// those wake lines, factored once, and its six unit solutions, so that
    /// perturbations about a relaxed reference state superpose.
    pub fn frozen(&self, fw: &FreeWake, prog: &Progress) -> Result<VlmSystem<'a>, PlaneError> {
        if !self.lat.rings {
            let mut sys = self.as_rings().frozen(fw, prog)?;
            sys.unit = std::array::from_fn(|k| sys.lat.bound_circulation(&sys.unit[k]));
            sys.lat.rings = false;
            return Ok(sys);
        }
        let lu = Lu::factor_with(self.wake_matrix(fw), prog)?;
        let mut rhs = unit_rhs(self.cog, &self.body_segs, &self.lat);
        lu.solve_many(&mut rhs);
        let unit = std::array::from_fn(|k| rhs.col(k).to_vec());
        Self::from_unit(
            self.lat.clone(),
            self.cog,
            unit,
            self.body_segs.clone(),
            SolveReport::default(),
            |_, j, p, rc| self.wake_element_velocity(fw, j, p, rc),
            prog,
        )
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::mesh::{build, MeshOptions};
    use foiley_core::linalg::Diagnostics;

    /// Unrelaxed wake lines along x are the rigid wake, so the solution, the
    /// loads and the frozen system must equal the rigid ones, with bodies,
    /// compressibility and ground included.  VLM1 with wake lines has its
    /// horseshoe legs on the strips, so it equals VLM2.
    #[test]
    fn straight_wake_lines_reproduce_the_rigid_wake() {
        let mut plane = crate::geom::Plane::default_plane("flat", "flat");
        plane.fuses.push(crate::geom::Fuse::default_pod());
        let mesh = build(&plane, &crate::FoilDb::new(), &MeshOptions { allow_missing_foils: true, ..Default::default() }).unwrap();
        let none = Progress::none();
        for ground in [None, Some(0.5)] {
            let build = |rings| VlmSystem::build_full(&mesh, rings, Vec3::X * 0.1, ground, 0.5, &plane.fuses, &none, Diagnostics::Off).unwrap();
            let (sys, horseshoes) = (build(true), build(false));
            let omega = Vec3::new(0.1, 0.2, -0.1);
            let ws = WakeSettings { max_iter: 0, tol: 1e-6, nseg: 20, relax: 0.5, length: 5.0, c_ref: 0.2 };
            let sol = sys.solve_free_wake(Vec3::X, omega, &ws, &none).unwrap();
            let frozen = sys.frozen(&sol.wake, &none).unwrap();
            let rigid = sys.loads_at(Vec3::X, omega);
            let sol1 = horseshoes.solve_free_wake(Vec3::X, omega, &ws, &none).unwrap();
            let frozen1 = horseshoes.frozen(&sol1.wake, &none).unwrap();
            for (what, raw) in [
                ("relaxed", sys.relaxed_loads(&sol, 1.0, Vec3::X, omega)),
                ("frozen", frozen.loads_at(Vec3::X, omega)),
                ("VLM1 relaxed", horseshoes.relaxed_loads(&sol1, 1.0, Vec3::X, omega)),
                ("VLM1 frozen", frozen1.loads_at(Vec3::X, omega)),
                ("summed anew", sys.loads(&sys.solve(Vec3::X, omega), Vec3::X, omega)),
            ] {
                assert!((raw.force - rigid.force).norm() < 1e-9 * rigid.force.norm(), "{what} force, ground {ground:?}");
                assert!((raw.moment - rigid.moment).norm() < 1e-9 * rigid.moment.norm(), "{what} moment, ground {ground:?}");
            }
        }
    }
}
