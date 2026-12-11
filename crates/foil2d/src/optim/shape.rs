//! Shape variables: Hicks-Henne bumps on a unit-chord base (or CST
//! weights), the seeded random generator and feasible gene samplers.

use super::*;

// ---------------------------------------------------------------- RNG

/// SplitMix64: small, fast, deterministic.
pub(crate) struct Rng(u64);

impl Rng {
    pub(crate) fn new(seed: u64) -> Self {
        let mut r = Rng(seed ^ 0x9E37_79B9_7F4A_7C15);
        r.next_u64();
        r
    }
    pub(crate) fn next_u64(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }
    /// Uniform in [0, 1).
    pub(crate) fn f64(&mut self) -> f64 {
        (self.next_u64() >> 11) as f64 * (1.0 / (1u64 << 53) as f64)
    }
    pub(crate) fn range(&mut self, lo: f64, hi: f64) -> f64 {
        lo + (hi - lo) * self.f64()
    }
    pub(crate) fn below(&mut self, n: usize) -> usize {
        if n == 0 {
            0
        } else {
            (self.next_u64() % n as u64) as usize
        }
    }
    /// Standard normal (Box-Muller).
    pub(crate) fn normal(&mut self) -> f64 {
        let u1 = self.f64().max(1e-300);
        let u2 = self.f64();
        (-2.0 * u1.ln()).sqrt() * (2.0 * std::f64::consts::PI * u2).cos()
    }
}

// ---------------------------------------------------------------- geometry

/// Hicks-Henne bump (xflr5 `HH`): sin(pi x^(ln 0.5 / ln t1))^t2, peak at x = t1.
pub(crate) fn hicks_henne(x: f64, t1: f64, t2: f64) -> f64 {
    if x <= 0.0 || x >= 1.0 {
        return 0.0;
    }
    let t1 = t1.clamp(1e-3, 1.0 - 1e-3);
    (std::f64::consts::PI * x.powf(0.5f64.ln() / t1.ln())).sin().abs().powf(t2)
}

/// Linear interpolation of y(x) on a polyline whose x increases.
pub(crate) fn interp(xs: &[f64], ys: &[f64], x: f64) -> f64 {
    let n = xs.len();
    for i in 1..n {
        let (x0, x1) = (xs[i - 1], xs[i]);
        if (x0 <= x && x <= x1) || (x1 <= x && x <= x0) {
            let d = x1 - x0;
            return if d.abs() < 1e-15 { ys[i] } else { ys[i - 1] + (ys[i] - ys[i - 1]) * (x - x0) / d };
        }
    }
    if (x - xs[0]).abs() < (x - xs[n - 1]).abs() {
        ys[0]
    } else {
        ys[n - 1]
    }
}

/// True if the lower surface crosses above the upper one anywhere.
pub(crate) fn self_intersects(f: &Foil) -> bool {
    let ile = f.le_index();
    let n = f.n();
    if ile == 0 || ile + 1 >= n {
        return true;
    }
    let ux: Vec<f64> = f.x[..=ile].iter().rev().cloned().collect();
    let uy: Vec<f64> = f.y[..=ile].iter().rev().cloned().collect();
    let lx = &f.x[ile..];
    let ly = &f.y[ile..];
    let (x0, x1) = (f.x[ile], f.x[0].max(f.x[n - 1]));
    (1..200).any(|k| {
        let x = x0 + (x1 - x0) * k as f64 / 200.0;
        interp(&ux, &uy, x) - interp(lx, ly, x) < -1e-9
    })
}

/// Move and scale `base` to unit chord with its leading edge at the origin,
/// keeping its chord angle (so zero genes keep the base foil's angle of
/// attack).  Both candidate generation and baseline evaluation share this
/// frame so dimensional / shifted foils compare identically.
pub(crate) fn unit_chord_base(base: &Foil) -> Result<(Foil, Foil, usize, f64, f64), FoilError> {
    base.validate()?;
    let b = base.normalized();
    let n = b.n();
    let ile = b.le_index();
    let (xl, yl) = (base.x[ile], base.y[ile]);
    let (ang, ch) = {
        let (xt, yt) = (0.5 * (base.x[0] + base.x[n - 1]), 0.5 * (base.y[0] + base.y[n - 1]));
        ((yt - yl).atan2(xt - xl), ((xt - xl).powi(2) + (yt - yl).powi(2)).sqrt().max(1e-12))
    };
    let (sa, ca) = ang.sin_cos();
    let mut f = base.clone();
    f.recipe = None;
    for i in 0..n {
        f.x[i] = (base.x[i] - xl) / ch;
        f.y[i] = (base.y[i] - yl) / ch;
    }
    Ok((f, b, ile, sa, ca))
}

/// Build the foil described by `genes`: [upper shape variables..., lower
/// shape variables..., (flap angle)].  The changes are applied to the
/// normalised base foil and vanish at the leading and trailing edges:
/// Hicks-Henne bumps along the outward surface normal, CST weight changes
/// as `dy = x^0.5 (1-x) sum dA_i B_i(x)` on each surface.
pub fn apply_genes(base: &Foil, s: &OptimSettings, genes: &[f64]) -> Result<Foil, FoilError> {
    s.validate().map_err(FoilError::Geometry)?;
    let nb = s.shape_variables_per_side();
    if genes.len() != s.dimension() {
        return Err(FoilError::Geometry(format!("{} genes given, {} expected", genes.len(), s.dimension())));
    }
    if genes.iter().any(|g| !g.is_finite()) {
        return Err(FoilError::Geometry("non-finite design variable".into()));
    }
    let (mut f, b, ile, sa, ca) = unit_chord_base(base)?;
    let n = b.n();
    let mut displace = |i: usize, dxn: f64, dyn_: f64| {
        f.x[i] += ca * dxn - sa * dyn_;
        f.y[i] += sa * dxn + ca * dyn_;
    };
    let any_shape = nb > 0 && genes[..2 * nb].iter().any(|&g| g != 0.0);
    if any_shape {
        for i in 1..n - 1 {
            if i == ile {
                continue;
            }
            let off = if i < ile { 0 } else { nb };
            match s.parameterization {
                Parameterization::HicksHenne => {
                    // outward normal of a counter-clockwise contour
                    let tx = b.x[i + 1] - b.x[i - 1];
                    let ty = b.y[i + 1] - b.y[i - 1];
                    let tl = (tx * tx + ty * ty).sqrt();
                    if tl < 1e-15 {
                        continue;
                    }
                    let (nx, ny) = (ty / tl, -tx / tl);
                    let mut h = 0.0;
                    for j in 0..nb {
                        let t1 = s.t1 * (j + 1) as f64 / (2 * nb + 1) as f64;
                        h += hicks_henne(b.x[i], t1, s.t2) * genes[off + j];
                    }
                    displace(i, nx * h, ny * h);
                }
                Parameterization::Cst => {
                    let basis = crate::gen::cst::basis(nb - 1, 0.5, 1.0, b.x[i]);
                    displace(i, 0.0, basis.iter().zip(&genes[off..off + nb]).map(|(p, g)| p * g).sum::<f64>());
                }
            }
        }
    }
    f.validate()?;
    if self_intersects(&f) {
        return Err(FoilError::Geometry("upper and lower surfaces cross".into()));
    }
    if s.flap.is_some() {
        let deg = genes[2 * nb];
        if deg.abs() > 1e-9 {
            f = f.with_flap(s.hinge.0, s.hinge.1, deg)?;
        }
    }
    f.note = match s.parameterization {
        Parameterization::HicksHenne => "optimised (Hicks-Henne)".into(),
        Parameterization::Cst => format!("optimised (CST order {})", s.cst_order),
    };
    Ok(f)
}

pub(crate) fn clamp_genes(g: &mut [f64], bounds: &[(f64, f64)]) {
    for (v, &(lo, hi)) in g.iter_mut().zip(bounds) {
        *v = v.clamp(lo, hi);
    }
}

pub(crate) fn random_genes(rng: &mut Rng, bounds: &[(f64, f64)]) -> Vec<f64> {
    bounds.iter().map(|&(lo, hi)| rng.range(lo, hi)).collect()
}

/// Draw random genes, preferring shapes that satisfy the spar thickness
/// constraint when one is active (keeps the RNG sequence identical when
/// `s.spar` is `None`).
pub(crate) fn random_feasible_genes(rng: &mut Rng, base: &Foil, s: &OptimSettings, bounds: &[(f64, f64)]) -> Vec<f64> {
    let mut g = random_genes(rng, bounds);
    let Some(sp) = s.spar else { return g };
    for _ in 0..16 {
        if let Ok(f) = apply_genes(base, s, &g) {
            if f.thickness_at(sp.x) + 1e-6 >= sp.min_thickness {
                return g;
            }
        }
        g = random_genes(rng, bounds);
    }
    g
}

/// Perturb `center` within `scale * half_width` of each gene bound, screening
/// against an active spar constraint.  Used in multi-point mode so constrained
/// high-dimensional CST / HH searches explore smoothly around feasible shapes.
pub(crate) fn local_feasible_genes(rng: &mut Rng, base: &Foil, s: &OptimSettings, bounds: &[(f64, f64)], center: &[f64], scale: f64) -> Vec<f64> {
    let draw = |rng: &mut Rng| -> Vec<f64> {
        center
            .iter()
            .zip(bounds)
            .map(|(&c, &(lo, hi))| {
                let half = 0.5 * (hi - lo) * scale;
                (c + rng.range(-half, half)).clamp(lo, hi)
            })
            .collect()
    };
    let mut g = draw(rng);
    let Some(sp) = s.spar else { return g };
    for _ in 0..16 {
        if let Ok(f) = apply_genes(base, s, &g) {
            if f.thickness_at(sp.x) + 1e-6 >= sp.min_thickness {
                return g;
            }
        }
        g = draw(rng);
    }
    g
}
