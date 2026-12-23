use foiley_core::interp::{distribution, CubicSpline};
use foiley_core::{Spacing, Vec3};
use serde::{Deserialize, Serialize};

/// Fuselage frame: an elliptic / super-elliptic cross section.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
pub struct FuseFrame {
    /// x relative to the fuse position
    pub x: f64,
    /// centre height relative to the fuse position
    pub z: f64,
    pub half_width: f64,
    pub half_height: f64,
}

/// A frame of NURBS control points (right half, y >= 0, ordered from the
/// top of the section to the bottom), relative to the fuselage position.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct NurbsFrame {
    pub x: f64,
    pub points: Vec<Vec3>,
}

/// xflr5 / flow5 style NURBS fuselage: a tensor-product B-spline surface
/// through the frames' control points, mirrored about y = 0.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct NurbsBody {
    pub frames: Vec<NurbsFrame>,
    /// degree along the body (x)
    pub degree_u: usize,
    /// degree around the hoop
    pub degree_v: usize,
}

impl NurbsBody {
    pub fn surface(&self, left: bool) -> crate::cad::NurbsSurface {
        let nu = self.frames.len();
        let nv = self.frames.iter().map(|f| f.points.len()).min().unwrap_or(0);
        let pu = self.degree_u.clamp(1, nu.saturating_sub(1).max(1));
        let pv = self.degree_v.clamp(1, nv.saturating_sub(1).max(1));
        let ctrl: Vec<Vec<Vec3>> = self.frames.iter().map(|f| f.points[..nv].iter().map(|p| if left { Vec3::new(p.x, -p.y, p.z) } else { *p }).collect()).collect();
        crate::cad::NurbsSurface { pu, pv, ku: crate::cad::clamped_uniform_knots(nu, pu), kv: crate::cad::clamped_uniform_knots(nv, pv), w: vec![vec![1.0; nv]; nu], ctrl }
    }
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Fuse {
    pub name: String,
    pub position: Vec3,
    /// elliptic / super-elliptic frames (used when `nurbs` is None and `triangles` is empty)
    pub frames: Vec<FuseFrame>,
    /// cross-section exponent (2 = ellipse, larger = boxier)
    pub exponent: f64,
    /// panels along x
    pub nx: usize,
    /// panels around each half (top to bottom)
    pub nh: usize,
    /// structural mass, kg (distributed over the skin)
    pub mass: f64,
    /// NURBS definition (xflr5 / flow5 bodies)
    #[serde(default)]
    pub nurbs: Option<NurbsBody>,
    /// triangulated surface from STL / STEP, relative to `position`
    #[serde(default)]
    pub triangles: Vec<[Vec3; 3]>,
}

impl Fuse {
    pub fn default_pod() -> Fuse {
        let f = |x: f64, w: f64, h: f64, z: f64| FuseFrame { x, z, half_width: w, half_height: h };
        Fuse {
            name: "Fuselage".into(),
            position: Vec3::new(-0.25, 0.0, -0.01),
            frames: vec![f(0.0, 0.004, 0.004, 0.0), f(0.05, 0.035, 0.04, 0.0), f(0.2, 0.045, 0.055, 0.005), f(0.45, 0.03, 0.035, 0.01), f(0.9, 0.012, 0.012, 0.03), f(1.25, 0.006, 0.006, 0.035)],
            exponent: 2.0,
            nx: 30,
            nh: 8,
            mass: 0.3,
            nurbs: None,
            triangles: vec![],
        }
    }

    /// A fuselage from a triangulated surface (STL / STEP), in plane axes.
    pub fn from_triangles(name: &str, mut tris: Vec<[Vec3; 3]>, mass: f64) -> Fuse {
        crate::cad::orient(&mut tris);
        let (lo, hi) = crate::cad::bbox(&tris);
        // a body beside the centreline (a nacelle, a boom) has its own axis
        let (y, width) = (0.5 * (lo.y + hi.y), hi.y - lo.y);
        let pos = Vec3::new(lo.x, if y.abs() > 0.01 * width { y } else { 0.0 }, 0.0);
        let tris = tris.into_iter().map(|t| [t[0] - pos, t[1] - pos, t[2] - pos]).collect();
        Fuse { name: name.into(), position: pos, frames: vec![], exponent: 2.0, nx: 0, nh: 0, mass, nurbs: None, triangles: tris }
    }

    pub fn kind_label(&self) -> &'static str {
        if !self.triangles.is_empty() {
            "triangulated surface (STL / STEP)"
        } else if self.nurbs.is_some() {
            "NURBS (frames of control points)"
        } else {
            "elliptic frames"
        }
    }

    /// Convert elliptic frames to an equivalent NURBS body (5 points per frame).
    pub fn to_nurbs(&self) -> Option<NurbsBody> {
        if self.frames.len() < 2 {
            return None;
        }
        let k = 0.77;
        let frames = self
            .frames
            .iter()
            .map(|f| {
                let pts = vec![
                    Vec3::new(f.x, 0.0, f.z + f.half_height),
                    Vec3::new(f.x, f.half_width * k, f.z + f.half_height * k),
                    Vec3::new(f.x, f.half_width, f.z),
                    Vec3::new(f.x, f.half_width * k, f.z - f.half_height * k),
                    Vec3::new(f.x, 0.0, f.z - f.half_height),
                ];
                NurbsFrame { x: f.x, points: pts }
            })
            .collect();
        Some(NurbsBody { frames, degree_u: 3, degree_v: 2 })
    }

    pub fn length(&self) -> f64 {
        if !self.triangles.is_empty() {
            let (lo, hi) = crate::cad::bbox(&self.triangles);
            return hi.x - lo.x;
        }
        if let Some(n) = &self.nurbs {
            return match (n.frames.first(), n.frames.last()) {
                (Some(a), Some(b)) => b.x - a.x,
                _ => 0.0,
            };
        }
        match (self.frames.first(), self.frames.last()) {
            (Some(a), Some(b)) => b.x - a.x,
            _ => 0.0,
        }
    }

    /// First and last x of the body, plane axes.
    pub fn x_range(&self) -> (f64, f64) {
        let first = if !self.triangles.is_empty() {
            crate::cad::bbox(&self.triangles).0.x
        } else if let Some(n) = &self.nurbs {
            n.frames.first().map_or(0.0, |f| f.x)
        } else {
            self.frames.first().map_or(0.0, |f| f.x)
        };
        let x0 = self.position.x + first;
        (x0, x0 + self.length())
    }

    /// `(point on the axis, equivalent radius)` at `n + 1` evenly spaced
    /// stations.  The end stations are taken just inside the body, where a
    /// section always exists.
    pub fn axis_stations(&self, n: usize) -> Vec<(Vec3, f64)> {
        let (x0, x1) = self.x_range();
        let cache = self.section_cache();
        let inset = 1e-6 * (x1 - x0);
        (0..=n)
            .map(|k| {
                let x = x0 + (x1 - x0) * k as f64 / n as f64;
                match cache.section_at(x.clamp(x0 + inset, x1 - inset)) {
                    Some(s) => (Vec3::new(x, s.y, s.z), (s.half_width * s.half_height).sqrt()),
                    None => (Vec3::new(x, self.position.y, self.position.z), 0.0),
                }
            })
            .collect()
    }

    /// Lowest point of the surface, plane axes.
    pub fn lowest_z(&self) -> f64 {
        self.world_triangles(40, 12).iter().flatten().fold(f64::INFINITY, |z, p| z.min(p.z))
    }

    pub fn validate(&self) -> Result<(), String> {
        if !self.triangles.is_empty() {
            if self.triangles.len() < 4 {
                return Err(format!("fuselage '{}': too few triangles", self.name));
            }
            return Ok(());
        }
        if let Some(n) = &self.nurbs {
            if n.frames.len() < 2 {
                return Err(format!("fuselage '{}' needs at least 2 NURBS frames", self.name));
            }
            if n.frames.iter().any(|f| f.points.len() < 2) {
                return Err(format!("fuselage '{}': every NURBS frame needs at least 2 points", self.name));
            }
        } else {
            if self.frames.len() < 2 {
                return Err(format!("fuselage '{}' needs at least 2 frames", self.name));
            }
            for w in self.frames.windows(2) {
                if w[1].x <= w[0].x {
                    return Err(format!("fuselage '{}': frame x positions must increase", self.name));
                }
            }
        }
        if self.nx < 2 || self.nh < 2 {
            return Err(format!("fuselage '{}': at least 2 panels in each direction", self.name));
        }
        Ok(())
    }

    /// Interpolated elliptic frames with cosine spacing.
    pub fn stations(&self) -> Vec<FuseFrame> {
        let xs: Vec<f64> = self.frames.iter().map(|f| f.x).collect();
        let sp = |g: fn(&FuseFrame) -> f64| CubicSpline::new(&xs, &self.frames.iter().map(g).collect::<Vec<_>>());
        let (sz, sw, sh) = (sp(|f| f.z), sp(|f| f.half_width), sp(|f| f.half_height));
        let (x0, x1) = (xs[0], xs[xs.len() - 1]);
        let minr = 1e-3 * (x1 - x0);
        distribution(Spacing::Cosine, self.nx)
            .into_iter()
            .map(|t| {
                let x = x0 + t * (x1 - x0);
                FuseFrame { x, z: sz.eval(x), half_width: sw.eval(x).max(minr), half_height: sh.eval(x).max(minr) }
            })
            .collect()
    }

    /// Surface point of an elliptic frame: hoop angle phi in [0, pi] from top
    /// to bottom on the right side (negative y for `left`).
    pub fn point(&self, f: &FuseFrame, phi: f64, left: bool) -> Vec3 {
        let e = 2.0 / self.exponent.max(1.0);
        let (s, c) = phi.sin_cos();
        let y = f.half_width * s.abs().powf(e) * s.signum();
        let z = f.z + f.half_height * c.abs().powf(e) * c.signum();
        self.position + Vec3::new(f.x, if left { -y } else { y }, z)
    }

    /// Structured surface grid of one half, plane axes: [i along x][k top->bottom].
    /// None for triangulated fuselages.
    pub fn grid(&self, nx: usize, nh: usize, left: bool) -> Option<Vec<Vec<Vec3>>> {
        if !self.triangles.is_empty() {
            return None;
        }
        let nh = nh.max(2);
        if let Some(n) = &self.nurbs {
            let s = n.surface(left);
            let ((u0, u1), (v0, v1)) = s.domain();
            let mut us = distribution(Spacing::Cosine, nx.max(2));
            let mut vs = distribution(Spacing::Uniform, nh);
            // A degree-one knot is a physical facet boundary. Sampling across
            // it cuts off corners and rounds blunt end caps during refinement.
            for (samples, knots, degree, lo, hi) in [(&mut us, &s.ku, s.pu, u0, u1), (&mut vs, &s.kv, s.pv, v0, v1)] {
                if degree == 1 {
                    samples.extend(knots.iter().map(|k| (k - lo) / (hi - lo)));
                    samples.sort_by(f64::total_cmp);
                    samples.dedup_by(|a, b| (*a - *b).abs() < 1e-12);
                }
            }
            let g = us.iter().map(|&u| vs.iter().map(|&v| self.position + s.eval(u0 + u * (u1 - u0), v0 + v * (v1 - v0))).collect()).collect();
            return Some(g);
        }
        let mut f = self.clone();
        f.nx = nx.max(2);
        let st = f.stations();
        Some(st.iter().map(|fr| (0..=nh).map(|k| self.point(fr, std::f64::consts::PI * k as f64 / nh as f64, left)).collect()).collect())
    }

    /// Centroid of the skin, where the fuselage's own mass acts.
    pub fn skin_centroid(&self) -> Vec3 {
        let (mut sum, mut total) = (Vec3::ZERO, 0.0);
        for t in self.world_triangles(30, 12) {
            let a = 0.5 * (t[1] - t[0]).cross(t[2] - t[0]).norm();
            sum += (t[0] + t[1] + t[2]) * (a / 3.0);
            total += a;
        }
        if total > 0.0 { sum / total } else { self.position }
    }

    /// The whole surface as triangles in plane axes.
    pub fn world_triangles(&self, nx: usize, nh: usize) -> Vec<[Vec3; 3]> {
        if !self.triangles.is_empty() {
            return self.triangles.iter().map(|t| [t[0] + self.position, t[1] + self.position, t[2] + self.position]).collect();
        }
        let mut out = Vec::new();
        for left in [false, true] {
            if let Some(g) = self.grid(nx, nh, left) {
                for i in 0..g.len() - 1 {
                    for k in 0..g[i].len() - 1 {
                        let (a, b, c, d) = (g[i][k], g[i + 1][k], g[i + 1][k + 1], g[i][k + 1]);
                        if left {
                            out.extend([[a, c, b], [a, d, c]]);
                        } else {
                            out.extend([[a, b, c], [a, c, d]]);
                        }
                    }
                }
            }
        }
        out
    }

    /// Precomputed section-query accelerator for repeated `section_at` /
    /// `inside_body` calls (avoids re-tessellating NURBS or rebuilding cubic
    /// splines on every query).
    pub fn section_cache(&self) -> FuseSectionCache {
        if self.triangles.is_empty() && self.nurbs.is_none() {
            if self.frames.is_empty() {
                return FuseSectionCache::Empty;
            }
            let xs: Vec<f64> = self.frames.iter().map(|f| f.x).collect();
            let ws: Vec<f64> = self.frames.iter().map(|f| f.half_width).collect();
            let hs: Vec<f64> = self.frames.iter().map(|f| f.half_height).collect();
            let zs: Vec<f64> = self.frames.iter().map(|f| f.z).collect();
            FuseSectionCache::Elliptic {
                x0: xs[0],
                x1: *xs.last().unwrap(),
                pos: self.position,
                w: CubicSpline::new(&xs, &ws),
                h: CubicSpline::new(&xs, &hs),
                z: CubicSpline::new(&xs, &zs),
            }
        } else {
            FuseSectionCache::Tris(self.world_triangles(40, 12))
        }
    }

    /// Cross section at plane x (None outside the fuse).
    pub fn section_at(&self, x_plane: f64) -> Option<FuseSection> {
        self.section_cache().section_at(x_plane)
    }

    /// Wetted area.
    pub fn wetted_area(&self) -> f64 {
        self.world_triangles(48, 24).iter().map(|t| 0.5 * (t[1] - t[0]).cross(t[2] - t[0]).norm()).sum()
    }

    /// Max equivalent diameter / length (for form factor).
    pub fn fineness_inverse(&self) -> f64 {
        let l = self.length();
        if l <= 0.0 {
            return 0.0;
        }
        self.axis_stations(40).iter().map(|(_, r)| 2.0 * r / l).fold(0.0, f64::max)
    }
}

/// Extent of a body's cross section, plane axes.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct FuseSection {
    pub half_width: f64,
    pub half_height: f64,
    /// centre
    pub y: f64,
    pub z: f64,
}

/// Precomputed fuselage section interpolator for fast repeated `section_at` queries.
#[allow(clippy::large_enum_variant)]
pub enum FuseSectionCache {
    Empty,
    Elliptic {
        x0: f64,
        x1: f64,
        pos: Vec3,
        w: CubicSpline,
        h: CubicSpline,
        z: CubicSpline,
    },
    Tris(Vec<crate::cad::Tri>),
}

impl FuseSectionCache {
    pub fn section_at(&self, x_plane: f64) -> Option<FuseSection> {
        match self {
            FuseSectionCache::Empty => None,
            FuseSectionCache::Elliptic { x0, x1, pos, w, h, z } => {
                let x = x_plane - pos.x;
                if x < *x0 || x > *x1 {
                    return None;
                }
                Some(FuseSection { half_width: w.eval(x), half_height: h.eval(x), y: pos.y, z: z.eval(x) + pos.z })
            }
            FuseSectionCache::Tris(tris) => {
                let (mut lo, mut hi) = ((f64::MAX, f64::MAX), (f64::MIN, f64::MIN));
                for t in tris {
                    for k in 0..3 {
                        let (a, b) = (t[k], t[(k + 1) % 3]);
                        if (a.x - x_plane) * (b.x - x_plane) <= 0.0 && (a.x - b.x).abs() > 1e-15 {
                            let s = (x_plane - a.x) / (b.x - a.x);
                            let p = a.lerp(b, s);
                            lo = (lo.0.min(p.y), lo.1.min(p.z));
                            hi = (hi.0.max(p.y), hi.1.max(p.z));
                        }
                    }
                }
                if lo.0 > hi.0 {
                    return None;
                }
                Some(FuseSection { half_width: 0.5 * (hi.0 - lo.0), half_height: 0.5 * (hi.1 - lo.1), y: 0.5 * (hi.0 + lo.0), z: 0.5 * (hi.1 + lo.1) })
            }
        }
    }
}

