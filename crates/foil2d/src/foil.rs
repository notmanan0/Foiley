//! Airfoil geometry.

use crate::gen::Recipe;
use crate::FoilError;
use crate::geom::geopar;
use crate::spline::{scalc, segspl, seval, sinvrt};
use crate::xfoil::{XFoil, IBX, IQX};
use serde::{Deserialize, Serialize};

/// An airfoil: coordinates ordered from the trailing edge along the upper
/// surface to the leading edge and back along the lower surface
/// (counter-clockwise, "Selig" order), chord normally 1.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Foil {
    pub name: String,
    pub x: Vec<f64>,
    pub y: Vec<f64>,
    /// Trailing-edge flap hinge (x/c, y/t in 0..1), if this foil is used as a
    /// control surface in a 3D wing.  Deflection is applied by the 3D mesher.
    #[serde(default)]
    pub hinge: Option<(f64, f64)>,
    /// Free-form description / provenance ("NACA 2412", "flap 10 deg"...).
    #[serde(default)]
    pub note: String,
    /// How the shape was generated (NACA designation, CST weights, ...), so
    /// editors can reopen it.  Operations that change the shape clear it.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub recipe: Option<Recipe>,
}

/// Geometric properties of a foil.
#[derive(Clone, Copy, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct FoilProps {
    pub points: usize,
    pub chord: f64,
    /// max thickness / chord
    pub thickness: f64,
    pub x_thickness: f64,
    /// max camber / chord
    pub camber: f64,
    pub x_camber: f64,
    /// leading-edge radius / chord
    pub le_radius: f64,
    /// trailing-edge gap / chord
    pub te_gap: f64,
    /// trailing-edge included angle, degrees
    pub te_angle: f64,
    /// cross-section area / chord^2
    pub area: f64,
}

/// Whether a .dat title must be written in quotes to read back unchanged:
/// its first two tokens would read as a point, or it is itself quoted.
fn title_needs_quotes(name: &str) -> bool {
    let numeric = name.split(|c: char| c.is_whitespace() || c == ',' || c == ';').filter(|t| !t.is_empty()).take(2).filter(|t| t.parse::<f64>().is_ok()).count() == 2;
    numeric || (name.len() >= 2 && name.starts_with('"') && name.ends_with('"'))
}

/// 1-based copy (index 0 unused) as the XFoil engine expects.
fn one_based(v: &[f64]) -> Vec<f64> {
    let mut o = Vec::with_capacity(v.len() + 1);
    o.push(0.0);
    o.extend_from_slice(v);
    o
}

fn quiet_engine() -> XFoil {
    crate::set_quiet(true);
    let mut xf = XFoil::new();
    xf.verbose = false;
    xf.par_inner = false;
    xf
}

/// The leading numbers of a coordinate line, separated by blanks, tabs,
/// commas or semicolons.  In "1,000000 0,001260" the commas are decimal.
fn dat_numbers(l: &str) -> Vec<f64> {
    let blank = |c: char| c.is_whitespace() || c == ';';
    let tokens: Vec<&str> = l.split(blank).filter(|t| !t.is_empty()).collect();
    let decimal_comma = |t: &&str| {
        let digits = |s: &str| !s.is_empty() && s.chars().all(|c| c.is_ascii_digit());
        t.split_once(',').is_some_and(|(a, b)| digits(a.trim_start_matches(['-', '+'])) && digits(b))
    };
    if tokens.len() >= 2 && tokens.iter().take(2).all(decimal_comma) {
        return tokens.iter().map_while(|t| t.replace(',', ".").parse().ok()).collect();
    }
    l.split(|c: char| blank(c) || c == ',').filter(|t| !t.is_empty()).map_while(|t| t.parse().ok()).collect()
}

/// Where the second surface starts in a list of two surfaces that both run
/// from the leading to the trailing edge: x rises, falls back over nearly
/// the whole chord in one step, and rises again.
fn two_surfaces(pts: &[(f64, f64)]) -> Option<usize> {
    let (lo, hi) = pts.iter().fold((f64::MAX, f64::MIN), |(a, b), p| (a.min(p.0), b.max(p.0)));
    let c = hi - lo;
    let k = (1..pts.len()).find(|&i| pts[i - 1].0 - pts[i].0 > 0.9 * c)?;
    let rises = |s: &[(f64, f64)]| s.len() > 2 && s[0].0 - lo < 0.05 * c && s.windows(2).all(|w| w[1].0 > w[0].0 - 0.01 * c);
    (rises(&pts[..k]) && rises(&pts[k..])).then_some(k)
}

fn finite(v: &[f64]) -> Result<(), FoilError> {
    if v.iter().any(|x| !x.is_finite()) {
        return Err(FoilError::Geometry("the values must be finite numbers".into()));
    }
    Ok(())
}

struct SurfaceSpline {
    x: Vec<f64>,
    y: Vec<f64>,
    s: Vec<f64>,
    xp: Vec<f64>,
    yp: Vec<f64>,
    ile: usize,
}

impl SurfaceSpline {
    fn new(foil: &Foil) -> Self {
        let n = foil.n();
        let x = one_based(&foil.x);
        let y = one_based(&foil.y);
        let mut s = vec![0.0; n + 1];
        let mut xp = vec![0.0; n + 1];
        let mut yp = vec![0.0; n + 1];
        scalc(&x, &y, &mut s, n);
        segspl(&x, &mut xp, &s, n);
        segspl(&y, &mut yp, &s, n);
        Self { x, y, s, xp, yp, ile: foil.le_index() + 1 }
    }

    fn surface_y(&self, xc: f64) -> (f64, f64) {
        let Self { x, y, s, xp, yp, ile } = self;
        let ile = *ile;
        let n = x.len() - 1;
        let xmin = x[ile];
        let xmax = x[1].max(x[n]);
        let xi = xmin + xc.clamp(0.0, 1.0) * (xmax - xmin);
        // XFoil's Newton inversion where it stays on its surface; near the
        // leading edge it can jump to the other one, so check and bisect
        let invert = |guess: f64, te: f64| {
            let (lo, hi) = (te.min(s[ile]), te.max(s[ile]));
            let mut si = guess;
            sinvrt(&mut si, xi, x, xp, s, n);
            if (lo..=hi).contains(&si) && (seval(si, x, xp, s, n) - xi).abs() <= 1e-7 * (xmax - xmin) {
                return si;
            }
            // x falls from the trailing edge (a) to the leading edge (b)
            let (mut a, mut b) = (te, s[ile]);
            for _ in 0..60 {
                let m = 0.5 * (a + b);
                if seval(m, x, xp, s, n) >= xi {
                    a = m;
                } else {
                    b = m;
                }
            }
            0.5 * (a + b)
        };
        let su = invert(s[1] + (s[ile] - s[1]) * (1.0 - xc), s[1]);
        let sl = invert(s[ile] + (s[n] - s[ile]) * xc, s[n]);
        (seval(su, y, yp, s, n), seval(sl, y, yp, s, n))
    }
}

impl Foil {
    pub fn new(name: impl Into<String>, x: Vec<f64>, y: Vec<f64>) -> Result<Foil, FoilError> {
        let f = Foil { name: name.into(), x, y, hinge: None, note: String::new(), recipe: None };
        f.validate()?;
        Ok(f)
    }

    pub fn n(&self) -> usize {
        self.x.len()
    }

    /// Check that the geometry is usable by the solvers.
    pub fn validate(&self) -> Result<(), FoilError> {
        let n = self.x.len();
        if n != self.y.len() {
            return Err(FoilError::Geometry("x and y have different lengths".into()));
        }
        if n < 10 {
            return Err(FoilError::Geometry(format!("only {n} points; at least 10 are needed")));
        }
        if n > IBX - 2 {
            return Err(FoilError::Geometry(format!("{n} points; the maximum is {}", IBX - 2)));
        }
        if self.x.iter().chain(&self.y).any(|v| !v.is_finite()) {
            return Err(FoilError::Geometry("coordinates contain NaN or infinite values".into()));
        }
        // lengths, areas and spline sums of larger values overflow
        if self.x.iter().chain(&self.y).any(|v| v.abs() > 1e6) {
            return Err(FoilError::Geometry("coordinates larger than 1e6 in magnitude".into()));
        }
        let chord = self.x.iter().cloned().fold(f64::MIN, f64::max) - self.x.iter().cloned().fold(f64::MAX, f64::min);
        if chord <= 1e-9 {
            return Err(FoilError::Geometry("zero chord".into()));
        }
        Ok(())
    }

    /// A NACA section from its designation: 4-digit ("2412"), 5-digit
    /// ("23012", reflexed "23112", any design CL "43012"), 4-digit modified
    /// ("0012-64"), 16-series ("16-212"), 6-series ("63-206", "64(2)-415",
    /// "65-415 a=0.5") or 6A-series ("64A010"); "closed TE" after a 4- or
    /// 5-digit code closes its trailing edge.  See [`crate::gen::naca::parse`].
    ///
    /// The codes XFoil's NACA command accepts (4-digit, 210xx-250xx) give
    /// exactly the geometry of earlier Foiley versions.
    ///
    /// Codes that do not parse but are digits joined only by separators, as
    /// Foiley 1.1 read them ("24-12", "23-012", "24_12"), give the section
    /// of those digits.  Trailing words are not dropped: "2412 mod" is an
    /// error, not NACA 2412.
    pub fn naca(code: &str) -> Result<Foil, FoilError> {
        Recipe::Naca { designation: code.to_string() }.generate(None)
    }

    /// Generate a foil from a recipe, named `name` (a NACA section keeps its
    /// designation as the name when `name` is `None`).
    pub fn from_recipe(recipe: &Recipe, name: Option<&str>) -> Result<Foil, FoilError> {
        recipe.generate(name)
    }

    /// Parse a coordinate file (Selig or Lednicer .dat; blanks, tabs or commas).
    pub fn from_dat(text: &str, fallback_name: &str) -> Result<Foil, FoilError> {
        let mut name = String::new();
        let mut pts: Vec<(f64, f64)> = Vec::new();
        // numbers on the first two numeric lines
        let mut widths = [0usize; 2];
        let mut rows: Vec<Vec<f64>> = Vec::new();
        for line in text.trim_start_matches('\u{feff}').lines() {
            let l = line.trim();
            if l.is_empty() || l.starts_with(['#', '!', '%']) {
                continue;
            }
            let nums = dat_numbers(l);
            if nums.len() >= 2 {
                // MSES separates the elements of a section by "999. 999."
                if nums[0] == 999.0 && nums[1] == 999.0 {
                    break;
                }
                if let Some(w) = widths.get_mut(pts.len()) {
                    *w = nums.len();
                }
                pts.push((nums[0], nums[1]));
                rows.push(nums);
            } else if pts.is_empty() && name.is_empty() {
                // to_dat quotes a title that would read as numbers, or one
                // that is itself quoted; anything else is kept as written
                name = match l.strip_prefix('"').and_then(|t| t.strip_suffix('"')) {
                    Some(inner) if title_needs_quotes(inner) => inner.to_string(),
                    _ => l.to_string(),
                };
            }
        }
        if name.is_empty() {
            name = fallback_name.to_string();
        }
        // MSES / ISES format: the first numeric line is the grid domain
        // (inlet, outlet, bottom, top)
        if widths[0] >= 4 && widths[1] < 4 {
            pts.remove(0);
            rows.remove(0);
        }
        // a leading column that only counts the points
        if rows.len() > 2 && rows.iter().enumerate().all(|(i, r)| r.len() >= 3 && r[0] == rows[0][0] + i as f64 && r[0].fract() == 0.0) {
            pts = rows.iter().map(|r| (r[1], r[2])).collect();
        }
        // Lednicer format: first numeric line holds the point counts (> 1).
        // Both surfaces then run from the leading to the trailing edge.
        let join = |upper: &[(f64, f64)], lower: &[(f64, f64)]| {
            let mut out: Vec<(f64, f64)> = upper.iter().rev().cloned().collect();
            let same = lower.first().is_some_and(|p| (p.0 - upper[0].0).abs() < 1e-9 && (p.1 - upper[0].1).abs() < 1e-9);
            out.extend(lower[usize::from(same)..].iter().cloned());
            out
        };
        let counts = pts.first().filter(|(a, b)| *a > 1.5 && *b > 1.5 && a.fract() == 0.0 && b.fract() == 0.0).map(|&(a, b)| (a as usize, b as usize));
        if let Some((nu, _)) = counts.filter(|(nu, nl)| nu.checked_add(*nl) == Some(pts.len() - 1)) {
            pts = join(&pts[1..nu + 1], &pts[nu + 1..]);
        } else if let Some(k) = two_surfaces(&pts) {
            // the same layout without the counts
            pts = join(&pts[..k], &pts[k..]);
        }
        // drop consecutive duplicates
        pts.dedup_by(|a, b| (a.0 - b.0).abs() < 1e-12 && (a.1 - b.1).abs() < 1e-12);
        let (mut x, mut y): (Vec<f64>, Vec<f64>) = pts.into_iter().unzip();
        // make counter-clockwise
        let n = x.len();
        let mut area = 0.0;
        for i in 0..n {
            let j = (i + 1) % n;
            area += 0.5 * (y[i] + y[j]) * (x[i] - x[j]);
        }
        if area < 0.0 {
            x.reverse();
            y.reverse();
        }
        let mut f = Foil::new(name.trim().to_string(), x, y)?;
        // surfaces that touch or cross at the trailing edge are common in
        // published files; anywhere else the points are not a contour
        crate::gen::check_contour_until(&f, "these coordinates are not an airfoil contour", 0.9)?;
        f.note = "loaded from file".into();
        if let Some(mut u) = f.to_unit_chord() {
            u.note = format!("loaded from file (scaled from chord {:.6})", f.x_range().1 - f.x_range().0);
            return Ok(u);
        }
        Ok(f)
    }

    fn x_range(&self) -> (f64, f64) {
        self.x.iter().fold((f64::MAX, f64::MIN), |(a, b), &x| (a.min(x), b.max(x)))
    }

    /// This foil scaled to unit chord with its leading edge at the origin
    /// (not rotated), or `None` when it is already there.
    ///
    /// The solver and the geometry operations take the chord to be 1, so
    /// coordinates in percent, millimetres or metres would otherwise give
    /// coefficients multiplied by the chord.  A deflected flap shortens the
    /// chord of a unit foil but not its contour; such a foil keeps its scale.
    fn to_unit_chord(&self) -> Option<Foil> {
        let (x0, x1) = self.x_range();
        let ile = self.le_index();
        let half_contour = 0.5 * (1..self.n()).map(|i| (self.x[i] - self.x[i - 1]).hypot(self.y[i] - self.y[i - 1])).sum::<f64>();
        let other_unit = x1 - x0 > 1.03 || half_contour < 0.97;
        let c = self.chord_length();
        // 0.3%: rounding of the end points, and flap angles too small to see
        let scaled = other_unit || ((c - 1.0).abs() > 0.003 && !self.is_flapped());
        let moved = x0.abs() > 0.01 || self.y[ile].abs() > 0.01;
        if !scaled && !moved {
            return None;
        }
        let chord = if !scaled {
            1.0
        } else if self.is_flapped() {
            x1 - x0
        } else {
            c
        };
        let (xl, yl) = (x0, self.y[ile]);
        let mut f = self.clone();
        f.x.iter_mut().for_each(|x| *x = (*x - xl) / chord);
        f.y.iter_mut().for_each(|y| *y = (*y - yl) / chord);
        Some(f)
    }

    /// Distance from the middle of the trailing edge to the point farthest
    /// from it.
    fn chord_length(&self) -> f64 {
        let n = self.n();
        let (xt, yt) = (0.5 * (self.x[0] + self.x[n - 1]), 0.5 * (self.y[0] + self.y[n - 1]));
        self.x.iter().zip(&self.y).map(|(x, y)| (x - xt).hypot(y - yt)).fold(0.0, f64::max)
    }

    /// Whether the mean line has a kink of more than about 5 degrees behind
    /// the nose, as at the hinge of a deflected flap.
    fn is_flapped(&self) -> bool {
        const M: usize = 50;
        let _q = crate::quiet_scope();
        let spline = SurfaceSpline::new(self);
        let (x0, x1) = self.x_range();
        let c: Vec<f64> = (0..=M)
            .map(|i| {
                let (u, l) = spline.surface_y(i as f64 / M as f64);
                0.5 * (u + l) / (x1 - x0)
            })
            .collect();
        let angle = |i: usize, j: usize| ((c[j] - c[i]) * M as f64 / (j - i) as f64).atan();
        // slopes over 4% of chord on both sides of a 4% gap
        (M / 8..M - 4).any(|i| (angle(i + 1, i + 3) - angle(i - 3, i - 1)).abs() > 0.09)
    }

    pub fn load(path: &std::path::Path) -> Result<Foil, FoilError> {
        // titles are often Latin-1
        let bytes = std::fs::read(path).map_err(|e| FoilError::Io(format!("{}: {e}", path.display())))?;
        let text = String::from_utf8_lossy(&bytes);
        let stem = path.file_stem().map(|s| s.to_string_lossy().to_string()).unwrap_or_default();
        Foil::from_dat(&text, &stem)
    }

    /// Selig-format .dat text.
    pub fn to_dat(&self) -> String {
        let mut s = if title_needs_quotes(&self.name) { format!("\"{}\"\n", self.name) } else { format!("{}\n", self.name) };
        for (x, y) in self.x.iter().zip(&self.y) {
            s.push_str(&format!("{:10.6} {:10.6}\n", x, y));
        }
        s
    }

    pub fn save(&self, path: &std::path::Path) -> Result<(), FoilError> {
        std::fs::write(path, self.to_dat()).map_err(|e| FoilError::Io(format!("{}: {e}", path.display())))
    }

    /// Build an XFoil engine instance with this foil as the buffer airfoil,
    /// paneled with `npan` panels (XFoil PANGEN).
    pub fn engine(&self, pan: &Paneling) -> Result<XFoil, FoilError> {
        self.validate()?;
        let unit = self.to_unit_chord();
        let foil = unit.as_ref().unwrap_or(self);
        let mut xf = quiet_engine();
        let n = foil.n();
        xf.set_buffer(&one_based(&foil.x), &one_based(&foil.y), n, &foil.name);
        xf.npan = pan.panels.clamp(20, IQX - 6);
        xf.cvpar = pan.le_bunching;
        xf.cterat = pan.te_bunching;
        xf.ctrrat = pan.refined_ratio;
        xf.pangen(false);
        if xf.n < 10 {
            return Err(FoilError::Geometry("paneling failed".into()));
        }
        Ok(xf)
    }

    /// Build an XFoil engine with the panel nodes `input` asks for: PANGEN
    /// ([`Foil::engine`]) or the coordinates themselves (XFoil LOAD + PCOP).
    pub fn engine_nodes(&self, input: &NodeInput) -> Result<XFoil, FoilError> {
        if let NodeInput::Pangen(p) = input {
            return self.engine(p);
        }
        self.validate()?;
        let unit = self.to_unit_chord();
        let foil = unit.as_ref().unwrap_or(self);
        let n = foil.n();
        if n > IQX - 5 {
            return Err(FoilError::Geometry(format!("'{}' has {n} points: preserving them as panel nodes allows at most {}; use PANGEN paneling", self.name, IQX - 5)));
        }
        let mut xf = quiet_engine();
        xf.set_buffer(&one_based(&foil.x), &one_based(&foil.y), n, &foil.name);
        xf.abcopy(false);
        if xf.n < 10 {
            return Err(FoilError::Geometry(format!("'{}': fewer than 10 distinct panel nodes", self.name)));
        }
        Ok(xf)
    }

    /// Repanel with XFoil's curvature-based distribution.
    pub fn repaneled(&self, pan: &Paneling) -> Result<Foil, FoilError> {
        let xf = self.engine(pan)?;
        let mut f = self.clone();
        f.x = xf.x[1..=xf.n].to_vec();
        f.y = xf.y[1..=xf.n].to_vec();
        f.note = format!("repaneled ({} panels)", xf.n);
        // regenerating from the recipe would undo the new paneling
        f.recipe = None;
        Ok(f)
    }

    /// Geometric properties (via XFoil GEOPAR on a spline of the coordinates).
    pub fn props(&self) -> FoilProps {
        let n = self.n();
        if n < 3 || self.validate().is_err() {
            return FoilProps::default();
        }
        let x = one_based(&self.x);
        let y = one_based(&self.y);
        let mut s = vec![0.0; n + 1];
        let mut xp = vec![0.0; n + 1];
        let mut yp = vec![0.0; n + 1];
        scalc(&x, &y, &mut s, n);
        segspl(&x, &mut xp, &s, n);
        segspl(&y, &mut yp, &s, n);
        let _q = crate::quiet_scope();
        let g = geopar(&x, &xp, &y, &yp, &s, n, false);
        let gap = ((self.x[0] - self.x[n - 1]).powi(2) + (self.y[0] - self.y[n - 1]).powi(2)).sqrt();
        let ch = if g.chord > 0.0 { g.chord } else { 1.0 };
        let xle = seval(g.sle, &x, &xp, &s, n);
        let (mut thickness, mut x_thickness) = (g.thick / ch, (g.xthick - xle) / ch);
        let (mut camber, mut x_camber) = (g.cambr / ch, (g.xcambr - xle) / ch);
        // XFoil's opposite-point search can leave the contour (steep blunt
        // trailing edges, large flaps); the surfaces at equal x tell
        let (xs, cl, tl) = self.normalized().camber_thickness(120);
        let peak = |v: &[f64]| (0..v.len()).fold(0, |k, i| if v[i].abs() > v[k].abs() { i } else { k });
        let (it, ic) = (peak(&tl), peak(&cl));
        let off = |a: f64, b: f64| (a - b).abs() > 0.1 * b.abs() + 0.005;
        if off(thickness, tl[it]) || off(camber, cl[ic]) {
            (thickness, x_thickness, camber, x_camber) = (tl[it], xs[it], cl[ic], xs[ic]);
        }
        FoilProps {
            points: n,
            chord: g.chord,
            thickness,
            x_thickness,
            camber,
            x_camber,
            le_radius: g.radle / ch,
            te_gap: gap / ch,
            te_angle: g.angte.to_degrees(),
            area: g.area / (ch * ch),
        }
    }

    /// Index of the leading-edge point (minimum x).
    pub fn le_index(&self) -> usize {
        let mut k = 0;
        for i in 1..self.n() {
            if self.x[i] < self.x[k] {
                k = i;
            }
        }
        k
    }

    /// y of the upper and lower surfaces at chord position `xc` (0..1, in
    /// the foil's own x range), by spline inversion.
    pub fn surface_y(&self, xc: f64) -> (f64, f64) {
        let _q = crate::quiet_scope();
        SurfaceSpline::new(self).surface_y(xc)
    }

    /// Camber and thickness lines at `m+1` cosine-spaced stations:
    /// returns (x, camber, thickness).
    pub fn camber_thickness(&self, m: usize) -> (Vec<f64>, Vec<f64>, Vec<f64>) {
        let xs = foiley_core::interp::distribution(foiley_core::Spacing::Cosine, m);
        let mut c = Vec::with_capacity(xs.len());
        let mut t = Vec::with_capacity(xs.len());
        let _q = crate::quiet_scope();
        let spline = SurfaceSpline::new(self);
        for &xc in &xs {
            let (yu, yl) = spline.surface_y(xc);
            c.push(0.5 * (yu + yl));
            t.push(yu - yl);
        }
        (xs, c, t)
    }

    /// Mid-camber line y at chord fraction `xc` (used by the thin-surface 3D solvers).
    pub fn camber_at(&self, xc: f64) -> f64 {
        let (u, l) = self.surface_y(xc);
        0.5 * (u + l)
    }

    /// Thickness-to-chord ratio t/c at chord fraction `xc` (0..1), measured
    /// on the normalised foil (unit chord, LE at origin, chord along x).
    pub fn thickness_at(&self, xc: f64) -> f64 {
        if self.n() < 3 || self.validate().is_err() {
            return 0.0;
        }
        let n = self.normalized();
        let (u, l) = n.surface_y(xc.clamp(0.0, 1.0));
        (u - l).max(0.0)
    }

    /// Hash of the normalized coordinates (unit chord, LE at the origin,
    /// de-rotated), quantized to 1e-9 chord.  Name, note and hinge are not
    /// part of it.
    pub fn geom_hash(&self) -> foiley_core::hash::Hash32 {
        let g = if self.n() >= 3 { self.normalized() } else { self.clone() };
        let mut h = foiley_core::hash::Hasher::new();
        h.tag("foiley.foil.v1").f64s(&g.x).f64s(&g.y);
        h.finish()
    }

    /// Normalise: de-rotate, unit chord, LE at origin.
    pub fn normalized(&self) -> Foil {
        let ile = self.le_index();
        let (xl, yl) = (self.x[ile], self.y[ile]);
        let n = self.n();
        let xt = 0.5 * (self.x[0] + self.x[n - 1]);
        let yt = 0.5 * (self.y[0] + self.y[n - 1]);
        let ang = (yt - yl).atan2(xt - xl);
        let ch = ((xt - xl).powi(2) + (yt - yl).powi(2)).sqrt().max(1e-12);
        let (s, c) = (-ang).sin_cos();
        let mut f = self.clone();
        for i in 0..n {
            let dx = self.x[i] - xl;
            let dy = self.y[i] - yl;
            f.x[i] = (c * dx - s * dy) / ch;
            f.y[i] = (s * dx + c * dy) / ch;
        }
        f.note = "normalized".into();
        f.recipe = None;
        f
    }

    /// Linear blend between two foils (`t` = 0 gives `a`, 1 gives `b`),
    /// done on camber and thickness so the result stays well formed.
    pub fn interpolate(a: &Foil, b: &Foil, t: f64, name: &str) -> Result<Foil, FoilError> {
        if !(0.0..=1.0).contains(&t) {
            return Err(FoilError::Geometry(format!("the blend fraction must be between 0 and 1, not {t}")));
        }
        if t == 0.0 || t == 1.0 {
            let mut f = if t == 0.0 { a } else { b }.normalized();
            f.name = name.to_string();
            return Ok(f);
        }
        let m = 100;
        let (xs, ca, ta) = a.normalized().camber_thickness(m);
        let (_, cb, tb) = b.normalized().camber_thickness(m);
        let mut x = Vec::new();
        let mut y = Vec::new();
        for i in (0..=m).rev() {
            let c = ca[i] + t * (cb[i] - ca[i]);
            let th = ta[i] + t * (tb[i] - ta[i]);
            x.push(xs[i]);
            y.push(c + 0.5 * th);
        }
        for i in 1..=m {
            let c = ca[i] + t * (cb[i] - ca[i]);
            let th = ta[i] + t * (tb[i] - ta[i]);
            x.push(xs[i]);
            y.push(c - 0.5 * th);
        }
        let mut f = Foil::new(name, x, y)?;
        f.note = format!("{:.0}% {} / {:.0}% {}", (1.0 - t) * 100.0, a.name, t * 100.0, b.name);
        crate::gen::check_contour(&f, "blend")?;
        Ok(f)
    }

    /// Run an XFoil GDES operation on this foil's coordinates (the buffer
    /// airfoil) and return the result.
    fn gdes(&self, op: impl FnOnce(&mut XFoil, &mut crate::gdes::GdesState), note: String) -> Result<Foil, FoilError> {
        self.validate()?;
        crate::set_quiet(true);
        let unit = self.to_unit_chord();
        let foil = unit.as_ref().unwrap_or(self);
        let mut xf = XFoil::new();
        xf.verbose = false;
        let n = foil.n();
        xf.set_buffer(&one_based(&foil.x), &one_based(&foil.y), n, &foil.name);
        xf.abcopy(false);
        let mut st = crate::gdes::GdesState::default();
        crate::gdes::begin(&xf, &mut st);
        op(&mut xf, &mut st);
        let nb = xf.nb;
        let mut f = self.clone();
        f.recipe = None;
        f.x = xf.xb[1..=nb].to_vec();
        f.y = xf.yb[1..=nb].to_vec();
        f.validate()?;
        // a contour that already crossed is not this operation's doing
        if crate::gen::check_contour(foil, "").is_ok() {
            crate::gen::check_contour(&f, &note)?;
        }
        f.note = note;
        Ok(f)
    }

    /// Deflect a trailing-edge flap: hinge at `x_hinge` (x/c) and relative
    /// height `y_rel` (0 = lower surface, 1 = upper), `deg` positive down.
    pub fn with_flap(&self, x_hinge: f64, y_rel: f64, deg: f64) -> Result<Foil, FoilError> {
        finite(&[x_hinge, y_rel, deg])?;
        if deg == 0.0 {
            return Ok(self.clone());
        }
        if !(0.05..0.98).contains(&x_hinge) {
            return Err(FoilError::Geometry("flap hinge x/c must be between 0.05 and 0.98".into()));
        }
        let mut f = self.gdes(|xf, _| crate::gdes::flap(xf, x_hinge, y_rel, deg), format!("flap {deg:+.1} deg at x/c={x_hinge}"))?;
        f.hinge = self.hinge;
        Ok(f)
    }
    /// Set the trailing-edge gap (fraction of chord), blended over `blend` (x/c).
    pub fn with_te_gap(&self, gap: f64, blend: f64) -> Result<Foil, FoilError> {
        finite(&[gap, blend])?;
        if !(0.0..=0.5).contains(&gap) || !(0.0..=1.0).contains(&blend) {
            return Err(FoilError::Geometry("the trailing-edge gap must be between 0 and 0.5 of the chord, its blending distance between 0 and 1".into()));
        }
        self.gdes(|xf, _| crate::gdes::te_gap(xf, gap, blend), format!("TE gap {gap}"))
    }
    /// Scale the leading-edge radius by `factor`, blended to `blend` (x/c).
    pub fn with_le_radius(&self, factor: f64, blend: f64) -> Result<Foil, FoilError> {
        finite(&[factor, blend])?;
        if factor <= 0.0 || blend <= 0.0 {
            return Err(FoilError::Geometry("the leading-edge radius factor and its blending distance must be positive".into()));
        }
        self.gdes(|xf, _| crate::gdes::le_radius(xf, factor, blend), format!("LE radius x{factor}"))
    }
    /// Scale thickness and camber.
    ///
    /// XFoil's TFAC pairs each point with the point at the same x on the
    /// other surface.  On a blunt trailing edge cut at a slant (a cambered
    /// plate, say) one side can run past the other and the result is
    /// wrecked; that is reported as an error instead of returned.
    pub fn scaled_tc(&self, tfac: f64, cfac: f64) -> Result<Foil, FoilError> {
        finite(&[tfac, cfac])?;
        if tfac <= 0.0 {
            return Err(FoilError::Geometry("the thickness must be positive".into()));
        }
        let f = self.gdes(|xf, st| crate::gdes::scale_thickness_camber(xf, st, tfac, cfac), format!("thickness x{tfac}, camber x{cfac}"))?;
        let (before, after) = (self.props(), f.props());
        let close = |got: f64, want: f64| (got - want).abs() <= 0.1 * want.abs() + 2e-3;
        if !close(after.chord, before.chord) || !close(after.thickness, tfac * before.thickness) || !close(after.camber, cfac * before.camber) {
            return Err(FoilError::Geometry(format!(
                "XFoil's thickness/camber scaling did not work on '{}' (it gave t/c {:.2}%, camber {:.2}%); for a generated foil, generate it again at the new size",
                self.name,
                after.thickness * 100.0,
                after.camber * 100.0
            )));
        }
        Ok(f)
    }
    /// Set absolute max thickness and camber (chord fractions); `None` keeps.
    pub fn with_tc(&self, t: Option<f64>, c: Option<f64>) -> Result<Foil, FoilError> {
        let p = self.props();
        let tf = t.map(|v| if p.thickness > 0.0 { v / p.thickness } else { 1.0 }).unwrap_or(1.0);
        let cf = c.map(|v| if p.camber.abs() > 1e-9 { v / p.camber } else { 1.0 }).unwrap_or(1.0);
        if c.is_some() && p.camber.abs() <= 1e-9 && c.unwrap().abs() > 1e-9 {
            return Err(FoilError::Geometry("cannot set the camber of a symmetric foil by scaling; use interpolation with a cambered foil".into()));
        }
        self.scaled_tc(tf, cf)
    }
    /// Move the points of max thickness / max camber to new chord positions.
    pub fn with_high_points(&self, x_thick: f64, x_camber: f64) -> Result<Foil, FoilError> {
        finite(&[x_thick, x_camber])?;
        if !(0.0..1.0).contains(&x_thick) || !(0.0..1.0).contains(&x_camber) {
            return Err(FoilError::Geometry("the positions of maximum thickness and camber must be between 0 and 1".into()));
        }
        let f = self.gdes(|xf, st| crate::gdes::move_high_points(xf, st, x_thick, x_camber), format!("max t at {x_thick}, max c at {x_camber}"))?;
        // XFoil stretches the lines; far moves lose height or miss the target
        let (before, after) = (self.props(), f.props());
        let height = |got: f64, want: f64| (got - want).abs() <= 0.1 * want.abs() + 1e-3;
        // the top of a camber line is flat, so its position is less certain
        let place = |got: f64, want: f64| want == 0.0 || (got - want).abs() <= 0.08;
        let cambered = before.camber.abs() > 2e-3;
        if !height(after.thickness, before.thickness) || !place(after.x_thickness, x_thick) || (cambered && (!height(after.camber, before.camber) || !place(after.x_camber, x_camber))) {
            return Err(FoilError::Geometry(format!(
                "XFoil's method cannot move the high points of '{}' that far (it gave t/c {:.2}% at {:.3}, camber {:.2}% at {:.3})",
                self.name,
                after.thickness * 100.0,
                after.x_thickness,
                after.camber * 100.0,
                after.x_camber
            )));
        }
        Ok(f)
    }
    /// Rotate so that the chord line is horizontal.
    pub fn derotated(&self) -> Result<Foil, FoilError> {
        self.gdes(|xf, _| crate::gdes::derotate(xf), "derotated".into())
    }
}

/// XFoil PANGEN paneling parameters.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct Paneling {
    /// number of panel nodes (XFoil default 160, max 364)
    pub panels: usize,
    /// panel bunching by curvature (LE), 0..~2 (default 1)
    pub le_bunching: f64,
    /// TE/LE panel density ratio (default 0.15)
    pub te_bunching: f64,
    /// refined-area/LE panel density ratio (default 0.2)
    pub refined_ratio: f64,
}

impl Default for Paneling {
    fn default() -> Self {
        Paneling { panels: 160, le_bunching: 1.0, te_bunching: 0.15, refined_ratio: 0.2 }
    }
}

/// Where the solver's panel nodes come from (`AnalysisSettings::paneling`).
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum NodeInput {
    /// XFoil PANE: PANGEN repanels the input coordinates by curvature
    Pangen(Paneling),
    /// XFoil LOAD + PCOP: the input coordinates are the panel nodes
    /// (repeated consecutive points are dropped, as PCOP does)
    Preserve,
}

impl Default for NodeInput {
    fn default() -> Self {
        NodeInput::Pangen(Paneling::default())
    }
}

impl NodeInput {
    /// PANGEN parameters, if any.
    pub fn pangen(&self) -> Option<&Paneling> {
        match self {
            NodeInput::Pangen(p) => Some(p),
            NodeInput::Preserve => None,
        }
    }
}

/// Serialized as the PANGEN parameters (as `Paneling` was before) or as the
/// string "preserve".
#[derive(Serialize, Deserialize)]
#[serde(untagged)]
enum NodeInputRepr {
    Pangen(Paneling),
    Mode(String),
}

impl Serialize for NodeInput {
    fn serialize<S: serde::Serializer>(&self, s: S) -> Result<S::Ok, S::Error> {
        match self {
            NodeInput::Pangen(p) => NodeInputRepr::Pangen(*p),
            NodeInput::Preserve => NodeInputRepr::Mode("preserve".into()),
        }
        .serialize(s)
    }
}

impl<'de> Deserialize<'de> for NodeInput {
    fn deserialize<D: serde::Deserializer<'de>>(d: D) -> Result<Self, D::Error> {
        match NodeInputRepr::deserialize(d)? {
            NodeInputRepr::Pangen(p) => Ok(NodeInput::Pangen(p)),
            NodeInputRepr::Mode(m) if m.eq_ignore_ascii_case("preserve") => Ok(NodeInput::Preserve),
            NodeInputRepr::Mode(m) => Err(serde::de::Error::custom(format!("unknown paneling '{m}' (expected PANGEN parameters or \"preserve\")"))),
        }
    }
}

/// FNV-1a (64 bit) over the IEEE bits of the node coordinates, in order
/// x1, y1, x2, y2, ...: identical nodes give the same hash on every platform.
pub fn node_hash(x: &[f64], y: &[f64]) -> u64 {
    let mut h: u64 = 0xcbf29ce484222325;
    for (a, b) in x.iter().zip(y) {
        for v in [a.to_bits(), b.to_bits()] {
            for byte in v.to_le_bytes() {
                h ^= byte as u64;
                h = h.wrapping_mul(0x100000001b3);
            }
        }
    }
    h
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn naca_props() {
        let f = Foil::naca("2412").unwrap();
        let p = f.props();
        assert!((p.thickness - 0.12).abs() < 2e-3, "{p:?}");
        assert!((p.camber - 0.02).abs() < 1e-3, "{p:?}");
        assert!((p.x_camber - 0.4).abs() < 0.03, "{p:?}");
        let (u, l) = f.surface_y(0.3);
        assert!(u > 0.07 && l < -0.03, "{u} {l}");
        assert!((f.thickness_at(0.3) - 0.12).abs() < 2e-3, "t(0.3) = {}", f.thickness_at(0.3));
        // thickness_at is invariant under scaling and translation
        let mut scaled = f.clone();
        for i in 0..scaled.n() {
            scaled.x[i] = scaled.x[i] * 2.5 + 1.0;
            scaled.y[i] = scaled.y[i] * 2.5 - 0.5;
        }
        assert!((scaled.thickness_at(0.3) - f.thickness_at(0.3)).abs() < 1e-9);
        let q = scaled.props();
        assert!((q.x_thickness - p.x_thickness).abs() < 1e-6 && (q.x_camber - p.x_camber).abs() < 1e-6, "{q:?}");
    }

    #[test]
    fn coordinates_in_other_units_are_solved_at_unit_chord() {
        let f = Foil::naca("2412").unwrap();
        let st = crate::AnalysisSettings { viscous: false, ..Default::default() };
        let cl = |f: &Foil| crate::analysis::analyze_point(f, &st, 4.0, true, &foiley_core::Progress::none()).unwrap().unwrap().point;
        let want = cl(&f);
        for (scale, dx, dy) in [(100.0, 0.0, 0.0), (0.25, 0.0, 0.0), (2.0, 1.0, 0.5), (1.0, -0.5, 0.0)] {
            let mut g = f.clone();
            g.x.iter_mut().for_each(|x| *x = *x * scale + dx);
            g.y.iter_mut().for_each(|y| *y = *y * scale + dy);
            for g in [g.clone(), Foil::from_dat(&g.to_dat(), "x").unwrap()] {
                let p = cl(&g);
                assert!((p.cl - want.cl).abs() < 2e-3 && (p.cm - want.cm).abs() < 2e-3, "x{scale} {dx} {dy}: {p:?}");
                // the hinge is a chord fraction
                let (a, b) = (g.with_flap(0.75, 0.5, 10.0).unwrap(), f.with_flap(0.75, 0.5, 10.0).unwrap());
                assert!((a.y[0] - b.y[0]).abs() < 1e-3, "{} {}", a.y[0], b.y[0]);
            }
        }
        // unit foils are used as they are, deflected ones included
        assert!(f.to_unit_chord().is_none());
        for deg in [-60.0, -20.0, 20.0, 60.0] {
            assert!(f.with_flap(0.6, 0.5, deg).unwrap().to_unit_chord().is_none(), "{deg}");
        }
    }

    #[test]
    fn reads_the_mses_format() {
        let f = Foil::naca("2412").unwrap();
        let body = f.to_dat().split_once('\n').unwrap().1.to_string();
        let g = Foil::from_dat(&format!("NACA 2412\n -2.0 3.0 -2.5 3.5\n{body}  999.0 999.0\n 1.0 0.1\n 1.1 0.0\n"), "x").unwrap();
        assert_eq!((g.name.as_str(), g.n()), ("NACA 2412", f.n()));
        assert!((g.x[0] - f.x[0]).abs() < 1e-6);
    }

    #[test]
    fn batched_surface_samples_match_single_station_bits() {
        for code in ["2412", "0009"] {
            let f = Foil::naca(code).unwrap().normalized();
            let (xs, camber, thickness) = f.camber_thickness(120);
            assert_eq!(xs.len(), 121);
            for (i, &x) in xs.iter().enumerate() {
                let (u, l) = f.surface_y(x);
                assert_eq!(camber[i].to_bits(), (0.5 * (u + l)).to_bits());
                assert_eq!(thickness[i].to_bits(), (u - l).to_bits());
            }
        }
    }
    #[test]
    fn dat_roundtrip_and_ops() {
        let f = Foil::naca("0012").unwrap();
        let g = Foil::from_dat(&f.to_dat(), "x").unwrap();
        assert_eq!(g.n(), f.n());
        let t = f.scaled_tc(1.5, 1.0).unwrap();
        assert!((t.props().thickness - 0.18).abs() < 3e-3);
        let fl = f.with_flap(0.75, 0.5, 10.0).unwrap();
        // flap down -> TE moves down
        assert!(fl.y[0] < -0.03, "{}", fl.y[0]);
        let r = f.repaneled(&Paneling { panels: 120, ..Default::default() }).unwrap();
        assert_eq!(r.n(), 120);
        let m = Foil::interpolate(&f, &Foil::naca("4412").unwrap(), 0.5, "mix").unwrap();
        assert!((m.props().camber - 0.02).abs() < 2e-3);
    }
    #[test]
    fn numeric_titles_round_trip_and_huge_counts_do_not_panic() {
        let mut f = Foil::naca("2412").unwrap();
        for name in ["10 10", "1.5, 2", "\"quoted\"", "\"10 10\"", "NACA 2412", "\"My Foil\""] {
            f.name = name.into();
            let g = Foil::from_dat(&f.to_dat(), "x").unwrap();
            assert_eq!((g.name.as_str(), g.n()), (name, f.n()), "{name}");
        }
        // a title written quoted by another program keeps its quotes
        let txt = format!("\"My Foil\"\n{}", f.to_dat().split_once('\n').unwrap().1);
        assert_eq!(Foil::from_dat(&txt, "x").unwrap().name, "\"My Foil\"");
        // absurd coordinates are rejected, and props never panics on them
        let mut big = Foil::naca("0012").unwrap();
        big.y[3] = 1e300;
        assert!(big.validate().is_err());
        assert_eq!(big.props(), FoilProps::default());
        let txt = "9223372036854775808 9223372036854775808\n0 0\n0.5 0.1\n1 0\n0.5 -0.1\n0 0\n0.2 0.05\n0.4 0.06\n0.6 0.05\n0.8 0.03\n1 0.01\n";
        let _ = Foil::from_dat(txt, "x");
    }

    #[test]
    fn lednicer() {
        let txt = "TEST\n3. 3.\n\n0 0\n0.5 0.1\n1 0\n\n0 0\n0.5 -0.1\n1 0\n";
        let r = Foil::from_dat(txt, "x");
        // too few points -> error but parsed without panic
        assert!(r.is_err());
    }
}
