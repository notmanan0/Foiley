use foiley_core::{Spacing, Vec3, DEG};
use serde::{Deserialize, Serialize};

#[derive(Clone, Copy, Debug, PartialEq, Eq, Default, Serialize, Deserialize)]
pub enum WingKind {
    #[default]
    Main,
    Elevator,
    Fin,
    Other,
}

impl WingKind {
    pub fn label(self) -> &'static str {
        match self {
            WingKind::Main => "Main wing",
            WingKind::Elevator => "Elevator",
            WingKind::Fin => "Fin",
            WingKind::Other => "Other wing",
        }
    }
    pub const ALL: [WingKind; 4] = [WingKind::Main, WingKind::Elevator, WingKind::Fin, WingKind::Other];
}

/// One wing section.  The panel between section i and i+1 uses the
/// dihedral, panel counts and distributions of section i.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct WingSection {
    /// span position measured along the developed span (ignoring dihedral), m
    pub y: f64,
    pub chord: f64,
    /// leading-edge x offset relative to the wing position, m
    pub offset: f64,
    /// dihedral of the panel outboard of this section, degrees
    pub dihedral: f64,
    /// twist of this section about its quarter chord, degrees (+ = nose up)
    pub twist: f64,
    pub foil_left: String,
    pub foil_right: String,
    /// chordwise panels (outboard panel)
    pub nx: usize,
    /// spanwise panels (outboard panel)
    pub ny: usize,
    pub xdist: Spacing,
    pub ydist: Spacing,
}

impl WingSection {
    pub fn new(y: f64, chord: f64, offset: f64, foil: &str) -> Self {
        WingSection { y, chord, offset, dihedral: 0.0, twist: 0.0, foil_left: foil.into(), foil_right: foil.into(), nx: 13, ny: 11, xdist: Spacing::Cosine, ydist: Spacing::Uniform }
    }
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct PointMass {
    pub tag: String,
    pub mass: f64,
    pub position: Vec3,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Wing {
    pub name: String,
    pub kind: WingKind,
    pub sections: Vec<WingSection>,
    /// position of the root section's reference point in plane axes, m
    pub position: Vec3,
    /// rotation about x, degrees (90 makes a one-sided wing point up: a fin)
    pub rx: f64,
    /// tilt (incidence) about y, degrees (+ = nose up)
    pub ry: f64,
    /// yaw about z, degrees, applied after rx and ry (xflr5 and flow5 turn
    /// fins this way)
    #[serde(default, skip_serializing_if = "is_zero")]
    pub rz: f64,
    /// build both halves (mirror about the wing's xz plane)
    pub two_sided: bool,
    /// a one-sided wing is the left (-y) half, as in xflr5 and flow5, not the
    /// right one; rx = -90 then makes it point up
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub left_half: bool,
    /// left foils follow right foils
    pub symmetric: bool,
    /// close the root side with a panel patch (thick panel method)
    pub close_inner: bool,
    /// structural mass, kg (distributed over the wing volume)
    pub mass: f64,
    #[serde(default)]
    pub point_masses: Vec<PointMass>,
}

fn is_zero(x: &f64) -> bool {
    *x == 0.0
}

/// A section placed in space: quarter-chord point, chord vector (LE->TE,
/// length = chord), up vector (length = chord).
#[derive(Clone, Copy, Debug)]
pub struct SectionFrame {
    pub q4: Vec3,
    pub cx: Vec3,
    pub cu: Vec3,
    pub chord: f64,
}

impl SectionFrame {
    /// Point at chord fraction `xi` and height `eta` (fraction of chord).
    #[inline]
    pub fn point(&self, xi: f64, eta: f64) -> Vec3 {
        self.q4 + self.cx * (xi - 0.25) + self.cu * eta
    }
    pub fn le(&self) -> Vec3 {
        self.point(0.0, 0.0)
    }
    pub fn te(&self) -> Vec3 {
        self.point(1.0, 0.0)
    }
}

impl Wing {
    pub fn new(name: &str, kind: WingKind, sections: Vec<WingSection>) -> Self {
        Wing { name: name.into(), kind, sections, position: Vec3::ZERO, rx: 0.0, ry: 0.0, rz: 0.0, two_sided: true, left_half: false, symmetric: true, close_inner: false, mass: 0.0, point_masses: vec![] }
    }

    /// Basic validity checks with plain-language messages.
    // `!(x > 0.0)` deliberately also rejects NaN
    #[allow(clippy::neg_cmp_op_on_partial_ord)]
    pub fn validate(&self) -> Result<(), String> {
        let n = self.sections.len();
        if n < 2 {
            return Err(format!("wing '{}' needs at least 2 sections", self.name));
        }
        for (i, s) in self.sections.iter().enumerate() {
            if !(s.chord > 0.0) || !s.chord.is_finite() {
                return Err(format!("wing '{}' section {}: chord must be > 0", self.name, i + 1));
            }
            if s.nx == 0 || s.ny == 0 || s.nx > 200 || s.ny > 500 {
                return Err(format!("wing '{}' section {}: panel counts must be 1..200 (x) and 1..500 (y)", self.name, i + 1));
            }
            if i > 0 && s.y < self.sections[i - 1].y - 1e-12 {
                return Err(format!("wing '{}': section {} span position {} is less than the previous one", self.name, i + 1, s.y));
            }
        }
        if self.two_sided && self.sections[0].y < -1e-9 {
            return Err(format!("wing '{}' has both sides, so its first section cannot be at a negative span position ({}): the halves would overlap", self.name, self.sections[0].y));
        }
        if self.sections[n - 1].y - self.sections[0].y < 1e-6 {
            return Err(format!("wing '{}' has zero span", self.name));
        }
        Ok(())
    }

    /// Build only the left (-y) half, as flow5 and xflr5 build one-sided
    /// wings: from the left foils, with the tilt angle turning it about z.
    pub fn make_left_half(&mut self) {
        self.two_sided = false;
        self.left_half = true;
        self.rz = std::mem::take(&mut self.ry);
        self.symmetric = self.sections.iter().all(|s| s.foil_left == s.foil_right);
    }

    /// The halves that are built, `true` = left.
    pub fn sides(&self) -> &'static [bool] {
        match (self.two_sided, self.left_half) {
            (true, _) => &[true, false],
            (false, true) => &[true],
            (false, false) => &[false],
        }
    }

    /// Whether the left half is the mirror image of the right one about a
    /// plane of constant y: same foils, and no roll or yaw.
    pub fn halves_mirror(&self) -> bool {
        self.two_sided && self.rx.abs() < 1e-12 && self.rz.abs() < 1e-12 && (0..self.sections.len()).all(|i| self.foil(i, true) == self.foil(i, false))
    }

    /// Incidence of section `i` in the sense of AVL, degrees: how far its
    /// chord, given as `frame`, is turned nose up about its own span
    /// direction.  The tilt `ry` of a rolled or upswept surface counts
    /// only by its component along the span; a vertical fin has none.
    pub fn incidence(&self, i: usize, frame: &SectionFrame) -> f64 {
        let twist = self.sections[i].twist;
        if self.rz == 0.0 && (self.ry == 0.0 || (self.rx == 0.0 && self.sections.iter().all(|s| s.dihedral == 0.0))) {
            return twist + self.ry;
        }
        let up = Vec3::new(0.0, frame.cu.y, frame.cu.z).normalized();
        (-frame.cx.dot(up)).atan2(frame.cx.x) / DEG
    }

    pub fn foil(&self, i: usize, left: bool) -> &str {
        let s = &self.sections[i];
        if left && !self.symmetric {
            &s.foil_left
        } else {
            &s.foil_right
        }
    }

    /// Foil(s) at signed developed span position `span_pos`:
    /// `(inner_foil, outer_foil, t)` where `t` in `0..=1` is the linear
    /// interpolation fraction from `inner_foil` to `outer_foil`.
    pub fn foil_at(&self, span_pos: f64) -> Option<(&str, &str, f64)> {
        if self.sections.len() < 2 || !span_pos.is_finite() {
            return None;
        }
        let left = span_pos < 0.0;
        let ya = span_pos.abs();
        let s = &self.sections;
        let mut i = 0;
        while i + 2 < s.len() && s[i + 1].y < ya {
            i += 1;
        }
        let (a, b) = (&s[i], &s[i + 1]);
        let t = if (b.y - a.y).abs() > 1e-12 { ((ya - a.y) / (b.y - a.y)).clamp(0.0, 1.0) } else { 0.0 };
        Some((self.foil(i, left), self.foil(i + 1, left), t))
    }

    /// Dominant airfoil name at signed developed span position `span_pos`.
    pub fn dominant_foil_at(&self, span_pos: f64) -> Option<&str> {
        let (a, b, t) = self.foil_at(span_pos)?;
        Some(if t < 0.5 { a } else { b })
    }

    /// Junction "up" directions (bisectors of adjacent panel normals).
    fn junction_ups(&self) -> Vec<Vec3> {
        let n = self.sections.len();
        let pn: Vec<Vec3> = (0..n - 1)
            .map(|i| {
                let d = self.sections[i].dihedral * DEG;
                Vec3::new(0.0, -d.sin(), d.cos())
            })
            .collect();
        let mut ups = Vec::with_capacity(n);
        for i in 0..n {
            let u = if i == 0 {
                if self.two_sided && self.sections[0].y.abs() < 1e-9 {
                    Vec3::Z
                } else {
                    pn[0]
                }
            } else if i == n - 1 {
                pn[n - 2]
            } else {
                (pn[i - 1] + pn[i]).normalized()
            };
            ups.push(u);
        }
        ups
    }

    /// Section frames of the right half in wing-local axes (before rx/ry/position).
    pub fn local_frames(&self) -> Vec<SectionFrame> {
        let n = self.sections.len();
        let ups = self.junction_ups();
        let mut le = Vec3::new(self.sections[0].offset, self.sections[0].y, 0.0);
        let mut out = Vec::with_capacity(n);
        for (i, s) in self.sections.iter().enumerate() {
            if i > 0 {
                let p = &self.sections[i - 1];
                let d = p.dihedral * DEG;
                let l = s.y - p.y;
                le = Vec3::new(s.offset, le.y + l * d.cos(), le.z + l * d.sin());
            }
            let u = ups[i];
            let span_axis = u.cross(Vec3::X).normalized();
            let tw = s.twist * DEG;
            let x = Vec3::X.rot_axis(span_axis, tw);
            let up = u.rot_axis(span_axis, tw);
            let q4 = le + Vec3::X * (0.25 * s.chord);
            out.push(SectionFrame { q4, cx: x * s.chord, cu: up * s.chord, chord: s.chord });
        }
        out
    }

    /// Wing-local -> plane axes.
    #[inline]
    pub fn to_plane(&self, p: Vec3) -> Vec3 {
        self.position + p.rot_x(self.rx * DEG).rot_y(self.ry * DEG).rot_z(self.rz * DEG)
    }
    #[inline]
    pub fn dir_to_plane(&self, d: Vec3) -> Vec3 {
        d.rot_x(self.rx * DEG).rot_y(self.ry * DEG).rot_z(self.rz * DEG)
    }

    /// Section frames in plane axes, for one side (`left` mirrors y).
    pub fn frames(&self, left: bool) -> Vec<SectionFrame> {
        self.local_frames()
            .into_iter()
            .map(|f| {
                let m = |v: Vec3| if left { Vec3::new(v.x, -v.y, v.z) } else { v };
                SectionFrame { q4: self.to_plane(m(f.q4)), cx: self.dir_to_plane(m(f.cx)), cu: self.dir_to_plane(m(f.cu)), chord: f.chord }
            })
            .collect()
    }

    /// Half-wing planform quantities: (area, projected area, projected span, integral of c^2).
    fn half_sums(&self) -> (f64, f64, f64, f64) {
        let (mut s, mut sp, mut bp, mut c2) = (0.0, 0.0, 0.0, 0.0);
        for w in self.sections.windows(2) {
            let l = w[1].y - w[0].y;
            let d = w[0].dihedral * DEG;
            let a = l * 0.5 * (w[0].chord + w[1].chord);
            s += a;
            sp += a * d.cos();
            bp += l * d.cos();
            let (c1, c2v) = (w[0].chord, w[1].chord);
            c2 += l * (c1 * c1 + c1 * c2v + c2v * c2v) / 3.0;
        }
        (s, sp, bp, c2)
    }

    pub fn planform_area(&self) -> f64 {
        let k = if self.two_sided { 2.0 } else { 1.0 };
        k * self.half_sums().0
    }
    pub fn projected_area(&self) -> f64 {
        let k = if self.two_sided { 2.0 } else { 1.0 };
        k * self.half_sums().1
    }
    pub fn planform_span(&self) -> f64 {
        let tip = self.sections.last().map(|s| s.y).unwrap_or(0.0);
        if self.two_sided {
            2.0 * tip
        } else {
            tip - self.sections[0].y
        }
    }
    pub fn projected_span(&self) -> f64 {
        let (_, _, bp, _) = self.half_sums();
        let root = if self.two_sided { self.sections[0].y } else { 0.0 };
        if self.two_sided {
            2.0 * (bp + root)
        } else {
            bp
        }
    }
    /// Mean aerodynamic chord.
    pub fn mac(&self) -> f64 {
        let (s, _, _, c2) = self.half_sums();
        if s > 0.0 {
            c2 / s
        } else {
            0.0
        }
    }
    pub fn aspect_ratio(&self) -> f64 {
        let a = self.planform_area();
        if a > 0.0 {
            self.planform_span().powi(2) / a
        } else {
            0.0
        }
    }
    pub fn taper(&self) -> f64 {
        let r = self.sections.first().map(|s| s.chord).unwrap_or(0.0);
        let t = self.sections.last().map(|s| s.chord).unwrap_or(0.0);
        if r > 1e-9 {
            t / r
        } else {
            0.0
        }
    }
    /// Average quarter-chord sweep, degrees.
    pub fn sweep(&self) -> f64 {
        let (r, t) = (&self.sections[0], self.sections.last().unwrap());
        let dx = (t.offset + 0.25 * t.chord) - (r.offset + 0.25 * r.chord);
        let dy = t.y - r.y;
        dx.atan2(dy) / DEG
    }
    /// Spanwise y position (wing-local, developed) of the MAC, and its LE x.
    pub fn mac_position(&self) -> (f64, f64) {
        let (s, ..) = self.half_sums();
        let mut y_int = 0.0;
        let mut x_int = 0.0;
        for w in self.sections.windows(2) {
            // integrate c*y and c*x_le over the panel with 20-point midpoint rule
            let n = 20;
            for k in 0..n {
                let t = (k as f64 + 0.5) / n as f64;
                let y = w[0].y + t * (w[1].y - w[0].y);
                let c = w[0].chord + t * (w[1].chord - w[0].chord);
                let x = w[0].offset + t * (w[1].offset - w[0].offset);
                let dy = (w[1].y - w[0].y) / n as f64;
                y_int += c * y * dy;
                x_int += c * x * dy;
            }
        }
        if s > 0.0 {
            (y_int / s, x_int / s)
        } else {
            (0.0, 0.0)
        }
    }

    /// Insert a section halfway between section `i` and `i+1`.
    pub fn split_section(&mut self, i: usize) {
        if i + 1 >= self.sections.len() {
            return;
        }
        let (a, b) = (&self.sections[i], &self.sections[i + 1]);
        let mut s = a.clone();
        s.y = 0.5 * (a.y + b.y);
        s.chord = 0.5 * (a.chord + b.chord);
        s.offset = 0.5 * (a.offset + b.offset);
        s.twist = 0.5 * (a.twist + b.twist);
        s.ny = (a.ny / 2).max(1);
        self.sections[i].ny = (a.ny - s.ny).max(1);
        self.sections.insert(i + 1, s);
    }

    /// Default main wing (flow5 default dimensions).
    pub fn default_main(foil: &str) -> Wing {
        let mut a = WingSection::new(0.0, 0.30, 0.0, foil);
        a.nx = 13;
        a.ny = 19;
        a.ydist = Spacing::Sine;
        let mut b = WingSection::new(1.5, 0.19, 0.085, foil);
        b.nx = 13;
        b.ny = 19;
        let mut w = Wing::new("Main wing", WingKind::Main, vec![a, b]);
        w.position = Vec3::new(0.0, 0.0, 0.0);
        w.mass = 0.8;
        w
    }
    pub fn default_elevator(foil: &str) -> Wing {
        let mut a = WingSection::new(0.0, 0.20, 0.0, foil);
        a.nx = 7;
        a.ny = 7;
        let mut b = WingSection::new(0.32, 0.11, 0.05, foil);
        b.nx = 7;
        b.ny = 7;
        let mut w = Wing::new("Elevator", WingKind::Elevator, vec![a, b]);
        w.position = Vec3::new(0.95, 0.0, 0.025);
        w.ry = -1.5;
        w.mass = 0.1;
        w
    }
    pub fn default_fin(foil: &str) -> Wing {
        let mut a = WingSection::new(0.0, 0.20, 0.0, foil);
        a.nx = 7;
        a.ny = 6;
        let mut b = WingSection::new(0.29, 0.12, 0.08, foil);
        b.nx = 7;
        b.ny = 6;
        let mut w = Wing::new("Fin", WingKind::Fin, vec![a, b]);
        w.position = Vec3::new(0.95, 0.0, 0.05);
        w.rx = 90.0;
        w.two_sided = false;
        w.close_inner = true;
        w.mass = 0.05;
        w
    }
}

