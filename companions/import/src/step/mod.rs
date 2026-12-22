//! Pure-Rust STEP B-rep import:
//!
//! * [`parse`]: the STEP physical file (entities, units, placements);
//! * [`surfaces`]: curves and surfaces (analytic, revolution, extrusion,
//!   B-spline) with evaluation and point inversion;
//! * [`assembly`]: where each part of an assembly goes;
//! * [`build`]: curves, surfaces and topology built from the entities;
//! * [`trim`]: edge sampling and the trimmed parameter-space domain of each
//!   face, with seam handling;
//! * [`tessellate`]: watertight triangulation of the trimmed faces.

pub mod assembly;
pub mod build;
pub mod parse;
pub mod surfaces;
pub mod tessellate;
pub mod trim;

pub use foiley_aero3d::cad::{basis_span, bspline_basis, ders_basis, orient_indexed, NurbsSurface, Tri, MAX_DEGREE};
pub use surfaces::{Curve, Frame, Surface};
pub use tessellate::{import_step, CadMesh, FaceMesh, StepImport};
pub use trim::{Domain, Model, ParamLoop, StepOptions};

use foiley_core::Vec3;

/// A (rational) B-spline curve.
#[derive(Clone, Debug)]
pub struct NurbsCurve {
    pub p: usize,
    pub knots: Vec<f64>,
    pub ctrl: Vec<Vec3>,
    pub w: Vec<f64>,
}

impl NurbsCurve {
    pub fn domain(&self) -> (f64, f64) {
        (self.knots[self.p], self.knots[self.ctrl.len()])
    }
    /// Number of non-empty knot spans.
    pub fn spans(&self) -> usize {
        let n = self.ctrl.len();
        (self.p..n).filter(|&i| self.knots[i + 1] > self.knots[i]).count().max(1)
    }
    /// (C, dC/dt)
    pub fn eval_deriv(&self, t: f64) -> (Vec3, Vec3) {
        let Some((i, nb, db)) = ders_basis(&self.knots, self.p, t) else { return (self.ctrl[0], Vec3::ZERO) };
        let (mut a, mut ad, mut w, mut wd) = (Vec3::ZERO, Vec3::ZERO, 0.0, 0.0);
        for k in 0..=self.p {
            let j = i - self.p + k;
            let (b, bd) = (nb[k] * self.w[j], db[k] * self.w[j]);
            a += self.ctrl[j] * b;
            ad += self.ctrl[j] * bd;
            w += b;
            wd += bd;
        }
        if w.abs() < 1e-300 {
            return (a, ad);
        }
        let c = a / w;
        (c, (ad - c * wd) / w)
    }
    pub fn eval(&self, t: f64) -> Vec3 {
        self.eval_deriv(t).0
    }
}

/// Read a STEP file as triangles (metres): trimmed, watertight
/// tessellation of its faces (see [`tessellate`]).  `density` refines the
/// tolerances (1 = 0.2 % chordal deviation and 30 % longest side, relative
/// to the model size; each step divides the chordal tolerance by density^2
/// and the side by density).  Returns (triangles, notes).
pub fn read_step(text: &str, density: usize) -> Result<(Vec<Tri>, Vec<String>), String> {
    let d = density.max(1) as f64;
    let opts = StepOptions { rel_chord_tol: 2e-3 / (d * d), rel_max_edge: 0.3 / d, ..Default::default() };
    let r = tessellate::import_step(text, &opts, &foiley_core::Progress::none())?;
    Ok((r.mesh.to_tris(), r.notes))
}

/// STEP surfaces tessellated to roughly `target` triangles in total.
pub fn read_step_target(text: &str, target: usize) -> Result<(Vec<Tri>, Vec<String>), String> {
    read_step_target_with(text, target, None, &foiley_core::Progress::none())
}

/// [`read_step_target`] with progress and cancellation: tolerances are
/// scaled from the default until the triangle count is near the target.
/// `unit` (metres per file unit) replaces the length unit the file declares.
pub fn read_step_target_with(text: &str, target: usize, unit: Option<f64>, p: &foiley_core::Progress) -> Result<(Vec<Tri>, Vec<String>), String> {
    let mut file = parse::StepFile::parse(text)?;
    let mut unit_note = None;
    if let Some(u) = unit {
        if !(u.is_finite() && u > 0.0) {
            return Err(format!("bad length unit {u}"));
        }
        let declared = file.length_scale;
        if file.has_length_unit && (u - declared).abs() > 1e-9 * declared {
            unit_note = Some(format!("the file says its unit is {declared} m; read as {u} m instead, as asked"));
        }
        file.override_length_unit(u);
    } else if !file.has_length_unit {
        unit_note = Some("the file does not say its length unit; taken as metres".to_string());
    }
    let target = target.max(8) as f64;
    let mut opts = StepOptions::default();
    let mut best: Option<(f64, CadMesh, Vec<String>)> = None;
    for pass in 0..4 {
        p.check().map_err(|e| e.to_string())?;
        let model = Model::from_file(&file, &opts)?;
        let (mesh, notes) = tessellate::tessellate(&model, false, &p.sub(0.0, 0.25))?;
        let n = mesh.triangles.len() as f64;
        let miss = (n / target).ln().abs();
        if best.as_ref().map(|b| miss < b.0).unwrap_or(true) {
            best = Some((miss, mesh, notes));
        }
        if miss < 0.2 || pass == 3 {
            break;
        }
        // spacing ~ max_edge ~ sqrt(chord): triangle count ~ 1 / max_edge^2
        let k = (n / target).sqrt().clamp(0.2, 5.0);
        opts.rel_max_edge = (opts.rel_max_edge * k).clamp(1e-4, 1.0);
        opts.rel_chord_tol = (opts.rel_chord_tol * k * k).clamp(1e-7, 0.05);
    }
    let (_, mesh, mut notes) = best.unwrap();
    notes.extend(unit_note);
    Ok((mesh.to_tris(), notes))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn step_spline_surface() {
        let s = "ISO-10303-21;\nDATA;\n#1=CARTESIAN_POINT('',(0.,0.,0.));#2=CARTESIAN_POINT('',(0.,1.,0.));#3=CARTESIAN_POINT('',(1.,0.,0.));#4=CARTESIAN_POINT('',(1.,1.,1.));\n#5=B_SPLINE_SURFACE_WITH_KNOTS('',1,1,((#1,#2),(#3,#4)),.UNSPECIFIED.,.F.,.F.,.F.,(2,2),(2,2),(0.,1.),(0.,1.),.UNSPECIFIED.);\nENDSEC;\nEND-ISO-10303-21;\n";
        let (t, _) = read_step(s, 4).unwrap();
        // adaptive since F022c (was a 4 x 4 grid, 32 triangles)
        assert!(t.len() >= 32, "{}", t.len());
        let area: f64 = t.iter().map(|t| 0.5 * (t[1] - t[0]).cross(t[2] - t[0]).norm()).sum();
        // hyperbolic paraboloid z = u v over the unit square
        assert!((area - 1.2807).abs() < 2e-3, "{area}");
        let (lo, hi) = foiley_aero3d::cad::bbox(&t);
        assert!((hi.z - 1.0).abs() < 1e-12 && lo.z.abs() < 1e-12);
    }
}
