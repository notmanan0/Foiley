use super::results::{PlaneOpp, PointDiagnostics, RawLoads, StripResult};
use super::runner::envelope_warning;
use super::types::{Method, PlanePolarDef, RefDims};
use crate::foildb::{Envelope, FamilyId, FoilDb};
use crate::geom::{Inertia, Plane};
use crate::linear_panel::LinearPanelSystem;
use crate::mesh::{Mesh, MeshOptions, Strip};
use crate::section_cm::{about_quarter_chord, PotentialCm};
use crate::stability::StabilityModel;
use crate::vlm::VlmSystem;
use crate::PlaneError;
use foiley_core::linalg::SolveReport;
use foiley_core::{Progress, Vec3, DEG};
use std::collections::HashMap;

/// Air-relative velocity direction for alpha, beta (degrees);
/// beta > 0 = wind from the right (AVL / flow5 convention).
pub fn wind_dir(alpha: f64, beta: f64) -> Vec3 {
    let (a, b) = (alpha * DEG, -beta * DEG);
    Vec3::new(a.cos() * b.cos(), b.sin(), a.sin() * b.cos())
}
pub fn wind_normal(alpha: f64) -> Vec3 {
    let a = alpha * DEG;
    Vec3::new(-a.sin(), 0.0, a.cos())
}
pub fn wind_side(alpha: f64, beta: f64) -> Vec3 {
    let (a, b) = (alpha * DEG, -beta * DEG);
    Vec3::new(-a.cos() * b.sin(), b.cos(), -a.sin() * b.sin())
}

/// A factored potential-flow system.
pub enum System<'a> {
    Vlm(VlmSystem<'a>),
    PanelP1(LinearPanelSystem<'a>),
}

impl<'a> System<'a> {
    pub fn loads(&self, vinf: Vec3, omega: Vec3) -> RawLoads {
        match self {
            System::Vlm(s) => s.loads_at(vinf, omega),
            System::PanelP1(s) => s.loads(vinf, omega),
        }
    }
    pub fn mesh(&self) -> &Mesh {
        match self {
            System::Vlm(s) => s.lat.mesh,
            System::PanelP1(s) => s.mesh,
        }
    }
    /// Linear-solve diagnostics of the factored system.
    pub fn report(&self) -> &SolveReport {
        match self {
            System::Vlm(s) => &s.report,
            System::PanelP1(s) => &s.report,
        }
    }
    /// The six unit solutions (u, v, w, p, q, r).
    pub fn unit(&self) -> &[Vec<f64>; 6] {
        match self {
            System::Vlm(s) => &s.unit,
            System::PanelP1(s) => &s.unit_mu,
        }
    }
    /// Diagnostics of a point solved with `vinf`, `omega` (`relaxed`: the
    /// circulation came from a relaxed-wake re-solve, not the unit solutions).
    pub fn point_diagnostics(&self, raw: &RawLoads, vinf: Vec3, omega: Vec3, s_ref: f64, relaxed: bool) -> PointDiagnostics {
        let rep = self.report();
        let c = [vinf.x, vinf.y, vinf.z, omega.x, omega.y, omega.z];
        let x_inf = (0..self.unit()[0].len()).map(|i| c.iter().zip(self.unit()).map(|(c, u)| c * u[i]).sum::<f64>().abs()).fold(0.0, f64::max);
        let qs = 0.5 * vinf.norm2() * s_ref;
        let a = vinf.normalized();
        let alpha = a.z.atan2(a.x) / DEG;
        let (wd, wn) = (a, wind_normal(alpha));
        let dp = raw.pressure_force - raw.wake_force;
        PointDiagnostics {
            diag_ratio: rep.diag_ratio,
            cond1_estimate: rep.cond1_estimate,
            backward_error: if relaxed { None } else { rep.backward_error(&c, x_inf) },
            residual_inf: if relaxed { None } else { rep.residual_inf(&c) },
            rows_checked: rep.residuals.rows.len(),
            unknowns: rep.n,
            refined: rep.refined.iter().any(|r| *r),
            cd_near_minus_trefftz: (raw.near_force - raw.induced_force).dot(wd) / qs,
            cl_pressure_minus_wake: dp.dot(wn) / qs,
            wake: None,
        }
    }
    pub fn cog(&self) -> Vec3 {
        match self {
            System::Vlm(s) => s.cog,
            System::PanelP1(s) => s.cog,
        }
    }
}

/// Everything needed to reduce loads to an operating point.
#[derive(Clone)]
pub struct Ctx<'a> {
    pub plane: &'a Plane,
    pub db: &'a FoilDb,
    pub def: &'a PlanePolarDef,
    pub s_ref: f64,
    pub b_ref: f64,
    pub c_ref: f64,
    pub inertia: Inertia,
    /// polar family of every wing section's foil: `[wing][section][left]`
    /// (resolved once, so the per-strip lookup is two array indexes)
    pub section_family: Vec<Vec<[Option<FamilyId>; 2]>>,
    /// the same per foil name (setup code only)
    pub foil_family: Vec<(String, Option<FamilyId>)>,
    /// per resolved family (indexed by `FamilyId`): it and the families that
    /// differ from it only in flap angle, sorted by angle
    pub flap_sets: Vec<Vec<(f64, FamilyId)>>,
    /// potential-flow Cm of the resolved families' sections (by `FamilyId`),
    /// which the potential loads already hold; empty unless the section Cm
    /// enters the loads
    potential_cm: Vec<PotentialCm>,
    /// precomputed fuselage drag geometry `(length, form_factor, wetted_area)`
    /// so `reduce_full` never re-tessellates NURBS/STL bodies per operating point
    pub fuse_drag_geom: Vec<(f64, f64, f64)>,
}

/// Section data a strip's viscous interpolation produced.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct StripViscous {
    pub cd: f64,
    pub xtr_top: f64,
    pub xtr_bot: f64,
    /// section Cm about the quarter chord
    pub cm: f64,
    /// part of `cm` that the potential loads do not hold (`FullLoad` only)
    pub cm_viscous: f64,
    pub envelope: Envelope,
    /// deflected strip without a family at its flap angle (see `StripResult`)
    pub flap_clamped: bool,
}

impl<'a> Ctx<'a> {
    pub fn new(plane: &'a Plane, db: &'a FoilDb, def: &'a PlanePolarDef) -> Result<Ctx<'a>, PlaneError> {
        let (s, b, c) = match def.reference {
            RefDims::Projected => plane.reference(true),
            RefDims::Planform => plane.reference(false),
            RefDims::Custom { area, span, chord } => (area, span, chord),
        };
        if !(s > 0.0 && b > 0.0 && c > 0.0) {
            return Err(PlaneError::Input(format!("reference dimensions must be positive (area {s}, span {b}, chord {c})")));
        }
        let inertia = def.inertia.unwrap_or_else(|| plane.inertia(db));
        // the 2D polar family of every foil, once; ambiguity is an error
        let uses_polars = def.viscous;
        let mut foil_family: Vec<(String, Option<FamilyId>)> = Vec::new();
        let mut errors: Vec<String> = Vec::new();
        for f in plane.foil_names() {
            let id = if uses_polars {
                db.resolve(&f, &def.family).unwrap_or_else(|e| {
                    errors.push(e);
                    None
                })
            } else {
                None
            };
            foil_family.push((f, id));
        }
        if !errors.is_empty() {
            return Err(PlaneError::Input(errors.join("\n")));
        }
        let fam = |name: &str| foil_family.iter().find(|(n, _)| n == name).and_then(|(_, id)| *id);
        let section_family = plane.wings.iter().map(|w| (0..w.sections.len()).map(|i| [fam(w.foil(i, false)), fam(w.foil(i, true))]).collect()).collect();
        let mut flap_sets = vec![Vec::new(); db.families().len()];
        for id in foil_family.iter().filter_map(|f| f.1) {
            flap_sets[id.0 as usize] = db.flap_families(id);
        }
        let mut potential_cm = Vec::new();
        if uses_polars && def.stability_model == StabilityModel::FullLoad {
            potential_cm.resize(db.families().len(), PotentialCm::default());
            for id in foil_family.iter().filter_map(|f| f.1).flat_map(|id| flap_sets[id.0 as usize].iter().map(|f| f.1)) {
                potential_cm[id.0 as usize] = PotentialCm::of(db, id, def.method.is_panel());
            }
        }
        let fuse_drag_geom = if def.fuse_drag {
            plane
                .fuses
                .iter()
                .map(|f| {
                    let len = f.length();
                    let d = f.fineness_inverse();
                    let ff = 1.0 + 1.5 * d.powf(1.5) + 50.0 * d.powi(3);
                    (len, ff, f.wetted_area())
                })
                .collect()
        } else {
            Vec::new()
        };
        Ok(Ctx { plane, db, def, s_ref: s, b_ref: b, c_ref: c, inertia, section_family, foil_family, flap_sets, potential_cm, fuse_drag_geom })
    }

    /// The resolved polar family of a foil (setup code; not for hot loops).
    pub fn family_of(&self, foil: &str) -> Option<FamilyId> {
        self.foil_family.iter().find(|(n, _)| n == foil).and_then(|(_, id)| *id)
    }

    /// Polar families of a strip's two end foils (no string lookups).
    pub fn strip_families(&self, s: &Strip) -> (Option<FamilyId>, Option<FamilyId>) {
        let at = |i: usize| self.section_family.get(s.wing).and_then(|w| w.get(i)).and_then(|f| f[s.left as usize]);
        (at(s.surf), at(s.surf + 1))
    }

    /// Section data of one foil at a flap angle: linear between the two
    /// nearest families of its flap set, then in Re.  The flag is set when
    /// the angle lies outside the deflected families (none, or beyond them).
    /// Its Cm is about the quarter chord; the last value is the part of it
    /// that the potential loads do not hold, taken at the family's own flap
    /// angle so that it stays continuous past the deflected families.
    fn section_at(&self, base: FamilyId, flap: f64, re: f64, cl: f64, alpha_eff: f64) -> Option<(foiley_foil2d::FoilPoint, Envelope, bool, f64)> {
        let get = |f: FamilyId| {
            let (mut p, e) = if self.def.viscous_from_cl { self.db.at_re_cl(f, re, cl) } else { self.db.at_re_alpha(f, re, alpha_eff) }?;
            p.cm = about_quarter_chord(&p, &self.db.family(f).key);
            let viscous = self.potential_cm.get(f.0 as usize).map_or(0.0, |c| p.cm - c.at(p.cl));
            Some((p, e, viscous))
        };
        if flap.abs() <= 1e-9 {
            let (p, e, v) = get(base)?;
            return Some((p, e, false, v));
        }
        let set = self.flap_sets.get(base.0 as usize).map(|v| v.as_slice()).unwrap_or(&[]);
        if set.len() < 2 {
            let (p, e, v) = get(base)?;
            return Some((p, e, true, v));
        }
        let (first, last) = (set[0], set[set.len() - 1]);
        if flap <= first.0 {
            let (p, e, v) = get(first.1)?;
            return Some((p, e, flap < first.0 - 1e-6, v));
        }
        if flap >= last.0 {
            let (p, e, v) = get(last.1)?;
            return Some((p, e, flap > last.0 + 1e-6, v));
        }
        let j = set.partition_point(|x| x.0 < flap);
        let (lo, hi) = (set[j - 1], set[j]);
        let (pa, ea, va) = get(lo.1)?;
        let (pb, eb, vb) = get(hi.1)?;
        let t = (flap - lo.0) / (hi.0 - lo.0);
        Some((foiley_foil2d::polar::lerp_point(&pa, &pb, t), ea.combine(eb), false, va + t * (vb - va)))
    }

    /// Viscous drag, transition and section Cm for a strip: interpolated
    /// between the strip's two end foils (each at the strip's flap angle).
    /// Returns None if no polar exists.
    pub fn strip_viscous(&self, s: &Strip, re: f64, cl: f64, alpha_eff: f64) -> Option<StripViscous> {
        let (fa, fb) = self.strip_families(s);
        let (fa, fb) = (fa?, fb?);
        let (pa, oa, ca, va) = self.section_at(fa, s.flap_deg, re, cl, alpha_eff)?;
        let (pb, ob, cb, vb) = if fb == fa { (pa, oa, ca, va) } else { self.section_at(fb, s.flap_deg, re, cl, alpha_eff)? };
        let tau = s.tau;
        let l = |x: f64, y: f64| x + tau * (y - x);
        Some(StripViscous { cd: l(pa.cd, pb.cd), xtr_top: l(pa.xtr_top, pb.xtr_top), xtr_bot: l(pa.xtr_bot, pb.xtr_bot), cm: l(pa.cm, pb.cm), cm_viscous: l(va, vb), envelope: oa.combine(ob), flap_clamped: ca || cb })
    }

    /// Reduce raw loads to an operating point.  `omega` (body rates, rad/s)
    /// makes every strip use its local air velocity V - omega x (c4 - cog)
    /// for Re, drag direction and dynamic pressure.
    #[allow(clippy::too_many_arguments)]
    pub fn reduce(&self, mesh: &Mesh, raw: &RawLoads, cog: Vec3, alpha: f64, beta: f64, v: f64, mass: f64, omega: Option<Vec3>) -> PlaneOpp {
        self.reduce_full(mesh, raw, cog, alpha, beta, v, mass, omega).0
    }

    /// [`Ctx::reduce`], also returning the total force and moment (about
    /// `cog`, N and N.m, body axes).  With `StabilityModel::FullLoad` the
    /// moment (and Cm) include what the boundary layer changes in the
    /// sections' Cm; the potential loads hold the rest.
    #[allow(clippy::too_many_arguments)]
    pub fn reduce_full(&self, mesh: &Mesh, raw: &RawLoads, cog: Vec3, alpha: f64, beta: f64, v: f64, mass: f64, omega: Option<Vec3>) -> (PlaneOpp, Vec3, Vec3) {
        let rho = self.def.fluid.rho;
        let section_cm = self.def.stability_model == StabilityModel::FullLoad;
        let nu = self.def.fluid.nu();
        let q = 0.5 * rho * v * v;
        let (wd, wn, ws) = (wind_dir(alpha, beta), wind_normal(alpha), wind_side(alpha, beta));
        let qs = q * self.s_ref;
        let mut warnings = Vec::new();
        let mach = self.def.fluid.mach(v);
        if mach > crate::MACH_LIMIT {
            warnings.push(format!("Mach {mach:.2} is beyond the compressibility correction: computed at Mach {}", crate::MACH_LIMIT));
        }
        let mut strips = Vec::with_capacity(mesh.strips.len());
        let mut f_visc = Vec3::ZERO;
        let mut m_visc = Vec3::ZERO;
        let mut missing_polars: Vec<String> = Vec::new();
        let mut n_env = [0usize; 5];
        let mut m_sec = Vec3::ZERO;
        let mut n_flap = 0usize;
        for (i, s) in mesh.strips.iter().enumerate() {
            // local air velocity of the strip (the freestream without rotation)
            let (v, wd, q) = match omega {
                Some(w) => {
                    let vloc = wd * v - w.cross(s.c4 - cog);
                    let vl = vloc.norm().max(1e-30);
                    (vl, vloc / vl, 0.5 * rho * vl * vl)
                }
                None => (v, wd, q),
            };
            let f = raw.strip_force[i] * rho;
            let area = s.area.max(1e-30);
            let cl = f.dot(s.normal) / (q * area);
            let wi = raw.strip_wi.get(i).cloned().unwrap_or_default();
            let ai = (wi.dot(s.normal)).atan2(v) / DEG;
            let gamma = raw.strip_gamma.get(i).cloned().unwrap_or(0.0);
            let fi = wi.cross(s.te_b - s.te_a) * (gamma * rho);
            let cdi = fi.dot(wd) / (q * area);
            let re = v * s.chord / nu;
            // angle of the local wind to the section's chord plane (twist,
            // dihedral, sideslip and rotation included) plus the induced one
            let alpha_eff = wd.dot(s.chord_normal).clamp(-1.0, 1.0).asin() / DEG + ai;
            let mut sr = StripResult {
                wing: s.wing,
                span_pos: s.span_pos,
                chord: s.chord,
                cl,
                cdi,
                ai,
                re,
                xtr_top: 1.0,
                xtr_bot: 1.0,
                gamma: gamma * v.signum(),
                lift_per_span: f.dot(wn) / s.width.max(1e-30),
                twist: s.twist,
                alpha_eff,
                ..Default::default()
            };
            if self.def.viscous {
                match self.strip_viscous(s, re, cl, alpha_eff) {
                    Some(StripViscous { cd, xtr_top: xt, xtr_bot: xb, cm, cm_viscous, envelope: env, flap_clamped }) => {
                        sr.cdv = cd;
                        sr.xtr_top = xt;
                        sr.xtr_bot = xb;
                        sr.cm_c4 = cm;
                        sr.flap_clamped = flap_clamped;
                        n_flap += flap_clamped as usize;
                        sr.out_of_polar = env.is_clamped();
                        sr.envelope = env as u8;
                        n_env[env as usize] += 1;
                        let dfv = wd * (q * area * cd);
                        f_visc += dfv;
                        m_visc += (s.c4 - cog).cross(dfv);
                        if section_cm {
                            // nose-up couple about n x chord
                            let chord_dir = ((s.te_a + s.te_b) * 0.5 - s.le).normalized();
                            m_sec += s.normal.cross(chord_dir) * (q * area * s.chord * cm_viscous);
                        }
                    }
                    None => {
                        sr.envelope = Envelope::Missing as u8;
                        n_env[Envelope::Missing as usize] += 1;
                        for f in [&s.foil_a, &s.foil_b] {
                            if !missing_polars.contains(f) {
                                missing_polars.push(f.clone());
                            }
                        }
                    }
                }
            }
            strips.push(sr);
        }
        if !missing_polars.is_empty() {
            warnings.push(format!("no 2D polars for foil(s) {}: viscous drag not counted for those strips", missing_polars.join(", ")));
        }
        if let Some(w) = envelope_warning(&n_env, "strip") {
            warnings.push(w);
        }
        if n_flap > 0 {
            warnings.push(format!("{n_flap} deflected strip(s) have no 2D polar family at their flap angle: section data from the nearest angle (add deflected polars)"));
        }
        // bending moments (per wing, from the tip inwards, about the strip centre)
        for w in &mesh.wings {
            let r = w.strips.clone();
            let idx: Vec<usize> = r.collect();
            for &i in &idx {
                let si = &mesh.strips[i];
                let side_left = si.left;
                let mut bm = 0.0;
                for &j in &idx[..] {
                    let sj = &mesh.strips[j];
                    let outboard = if side_left { j <= i } else { j >= i };
                    if sj.left == side_left && outboard && j != i {
                        let arm = (sj.c4 - si.c4).dot(Vec3::Y).abs().max((sj.c4 - si.c4).dot(Vec3::Z).abs());
                        bm += strips[j].lift_per_span * sj.width * arm;
                    }
                }
                strips[i].bending = bm;
            }
        }
        // extra drags
        let mut d_extra = 0.0;
        for e in &self.def.extra_drag {
            d_extra += q * e.area * e.cd;
        }
        if self.def.fuse_drag {
            for &(len, ff, wet) in &self.fuse_drag_geom {
                let re = v * len / nu;
                if re > 1e3 {
                    let cf = 0.455 / re.log10().powf(2.58);
                    d_extra += q * cf * ff * wet;
                }
            }
        }
        let f_inv = raw.force * rho;
        let f_ind = raw.induced_force * rho;
        let f_tot = f_inv + f_ind + f_visc + wd * d_extra;
        let m_tot = raw.moment * rho + m_visc + m_sec;
        let lift = f_tot.dot(wn);
        let cl = lift / qs;
        let cdi = f_ind.dot(wd) / qs;
        let cdv = (f_visc.dot(wd) + d_extra) / qs;
        let cd = cdi + cdv;
        let cm = m_tot.dot(ws) / (qs * self.c_ref);
        let cr = m_tot.dot(wd) / (qs * self.b_ref);
        let cn = m_tot.dot(wn) / (qs * self.b_ref);
        let cy = f_tot.dot(ws) / qs;
        let x_cp = if lift.abs() > 1e-9 { cog.x - (raw.moment * rho).dot(Vec3::Y) / f_inv.dot(wn) } else { cog.x };
        let ar = self.b_ref * self.b_ref / self.s_ref;
        let efficiency = if cdi.abs() > 1e-12 { cl * cl / (std::f64::consts::PI * ar * cdi) } else { 0.0 };
        // root bending of the main wing = max over its strips
        let root_bending = mesh.wings.iter().enumerate().find(|(_, w)| w.kind == crate::geom::WingKind::Main).map(|(_, w)| w.strips.clone().map(|i| strips[i].bending.abs()).fold(0.0, f64::max)).unwrap_or(0.0);
        let opp = PlaneOpp {
            alpha,
            beta,
            velocity: v,
            ctrl: 0.0,
            elevator_deg: None,
            cl,
            cd,
            cdi,
            cdv,
            cy: Some(cy),
            cm,
            cr: Some(cr),
            cn: Some(cn),
            lift,
            drag: cd * qs,
            x_cp,
            efficiency,
            mass,
            cog,
            strips,
            cp: if self.def.keep_cp { raw.cp.iter().map(|c| *c as f32).collect() } else { vec![] },
            warnings,
            stability: None,
            stability_error: None,
            root_bending,
            wake: vec![],
            balance_residual: None,
            diagnostics: None,
        };
        (opp, f_tot, m_tot)
    }
}

/// Build the mesh options for a definition and control value.
pub fn mesh_options(def: &PlanePolarDef, extra_flaps: &HashMap<(usize, usize), f64>, tilts: &HashMap<usize, f64>) -> MeshOptions {
    let mut flaps: HashMap<(usize, usize), f64> = def.flaps.iter().cloned().collect();
    for (k, v) in extra_flaps {
        *flaps.entry(*k).or_insert(0.0) += v;
    }
    MeshOptions { thick: def.method.is_panel(), include_fuse: def.include_fuse, flaps, tilts: tilts.clone(), allow_missing_foils: def.allow_missing_foils, triangulate: def.method == Method::PanelP1, fuse_in_thin: false, flap_normals: matches!(def.method, Method::Vlm1 | Method::Vlm2), elevator: None }
}

/// Mach number the systems of a sweep over several speeds are factored at:
/// the Prandtl-Glauert factor sqrt(1 - M^2) in steps of 0.005, so nearby speeds
/// share one factorisation.
pub fn system_mach(def: &PlanePolarDef, v: f64) -> f64 {
    let m = def.fluid.mach(v).clamp(0.0, crate::MACH_LIMIT);
    let beta = 1.0 - ((1.0 - (1.0 - m * m).sqrt()) / 0.005).round() * 0.005;
    (1.0 - beta * beta).sqrt()
}

/// Build and factor the solver for a mesh, without fuselages, at the Mach
/// number of the definition's `velocity`.
pub fn make_system<'a>(def: &PlanePolarDef, mesh: &'a Mesh, cog: Vec3, c_ref: f64, prog: &Progress) -> Result<System<'a>, PlaneError> {
    make_system_at(def, mesh, cog, c_ref, &[], def.fluid.mach(def.velocity), prog)
}

/// Build and factor the solver for a mesh at a Mach number (Prandtl-Glauert).
/// The vortex lattices take the fuselages as slender bodies if the definition
/// includes them; the panel method has them in its mesh.
pub fn make_system_at<'a>(
    def: &PlanePolarDef,
    mesh: &'a Mesh,
    cog: Vec3,
    c_ref: f64,
    fuses: &[crate::geom::Fuse],
    mach: f64,
    prog: &Progress,
) -> Result<System<'a>, PlaneError> {
    let active_fuses: &[crate::geom::Fuse] = if def.include_fuse { fuses } else { &[] };
    Ok(match def.method {
        Method::Vlm1 | Method::Vlm2 => System::Vlm(VlmSystem::build_full(mesh, def.method == Method::Vlm2, cog, def.ground_height, mach, active_fuses, prog, def.diagnostics)?),
        Method::PanelP1 => System::PanelP1(LinearPanelSystem::build_with_mach(mesh, cog, def.wake_length * c_ref, def.wake_panels, def.wake_ratio, def.ground_height, mach, prog, def.diagnostics)?),
    })
}

