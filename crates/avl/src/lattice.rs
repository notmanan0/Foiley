//! AVL 3.52 vortex lattice & slender-body geometry builder + Prandtl-Glauert
//! Leishman R^4 horseshoe and source-doublet kernels.

use crate::model::*;
use foiley_core::Vec3;
use foiley_foil2d::Foil;
use std::f64::consts::PI;

const FOUR_PI: f64 = 4.0 * PI;

/// Exact AVL `SPACER` distribution on `[0, 1]` for continuous `bspace in [-3, 3]`.
/// * `0.0`: uniform
/// * `1.0`: cosine (clustered at both ends)
/// * `2.0`: sine (clustered at 0)
/// * `3.0`: equal-angle / cosine-sine blend
/// * negative values mirror the spacing.
pub fn avl_spacing(n: usize, bspace: f64) -> Vec<f64> {
    let n = n.max(1);
    let bs = bspace.clamp(-3.0, 3.0);
    let ab = bs.abs();
    let mut s = Vec::with_capacity(n + 1);
    for i in 0..=n {
        let t = i as f64 / n as f64;
        let u = if ab <= 1.0 {
            // Blend uniform (0) -> cosine (1)
            let cos_u = 0.5 * (1.0 - (PI * t).cos());
            (1.0 - ab) * t + ab * cos_u
        } else if ab <= 2.0 {
            // Blend cosine (1) -> sine (2, dense at start)
            let w = ab - 1.0;
            let cos_u = 0.5 * (1.0 - (PI * t).cos());
            let sin_u = 1.0 - (0.5 * PI * t).cos();
            (1.0 - w) * cos_u + w * sin_u
        } else {
            // Blend sine (2) -> equal-sine (3, dense at end via mirrored sine)
            let w = ab - 2.0;
            let sin_u = 1.0 - (0.5 * PI * t).cos();
            let neg_sin = (0.5 * PI * t).sin();
            (1.0 - w) * sin_u + w * neg_sin
        };
        s.push(u);
    }
    if bs < 0.0 {
        // Mirror spacing
        let mut m = Vec::with_capacity(n + 1);
        for i in (0..=n).rev() {
            m.push(1.0 - s[i]);
        }
        m
    } else {
        s
    }
}

/// One horseshoe vortex element in the AVL lattice.
#[derive(Clone, Debug)]
pub struct Vortex {
    pub surface: usize,
    pub strip: usize,
    pub component: usize,
    /// Bound vortex endpoints (1/4-chord of panel)
    pub va: Vec3,
    pub vb: Vec3,
    /// Bound vortex midpoint
    pub vmid: Vec3,
    /// Collocation (control) point (3/4-chord shifted by `CLaf`)
    pub ctrl: Vec3,
    /// Panel geometric normal (including camber slope + section incidence)
    pub normal: Vec3,
    /// Panel unit chord vector (LE -> TE)
    pub chord_dir: Vec3,
    /// Panel corner nodes `[le_a, te_a, te_b, le_b]`
    pub nodes: [Vec3; 4],
    pub dx: f64,
    pub width: f64,
    pub area: f64,
    /// Cross-component Leishman core radius (`2 * transverse width`)
    pub core_cross: f64,
    pub no_wake: bool,
    pub no_albe: bool,
    pub no_load: bool,
    /// Control-surface normal-rotation derivatives: `(ctrl_idx, d_normal_per_rad, hinge_pt, hinge_axis, is_controlled)`
    pub ctrl_derivs: Vec<VortexControl>,
    /// Design-variable normal-rotation derivatives: `(design_idx, d_normal_per_unit)`
    pub design_derivs: Vec<(usize, Vec3)>,
}

#[derive(Clone, Copy, Debug)]
pub struct VortexControl {
    pub ctrl_idx: usize,
    /// Effective gain (rad normal deflection per degree of control variable)
    pub d_normal_per_deg: Vec3,
    /// Point on hinge line for hinge moment calculation
    pub hinge_pt: Vec3,
    /// Unit hinge axis vector
    pub hinge_axis: Vec3,
    /// Sign multiplier (+1 or -1 for sgn_dup)
    pub sign: f64,
}

/// One spanwise strip of vortices.
#[derive(Clone, Debug)]
pub struct AvlStrip {
    pub surface: usize,
    pub component: usize,
    pub is_dup: bool,
    pub vortices: std::ops::Range<usize>,
    pub le_a: Vec3,
    pub le_b: Vec3,
    pub te_a: Vec3,
    pub te_b: Vec3,
    pub c4: Vec3,
    pub chord: f64,
    pub width: f64,
    pub area: f64,
    pub ainc_rad: f64,
    pub normal: Vec3,
    pub no_wake: bool,
    pub no_load: bool,
    pub cdcl: Option<CdClPolar>,
}

/// One slender-body source+doublet line segment (`BODY`).
#[derive(Clone, Debug)]
pub struct BodySegment {
    pub body: usize,
    pub p1: Vec3,
    pub p2: Vec3,
    pub mid: Vec3,
    pub length: f64,
    pub radius1: f64,
    pub radius2: f64,
    pub area_mid: f64,
    /// `d(Area)/dx` along the segment (drives axial source strength)
    pub darea_dx: f64,
}

/// Complete discretized AVL 3.52 lattice + bodies + named controls/designs.
#[derive(Clone, Debug)]
pub struct AvlLattice {
    pub name: String,
    pub mach: f64,
    pub beta_pg: f64,
    pub iysym: SymFlag,
    pub izsym: SymFlag,
    pub zsym: f64,
    pub sref: f64,
    pub cref: f64,
    pub bref: f64,
    pub ref_xyz: Vec3,
    pub cdp: f64,
    pub surface_names: Vec<String>,
    pub body_names: Vec<String>,
    pub control_names: Vec<String>,
    pub design_names: Vec<String>,
    pub vortices: Vec<Vortex>,
    pub strips: Vec<AvlStrip>,
    pub body_segs: Vec<BodySegment>,
    pub rc_base: f64,
}

impl AvlLattice {
    /// Discretize an `AvlAircraft` into horseshoe vortices, strips, and slender-body segments.
    pub fn build(ac: &AvlAircraft, mach_override: Option<f64>) -> Result<Self, String> {
        let mach = mach_override.unwrap_or(ac.mach).clamp(0.0, 0.99);
        let beta_pg = (1.0 - mach * mach).sqrt().max(0.05);

        // Collect unique control and design names in deterministic order
        let mut control_names: Vec<String> = Vec::new();
        let mut design_names: Vec<String> = Vec::new();
        for s in &ac.surfaces {
            for sec in &s.sections {
                for c in &sec.controls {
                    if !control_names.iter().any(|n| n.eq_ignore_ascii_case(&c.name)) {
                        control_names.push(c.name.clone());
                    }
                }
                for d in &sec.designs {
                    if !design_names.iter().any(|n| n.eq_ignore_ascii_case(&d.name)) {
                        design_names.push(d.name.clone());
                    }
                }
            }
        }
        let find_ctrl = |name: &str| control_names.iter().position(|n| n.eq_ignore_ascii_case(name)).unwrap();
        let find_des = |name: &str| design_names.iter().position(|n| n.eq_ignore_ascii_case(name)).unwrap();

        let mut vortices = Vec::new();
        let mut strips = Vec::new();
        let mut surface_names = Vec::new();
        let mut comp_next = ac.surfaces.iter().map(|s| s.component).max().unwrap_or(1) + 1;

        for surf in &ac.surfaces {
            if surf.sections.len() < 2 {
                continue;
            }
            let copies: Vec<Option<f64>> = match surf.y_duplicate {
                Some(yd) => vec![None, Some(yd)],
                None => vec![None],
            };
            for copy_y in copies {
                let is_dup = copy_y.is_some();
                let surf_idx = surface_names.len();
                let sname = if is_dup { format!("{} (Ydup)", surf.name) } else { surf.name.clone() };
                surface_names.push(sname);
                let comp = if is_dup {
                    // Duplicate shares component if it touches the symmetry plane, else separate
                    let touches = surf.sections.iter().any(|sec| {
                        let y_t = apply_transforms_pt(Vec3::new(sec.xle, sec.yle, sec.zle), &surf.transforms).y;
                        (y_t - copy_y.unwrap()).abs() < 1e-4
                    });
                    if touches { surf.component } else { let c = comp_next; comp_next += 1; c }
                } else {
                    surf.component
                };

                // Pre-extract section camber evaluators and transformed geometry
                let sec_geom: Vec<SectionData> = surf
                    .sections
                    .iter()
                    .map(|sec| SectionData::from_avl(sec, &surf.transforms, copy_y, &ac.foil_files))
                    .collect();

                // Chordwise spacing
                let xc = avl_spacing(surf.nchord, surf.cspace);

                // Spanwise intervals between defining sections
                let nsec = sec_geom.len();
                let seg_spans: Vec<f64> = (0..nsec - 1)
                    .map(|i| {
                        let d = sec_geom[i + 1].le - sec_geom[i].le;
                        d.y.hypot(d.z).max(1e-9)
                    })
                    .collect();
                let total_span: f64 = seg_spans.iter().sum::<f64>().max(1e-9);

                for i in 0..nsec - 1 {
                    let s0 = &surf.sections[i];
                    let s1 = &surf.sections[i + 1];
                    let g0 = &sec_geom[i];
                    let g1 = &sec_geom[i + 1];
                    let nspan = s0.nspan.unwrap_or_else(|| {
                        let tot = surf.nspan.unwrap_or(8);
                        ((tot as f64 * seg_spans[i] / total_span).round() as usize).max(1)
                    });
                    let sspace = s0.sspace.or(surf.sspace).unwrap_or(1.0);
                    let ys = avl_spacing(nspan, sspace);

                    for js in 0..nspan {
                        let (t0, t1) = (ys[js], ys[js + 1]);
                        let tm = 0.5 * (t0 + t1);
                        // For duplicated copy, reverse strip orientation so normals stay outward (+z)
                        let (ta, tb) = if is_dup { (t1, t0) } else { (t0, t1) };
                        let le_a = g0.le.lerp(g1.le, ta);
                        let le_b = g0.le.lerp(g1.le, tb);
                        let te_a = g0.te.lerp(g1.te, ta);
                        let te_b = g0.te.lerp(g1.te, tb);
                        let chord = g0.chord + tm * (g1.chord - g0.chord);
                        let ainc = g0.ainc_rad + tm * (g1.ainc_rad - g0.ainc_rad);
                        let claf = s0.claf + tm * (s1.claf - s0.claf);
                        let cp_frac = (0.5 + 0.25 * claf).clamp(0.55, 0.95);
                        let c_vec = ((te_a + te_b) * 0.5 - (le_a + le_b) * 0.5).normalized();
                        let s_vec = le_b - le_a;
                        let width = s_vec.norm();
                        if width < 1e-12 || chord < 1e-12 {
                            continue;
                        }
                        let base_norm = c_vec.cross(s_vec).normalized();
                        // Strip normal points roughly +Z for wings (ensure right-handed)
                        let strip_idx = strips.len();
                        let v_start = vortices.len();

                        // Match controls present on BOTH bounding sections s0 & s1
                        let mut active_ctrls: Vec<(usize, f64, f64, Vec3, f64)> = Vec::new();
                        for c0 in &s0.controls {
                            if let Some(c1) = s1.controls.iter().find(|c| c.name.eq_ignore_ascii_case(&c0.name)) {
                                let ci = find_ctrl(&c0.name);
                                let gain = c0.gain + tm * (c1.gain - c0.gain);
                                let xh = c0.x_hinge + tm * (c1.x_hinge - c0.x_hinge);
                                let sgn = if is_dup { c0.sgn_dup } else { 1.0 };
                                let hv = if c0.hinge_vec.norm2() > 1e-12 {
                                    let mut v = c0.hinge_vec.lerp(c1.hinge_vec, tm);
                                    if is_dup {
                                        v.y = -v.y;
                                    }
                                    v.normalized()
                                } else {
                                    let xa = c0.x_hinge.abs();
                                    let xb = c1.x_hinge.abs();
                                    let ha = g0.le.lerp(g0.te, xa).lerp(g1.le.lerp(g1.te, xb), ta);
                                    let hb = g0.le.lerp(g0.te, xa).lerp(g1.le.lerp(g1.te, xb), tb);
                                    (hb - ha).normalized()
                                };
                                active_ctrls.push((ci, gain, xh, hv, sgn));
                            }
                        }

                        // Match design variables present on s0 or s1
                        let mut active_des: Vec<(usize, f64)> = Vec::new();
                        for d0 in &s0.designs {
                            let w1 = s1.designs.iter().find(|d| d.name.eq_ignore_ascii_case(&d0.name)).map(|d| d.weight).unwrap_or(0.0);
                            let w = d0.weight + tm * (w1 - d0.weight);
                            if w.abs() > 1e-12 {
                                active_des.push((find_des(&d0.name), w));
                            }
                        }
                        for d1 in &s1.designs {
                            if !s0.designs.iter().any(|d| d.name.eq_ignore_ascii_case(&d1.name)) {
                                let w = tm * d1.weight;
                                if w.abs() > 1e-12 {
                                    active_des.push((find_des(&d1.name), w));
                                }
                            }
                        }

                        for jc in 0..surf.nchord {
                            let (x0, x1) = (xc[jc], xc[jc + 1]);
                            let dx_frac = x1 - x0;
                            let xv = x0 + 0.25 * dx_frac;
                            let xcp = x0 + cp_frac * dx_frac;

                            let n0 = le_a.lerp(te_a, x0);
                            let n1 = le_a.lerp(te_a, x1);
                            let n2 = le_b.lerp(te_b, x1);
                            let n3 = le_b.lerp(te_b, x0);
                            let va = le_a.lerp(te_a, xv);
                            let vb = le_b.lerp(te_b, xv);
                            let vmid = (va + vb) * 0.5;
                            let ctrl = le_a.lerp(te_a, xcp).lerp(le_b.lerp(te_b, xcp), 0.5);

                            // Airfoil camber slope dz/dx at xcp
                            let dzdx = g0.camber_slope(xcp) + tm * (g1.camber_slope(xcp) - g0.camber_slope(xcp));
                            // Rotate base_norm around spanwise axis by atan(dzdx)
                            let slope_ang = dzdx.atan();
                            let span_axis = (vb - va).normalized();
                            let normal = rotate_vec(base_norm, span_axis, -slope_ang).normalized();

                            let area = 0.5 * ((n1 - n0).cross(n2 - n0).norm() + (n2 - n0).cross(n3 - n0).norm());
                            let dvb = vb - va;
                            let core_cross = 2.0 * dvb.y.hypot(dvb.z);

                            // Compute control derivatives for this vortex panel
                            let mut ctrl_derivs = Vec::new();
                            for &(ci, gain, xh, h_axis, sgn) in &active_ctrls {
                                let xh_abs = xh.abs();
                                let on_flap = if xh >= 0.0 { xcp >= xh_abs } else { xcp <= xh_abs };
                                // Partial panel overlap fraction if hinge cuts across [x0, x1]
                                let frac = if xh >= 0.0 {
                                    if x0 >= xh_abs {
                                        1.0
                                    } else if x1 <= xh_abs {
                                        0.0
                                    } else {
                                        (x1 - xh_abs) / dx_frac
                                    }
                                } else if x1 <= xh_abs {
                                    1.0
                                } else if x0 >= xh_abs {
                                    0.0
                                } else {
                                    (xh_abs - x0) / dx_frac
                                };
                                if on_flap || frac > 1e-6 {
                                    // Positive TE-down deflection rotates normal forward (+chord) about +h_axis
                                    let deg_to_rad = PI / 180.0;
                                    let rate = gain * sgn * deg_to_rad * frac.max(if on_flap { 1.0 } else { 0.0 });
                                    let d_norm = h_axis.cross(normal) * rate;
                                    let hinge_pt = le_a.lerp(te_a, xh_abs).lerp(le_b.lerp(te_b, xh_abs), 0.5);
                                    ctrl_derivs.push(VortexControl {
                                        ctrl_idx: ci,
                                        d_normal_per_deg: d_norm,
                                        hinge_pt,
                                        hinge_axis: h_axis,
                                        sign: sgn,
                                    });
                                }
                            }

                            let mut design_derivs = Vec::new();
                            for &(di, w) in &active_des {
                                let rate = w * (PI / 180.0);
                                let d_norm = span_axis.cross(normal) * rate;
                                design_derivs.push((di, d_norm));
                            }

                            vortices.push(Vortex {
                                surface: surf_idx,
                                strip: strip_idx,
                                component: comp,
                                va,
                                vb,
                                vmid,
                                ctrl,
                                normal,
                                chord_dir: c_vec,
                                nodes: [n0, n1, n2, n3],
                                dx: dx_frac * chord,
                                width,
                                area,
                                core_cross,
                                no_wake: surf.no_wake,
                                no_albe: surf.no_albe,
                                no_load: surf.no_load,
                                ctrl_derivs,
                                design_derivs,
                            });
                        }
                        let v_end = vortices.len();
                        let strip_area: f64 = vortices[v_start..v_end].iter().map(|v| v.area).sum();
                        let c4 = le_a.lerp(te_a, 0.25).lerp(le_b.lerp(te_b, 0.25), 0.5);
                        let cdcl = s0.cdcl.or(s1.cdcl).or(surf.cdcl);
                        strips.push(AvlStrip {
                            surface: surf_idx,
                            component: comp,
                            is_dup,
                            vortices: v_start..v_end,
                            le_a,
                            le_b,
                            te_a,
                            te_b,
                            c4,
                            chord,
                            width,
                            area: strip_area,
                            ainc_rad: ainc,
                            normal: base_norm,
                            no_wake: surf.no_wake,
                            no_load: surf.no_load,
                            cdcl,
                        });
                    }
                }
            }
        }

        // Discretize slender bodies (`BODY` / `BFILE`)
        let mut body_segs = Vec::new();
        let mut body_names = Vec::new();
        for body in &ac.bodies {
            if body.profile.len() < 2 {
                continue;
            }
            let copies: Vec<Option<f64>> = match body.y_duplicate {
                Some(yd) => vec![None, Some(yd)],
                None => vec![None],
            };
            for copy_y in copies {
                let bi = body_names.len();
                body_names.push(if copy_y.is_some() { format!("{} (Ydup)", body.name) } else { body.name.clone() });
                let x_min = body.profile.first().unwrap().0;
                let x_max = body.profile.last().unwrap().0;
                let x_span = (x_max - x_min).max(1e-9);
                let ts = avl_spacing(body.nbody, body.bspace);
                let rad_at = |x: f64| -> f64 {
                    if x <= body.profile[0].0 {
                        return body.profile[0].1;
                    }
                    for w in body.profile.windows(2) {
                        if x <= w[1].0 {
                            let f = ((x - w[0].0) / (w[1].0 - w[0].0).max(1e-12)).clamp(0.0, 1.0);
                            return w[0].1 + f * (w[1].1 - w[0].1);
                        }
                    }
                    body.profile.last().unwrap().1
                };
                for k in 0..body.nbody {
                    let x1_raw = x_min + ts[k] * x_span;
                    let x2_raw = x_min + ts[k + 1] * x_span;
                    let r1_raw = rad_at(x1_raw);
                    let r2_raw = rad_at(x2_raw);
                    let mut p1 = apply_transforms_pt(Vec3::new(x1_raw, 0.0, 0.0), &body.transforms);
                    let mut p2 = apply_transforms_pt(Vec3::new(x2_raw, 0.0, 0.0), &body.transforms);
                    let sy = body.transforms.iter().fold(1.0, |acc, t| match t {
                        SurfaceTransform::Scale(s) => acc * (s.y.abs() * s.z.abs()).sqrt(),
                        _ => acc,
                    });
                    if let Some(yd) = copy_y {
                        p1.y = 2.0 * yd - p1.y;
                        p2.y = 2.0 * yd - p2.y;
                    }
                    let r1 = r1_raw * sy;
                    let r2 = r2_raw * sy;
                    let length = (p2 - p1).norm().max(1e-12);
                    let a1 = PI * r1 * r1;
                    let a2 = PI * r2 * r2;
                    body_segs.push(BodySegment {
                        body: bi,
                        p1,
                        p2,
                        mid: (p1 + p2) * 0.5,
                        length,
                        radius1: r1,
                        radius2: r2,
                        area_mid: 0.5 * (a1 + a2),
                        darea_dx: (a2 - a1) / length,
                    });
                }
            }
        }

        if vortices.is_empty() {
            return Err("AVL lattice has no vortices (check SURFACE / SECTION definitions)".into());
        }
        let rc_base = 1e-6 * ac.cref.max(1e-3);
        Ok(AvlLattice {
            name: ac.name.clone(),
            mach,
            beta_pg,
            iysym: ac.iysym,
            izsym: ac.izsym,
            zsym: ac.zsym,
            sref: ac.sref,
            cref: ac.cref,
            bref: ac.bref,
            ref_xyz: ac.ref_xyz,
            cdp: ac.cdp,
            surface_names,
            body_names,
            control_names,
            design_names,
            vortices,
            strips,
            body_segs,
            rc_base,
        })
    }

    /// Velocity induced at `p` by horseshoe vortex `j` (with unit circulation),
    /// including Prandtl-Glauert Mach compressibility (`beta_pg`), Leishman R^4
    /// core regularization, `NOWAKE`, and `IYsym` / `IZsym` / `Zsym` image reflections.
    #[inline]
    pub fn horseshoe_velocity(&self, j: usize, p: Vec3, core: f64) -> Vec3 {
        let vj = &self.vortices[j];
        let mut v = pg_horseshoe(p, vj.va, vj.vb, core, self.beta_pg, !vj.no_wake);
        // Y symmetry image (y -> -y)
        if self.iysym != SymFlag::None {
            let sy = self.iysym.sign();
            let pm = Vec3::new(p.x, -p.y, p.z);
            let vm = pg_horseshoe(pm, vj.va, vj.vb, core, self.beta_pg, !vj.no_wake);
            // Reflecting a vortex across y=0 reverses circulation sense for symmetric flow (+1)
            // when mirrored velocity has y-component flipped: v_img = sy * (vm.x, -vm.y, vm.z)
            v += Vec3::new(sy * vm.x, -sy * vm.y, sy * vm.z);
        }
        // Z symmetry image (z -> 2*zsym - z)
        if self.izsym != SymFlag::None {
            let sz = self.izsym.sign();
            let pz = Vec3::new(p.x, p.y, 2.0 * self.zsym - p.z);
            let vz = pg_horseshoe(pz, vj.va, vj.vb, core, self.beta_pg, !vj.no_wake);
            v += Vec3::new(sz * vz.x, sz * vz.y, -sz * vz.z);
            if self.iysym != SymFlag::None {
                let s = self.iysym.sign() * sz;
                let pyz = Vec3::new(p.x, -p.y, 2.0 * self.zsym - p.z);
                let vyz = pg_horseshoe(pyz, vj.va, vj.vb, core, self.beta_pg, !vj.no_wake);
                v += Vec3::new(s * vyz.x, -s * vyz.y, -s * vyz.z);
            }
        }
        v
    }

    /// Velocity induced at `p` by all slender-body source+doublet segments for a
    /// given freestream `vinf` and rotation `omega` about `ref_xyz`.
    pub fn body_velocity(&self, p: Vec3, vinf: Vec3, omega: Vec3) -> Vec3 {
        if self.body_segs.is_empty() {
            return Vec3::ZERO;
        }
        let mut v = Vec3::ZERO;
        let inv_beta = 1.0 / self.beta_pg;
        for seg in &self.body_segs {
            let vloc = vinf - omega.cross(seg.mid - self.ref_xyz);
            let u_ax = vloc.x;
            let q_src = u_ax * seg.darea_dx * seg.length;
            // Crossflow doublet strength per unit length = 2 * Area * V_perp
            let d_y = 2.0 * seg.area_mid * vloc.y * seg.length;
            let d_z = 2.0 * seg.area_mid * vloc.z * seg.length;

            let eval_at = |pt: Vec3| -> Vec3 {
                let dr = pt - seg.mid;
                let dx = dr.x * inv_beta;
                let r2 = dx * dx + dr.y * dr.y + dr.z * dr.z + (0.25 * seg.length).powi(2);
                let r = r2.sqrt();
                let r3 = r2 * r;
                let r5 = r3 * r2;
                // Source velocity: q / (4 pi r^3) * r_vec (PG scaled)
                let vs = Vec3::new(dx * inv_beta, dr.y, dr.z) * (q_src / (FOUR_PI * r3));
                // Doublet velocity: (3 (mu.r) r / r^5 - mu / r^3) / (4 pi)
                let mu_r = d_y * dr.y + d_z * dr.z;
                let vd = Vec3::new(
                    3.0 * mu_r * dx * inv_beta / r5,
                    (3.0 * mu_r * dr.y / r5) - d_y / r3,
                    (3.0 * mu_r * dr.z / r5) - d_z / r3,
                ) / FOUR_PI;
                vs + vd
            };
            v += eval_at(p);
            if self.izsym != SymFlag::None {
                let sz = self.izsym.sign();
                let vm = eval_at(Vec3::new(p.x, p.y, 2.0 * self.zsym - p.z));
                v += Vec3::new(sz * vm.x, sz * vm.y, -sz * vm.z);
            }
        }
        v
    }
}

/// Prandtl-Glauert scaled Leishman R^4 horseshoe vortex kernel (exact AVL 3.52 kernel).
#[inline]
pub fn pg_horseshoe(p: Vec3, va: Vec3, vb: Vec3, core: f64, beta: f64, with_wake: bool) -> Vec3 {
    let inv_b = 1.0 / beta;
    let a = Vec3::new((va.x - p.x) * inv_b, va.y - p.y, va.z - p.z);
    let b = Vec3::new((vb.x - p.x) * inv_b, vb.y - p.y, vb.z - p.z);
    let cross = a.cross(b);
    let dot = a.dot(b);
    let ab = b - a;
    let r2_a = a.norm2();
    let r2_b = b.norm2();
    let rc2 = core * core;
    let rc4 = rc2 * rc2;
    let bound = if rc2 > 0.0 {
        let line = cross.norm2().hypot(ab.norm2() * rc2);
        if line > 1e-30 {
            let ta = (r2_a - dot) / (r2_a * r2_a + rc4).sqrt().sqrt();
            let tb = (r2_b - dot) / (r2_b * r2_b + rc4).sqrt().sqrt();
            cross * ((ta + tb) / line)
        } else {
            Vec3::ZERO
        }
    } else {
        let ra = r2_a.sqrt();
        let rb = r2_b.sqrt();
        let denom = ra * rb * (ra * rb + dot);
        if denom > 1e-24 {
            cross * ((ra + rb) / denom)
        } else {
            Vec3::ZERO
        }
    };

    let wake = if with_wake {
        let leg = |r: Vec3, r2: f64| -> Vec3 {
            if r2 <= 1e-30 {
                return Vec3::ZERO;
            }
            let tr2 = r.y * r.y + r.z * r.z;
            let denom = if rc2 > 0.0 { tr2.hypot(rc2) } else { tr2 };
            if denom <= 1e-30 {
                return Vec3::ZERO;
            }
            let factor = (1.0 - r.x / r2.sqrt()) / denom;
            Vec3::new(0.0, r.z * factor, -r.y * factor)
        };
        leg(b, r2_b) - leg(a, r2_a)
    } else {
        Vec3::ZERO
    };

    let v_pg = (bound + wake) / FOUR_PI;
    // Transform PG velocity back to physical space: u_phys = u_pg / beta (x-deriv), v,w unchanged
    // For incompressible (beta == 1), inv_b == 1.0 (zero difference).
    Vec3::new(v_pg.x * inv_b, v_pg.y, v_pg.z)
}

#[derive(Clone)]
struct SectionData {
    le: Vec3,
    te: Vec3,
    chord: f64,
    ainc_rad: f64,
    camber_pts: Vec<(f64, f64)>,
}

impl SectionData {
    fn from_avl(
        sec: &AvlSection,
        transforms: &[SurfaceTransform],
        y_dup: Option<f64>,
        foil_files: &std::collections::BTreeMap<String, Vec<(f64, f64)>>,
    ) -> Self {
        let mut le = Vec3::new(sec.xle, sec.yle, sec.zle);
        let mut chord = sec.chord;
        let mut ainc_deg = sec.ainc_deg;
        for &t in transforms {
            match t {
                SurfaceTransform::Scale(sc) => {
                    le = Vec3::new(le.x * sc.x, le.y * sc.y, le.z * sc.z);
                    chord *= sc.x;
                }
                SurfaceTransform::Translate(tr) => {
                    le += tr;
                }
                SurfaceTransform::AngleDeg(a) => {
                    ainc_deg += a;
                }
            }
        }
        if let Some(yd) = y_dup {
            le.y = 2.0 * yd - le.y;
        }
        let ainc_rad = ainc_deg * PI / 180.0;
        let te = le + Vec3::new(chord * ainc_rad.cos(), 0.0, -chord * ainc_rad.sin());
        let camber_pts = extract_camber(&sec.foil, foil_files);
        Self { le, te, chord, ainc_rad, camber_pts }
    }

    /// Camber line slope `dz/dx` at chord fraction `x in [0, 1]`.
    fn camber_slope(&self, x: f64) -> f64 {
        let pts = &self.camber_pts;
        if pts.len() < 2 {
            return 0.0;
        }
        let x = x.clamp(pts.first().unwrap().0, pts.last().unwrap().0);
        for w in pts.windows(2) {
            if x <= w[1].0 + 1e-12 {
                let dx = w[1].0 - w[0].0;
                if dx.abs() > 1e-12 {
                    return (w[1].1 - w[0].1) / dx;
                }
            }
        }
        0.0
    }
}

fn apply_transforms_pt(mut p: Vec3, transforms: &[SurfaceTransform]) -> Vec3 {
    for &t in transforms {
        match t {
            SurfaceTransform::Scale(sc) => p = Vec3::new(p.x * sc.x, p.y * sc.y, p.z * sc.z),
            SurfaceTransform::Translate(tr) => p += tr,
            SurfaceTransform::AngleDeg(_) => {}
        }
    }
    p
}

fn rotate_vec(v: Vec3, axis: Vec3, angle: f64) -> Vec3 {
    let (s, c) = angle.sin_cos();
    v * c + axis.cross(v) * s + axis * (axis.dot(v) * (1.0 - c))
}

/// Extract sorted `(x, z_camber)` on `[0, 1]` from a `SectionFoil`.
fn extract_camber(foil: &SectionFoil, files: &std::collections::BTreeMap<String, Vec<(f64, f64)>>) -> Vec<(f64, f64)> {
    match foil {
        SectionFoil::Flat => Vec::new(),
        SectionFoil::Naca { code, x1, x2 } => {
            if let Ok(f) = Foil::naca(code) {
                camber_from_foil_coords(&f.x, &f.y, *x1, *x2)
            } else {
                Vec::new()
            }
        }
        SectionFoil::File { path, x1, x2 } => {
            if let Some(pts) = files.get(path) {
                let xs: Vec<f64> = pts.iter().map(|p| p.0).collect();
                let zs: Vec<f64> = pts.iter().map(|p| p.1).collect();
                camber_from_foil_coords(&xs, &zs, *x1, *x2)
            } else {
                Vec::new()
            }
        }
        SectionFoil::Coords { pts, x1, x2 } => {
            let xs: Vec<f64> = pts.iter().map(|p| p.0).collect();
            let zs: Vec<f64> = pts.iter().map(|p| p.1).collect();
            camber_from_foil_coords(&xs, &zs, *x1, *x2)
        }
    }
}

fn camber_from_foil_coords(xs: &[f64], zs: &[f64], x1: f64, x2: f64) -> Vec<(f64, f64)> {
    if xs.len() < 4 {
        return Vec::new();
    }
    // Find leading edge (min x)
    let mut le_i = 0;
    let mut min_x = xs[0];
    for (i, &x) in xs.iter().enumerate() {
        if x < min_x {
            min_x = x;
            le_i = i;
        }
    }
    let max_x = xs.iter().copied().fold(min_x, f64::max);
    let span = (max_x - min_x).max(1e-12);
    let mut upper: Vec<(f64, f64)> = (0..=le_i).rev().map(|i| ((xs[i] - min_x) / span, zs[i] / span)).collect();
    let mut lower: Vec<(f64, f64)> = (le_i..xs.len()).map(|i| ((xs[i] - min_x) / span, zs[i] / span)).collect();
    upper.sort_by(|a, b| a.0.total_cmp(&b.0));
    lower.sort_by(|a, b| a.0.total_cmp(&b.0));

    let eval_surf = |pts: &[(f64, f64)], x: f64| -> f64 {
        if pts.is_empty() { return 0.0; }
        if x <= pts[0].0 { return pts[0].1; }
        for w in pts.windows(2) {
            if x <= w[1].0 {
                let d = w[1].0 - w[0].0;
                if d.abs() < 1e-12 { return w[0].1; }
                return w[0].1 + (w[1].1 - w[0].1) * (x - w[0].0) / d;
            }
        }
        pts.last().unwrap().1
    };

    let lo = x1.clamp(0.0, 0.99);
    let hi = x2.clamp(lo + 1e-4, 1.0);
    let n = 40;
    let mut out = Vec::with_capacity(n + 1);
    for k in 0..=n {
        let t = k as f64 / n as f64;
        let x = lo + t * (hi - lo);
        let zc = 0.5 * (eval_surf(&upper, x) + eval_surf(&lower, x));
        out.push((t, zc));
    }
    out
}
