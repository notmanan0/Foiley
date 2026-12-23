//! AVL 3.52 vortex lattice & slender-body geometry builder + Prandtl-Glauert
//! Leishman R^4 horseshoe and source-doublet kernels.

use crate::avl::model::*;
use crate::vlm::pg_horseshoe;
use foiley_core::interp::lerp_table;
use foiley_core::Vec3;
use foiley_foil2d::Foil;
use std::f64::consts::PI;

/// Exact AVL `SPACER` distribution on `[0, 1]` for continuous `bspace in [-3, 3]`.
/// * `0.0`: uniform
/// * `1.0`: cosine (clustered at both ends)
/// * `2.0`: sine (clustered at 0)
/// * `3.0`: uniform
/// * values in between blend their neighbours, negative ones mirror the spacing.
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
            // Blend sine (2) -> uniform (3)
            let w = ab - 2.0;
            let sin_u = 1.0 - (0.5 * PI * t).cos();
            (1.0 - w) * sin_u + w * t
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

/// Panels along the chord as AVL's `CSPACER` puts them: leading edge, bound
/// vortex, control point and trailing edge of each, on `[0, 1]`.  All four are
/// stations of one distribution, so with cosine spacing the vortex is not at
/// the quarter of its own panel.
fn chord_stations(n: usize, cspace: f64, claf: f64) -> Vec<[f64; 4]> {
    let c = cspace.abs().min(3.0);
    let [uniform, cosine, sine] = if c < 1.0 {
        [1.0 - c, c, 0.0]
    } else if c < 2.0 {
        [0.0, 2.0 - c, c - 1.0]
    } else {
        [c - 2.0, 0.0, 3.0 - c]
    };
    let m = 4.0 * n as f64;
    let (d1, d2) = (PI / (m + 2.0), 0.5 * PI / (m + 1.0));
    // `k`: quarter panels from the leading edge
    let at = |k: f64| {
        let dense = if cspace > 0.0 { 1.0 - ((k + 1.0) * d2).cos() } else { (k * d2).sin() };
        uniform * k / m + cosine * 0.5 * (1.0 - ((k + 1.0) * d1).cos()) + sine * dense
    };
    let edge = |i: usize| if i == 0 { 0.0 } else if i == n { 1.0 } else { at(4.0 * i as f64) };
    (0..n)
        .map(|i| {
            let k = 4.0 * i as f64;
            [edge(i), at(k + 1.0), at(k + 1.0 + 2.0 * claf), edge(i + 1)]
        })
        .collect()
}

/// `[side a, middle, side b]` of every strip between two stations of `x`,
/// which has the middles between the boundaries, stretched to `[0, 1]`.
fn strips_between(x: &[f64]) -> Vec<[f64; 3]> {
    let (a, b) = (x[0], x[x.len() - 1]);
    x.windows(3).step_by(2).map(|w| [0, 1, 2].map(|k| (w[k] - a) / (b - a))).collect()
}

/// Strips of every segment between defining sections: both sides and the
/// station of the control points, each on `[0, 1]`.  As in AVL the control
/// points are stations of the same distribution as the sides; half way between
/// the sides they would give too much lift at the tips.  A surface-level `Nspan` / `Sspace` spreads the strips over the
/// whole surface and the nearest boundaries move onto the sections; otherwise
/// each section's own values fill its segment.
fn strip_spacing(surf: &AvlSurface, seg_spans: &[f64]) -> Vec<Vec<[f64; 3]>> {
    let nseg = seg_spans.len();
    let Some(n) = surf.nspan else {
        return surf.sections[..nseg].iter().map(|s| strips_between(&avl_spacing(2 * s.nspan.unwrap_or(8).max(1), s.sspace.unwrap_or(1.0)))).collect();
    };
    let n = n.max(nseg);
    let total: f64 = seg_spans.iter().sum();
    let nodes: Vec<f64> = avl_spacing(2 * n, surf.sspace.unwrap_or(1.0)).into_iter().map(|t| t * total).collect();
    let (mut first, mut start) = (0, 0.0);
    (0..nseg)
        .map(|i| {
            let end = start + seg_spans[i];
            // leave at least one strip to this segment and to each one after it
            let last = (first + 1..=n - (nseg - 1 - i)).min_by(|&a, &b| (nodes[2 * a] - end).abs().total_cmp(&(nodes[2 * b] - end).abs())).unwrap();
            let last = if i + 1 == nseg { n } else { last };
            // stretch the chosen nodes so that both ends meet the sections
            let seg = strips_between(&nodes[2 * first..=2 * last]);
            (first, start) = (last, end);
            seg
        })
        .collect()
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
    /// Bound vortex at the station of the control point
    pub vmid: Vec3,
    /// Collocation (control) point: `CLaf` / 2 panel chords behind the bound vortex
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
    /// Core radius seen from other components (AVL's default: two strip widths)
    pub core_cross: f64,
    pub no_wake: bool,
    pub no_albe: bool,
    pub no_load: bool,
    /// Control-surface normal-rotation derivatives
    pub ctrl_derivs: Vec<VortexControl>,
    /// Design-variable normal-rotation derivatives: `(design_idx, d_normal_per_unit)`
    pub design_derivs: Vec<(usize, Vec3)>,
}

#[derive(Clone, Copy, Debug)]
pub struct VortexControl {
    pub ctrl_idx: usize,
    /// Change of the panel normal per degree of the control variable
    pub d_normal_per_deg: Vec3,
    /// Point on hinge line for hinge moment calculation
    pub hinge_pt: Vec3,
    /// Unit hinge axis vector
    pub hinge_axis: Vec3,
    /// Degrees the panel turns per degree of the control variable: gain x
    /// sign of the duplicate x share of the panel behind the hinge
    pub share: f64,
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
    /// quarter chord and trailing edge at the station of the control points
    pub c4: Vec3,
    pub te: Vec3,
    pub chord: f64,
    pub width: f64,
    pub area: f64,
    pub ainc_rad: f64,
    pub normal: Vec3,
    pub no_wake: bool,
    pub no_load: bool,
    pub cdcl: Option<CdClPolar>,
}

pub use crate::avl::body::{slender_body_loads, slender_body_segments, slender_body_velocity, BodySegment};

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
                // as in AVL, a mirrored copy belongs to the same component
                let comp = surf.component;

                // Pre-extract section camber evaluators and transformed geometry
                let sec_geom: Vec<SectionData> = surf
                    .sections
                    .iter()
                    .map(|sec| SectionData::from_avl(sec, &surf.transforms, copy_y, &ac.foil_files))
                    .collect();

                // Spanwise intervals between defining sections
                let nsec = sec_geom.len();
                let seg_spans: Vec<f64> = (0..nsec - 1)
                    .map(|i| {
                        let d = sec_geom[i + 1].le - sec_geom[i].le;
                        d.y.hypot(d.z).max(1e-9)
                    })
                    .collect();
                let seg_nodes = strip_spacing(surf, &seg_spans);

                for i in 0..nsec - 1 {
                    let s0 = &surf.sections[i];
                    let s1 = &surf.sections[i + 1];
                    let g0 = &sec_geom[i];
                    let g1 = &sec_geom[i + 1];
                    for &[t0, tm, t1] in &seg_nodes[i] {
                        // For duplicated copy, reverse strip orientation so normals stay outward (+z)
                        let (ta, tb) = if is_dup { (t1, t0) } else { (t0, t1) };
                        let le_a = g0.le.lerp(g1.le, ta);
                        let le_b = g0.le.lerp(g1.le, tb);
                        let te_a = g0.te.lerp(g1.te, ta);
                        let te_b = g0.te.lerp(g1.te, tb);
                        let (le, te) = (g0.le.lerp(g1.le, tm), g0.te.lerp(g1.te, tm));
                        let chord = g0.chord + tm * (g1.chord - g0.chord);
                        // The surface between the sections is a straight loft: section
                        // properties mix in proportion to the chord each side brings, and
                        // the incidence follows from the chord's two projections
                        let w1 = if chord > 1e-12 { tm * g1.chord / chord } else { tm };
                        let mix = |a: f64, b: f64| a + w1 * (b - a);
                        let ainc = mix(g0.ainc_rad.sin(), g1.ainc_rad.sin()).atan2(mix(g0.ainc_rad.cos(), g1.ainc_rad.cos()));
                        let claf = mix(s0.claf, s1.claf);
                        let c_vec = ((te_a + te_b) * 0.5 - (le_a + le_b) * 0.5).normalized();
                        let s_vec = le_b - le_a;
                        let width = s_vec.norm();
                        if width < 1e-12 || chord < 1e-12 {
                            continue;
                        }
                        let base_norm = c_vec.cross(s_vec).normalized();
                        let section_up = Vec3::X.cross(s_vec).normalized();
                        // Strip normal points roughly +Z for wings (ensure right-handed)
                        let strip_idx = strips.len();
                        let v_start = vortices.len();

                        // Match controls present on BOTH bounding sections s0 & s1
                        let mut active_ctrls: Vec<(usize, f64, f64, Vec3, f64)> = Vec::new();
                        for c0 in &s0.controls {
                            if let Some(c1) = s1.controls.iter().find(|c| c.name.eq_ignore_ascii_case(&c0.name)) {
                                let ci = find_ctrl(&c0.name);
                                let gain = c0.gain + tm * (c1.gain - c0.gain);
                                let xh = mix(c0.x_hinge, c1.x_hinge);
                                let sgn = if is_dup { c0.sgn_dup } else { 1.0 };
                                let hv = if c0.hinge_vec.norm2() > 1e-12 {
                                    let mut v = c0.hinge_vec.lerp(c1.hinge_vec, tm);
                                    if is_dup {
                                        // reversed mirror axis: +1 stays the mirrored deflection
                                        v = Vec3::new(-v.x, v.y, -v.z);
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

                        let span = s_vec.y.hypot(s_vec.z);
                        for [x0, xv, xcp, x1] in chord_stations(surf.nchord, surf.cspace, claf) {
                            let dx_frac = x1 - x0;

                            let n0 = le_a.lerp(te_a, x0);
                            let n1 = le_a.lerp(te_a, x1);
                            let n2 = le_b.lerp(te_b, x1);
                            let n3 = le_b.lerp(te_b, x0);
                            let va = le_a.lerp(te_a, xv);
                            let vb = le_b.lerp(te_b, xv);
                            let vmid = le.lerp(te, xv);
                            let ctrl = le.lerp(te, xcp);

                            // Airfoil camber slope dz/dx at xcp
                            let dzdx = mix(g0.camber_slope(xcp), g1.camber_slope(xcp));
                            // Incidence and camber turn the normal, not the geometry: the
                            // camber line's tangent in the streamwise plane x the bound vortex
                            let (sin, cos) = (ainc - dzdx.atan()).sin_cos();
                            let span_axis = (vb - va).normalized();
                            let normal = (Vec3::X * cos - section_up * sin).cross(span_axis).normalized();

                            let area = dx_frac * chord * span;
                            let dvb = vb - va;
                            let core_cross = (ac.core[0] * chord).max(ac.core[1] * dvb.y.hypot(dvb.z));

                            // Compute control derivatives for this vortex panel
                            let mut ctrl_derivs = Vec::new();
                            for &(ci, gain, xh, h_axis, sgn) in &active_ctrls {
                                let xh_abs = xh.abs();
                                // Share of the panel that moves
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
                                if frac > 1e-6 {
                                    // Positive TE-down deflection rotates normal forward (+chord) about +h_axis
                                    let deg_to_rad = PI / 180.0;
                                    let share = gain * sgn * frac;
                                    let d_norm = h_axis.cross(normal) * (share * deg_to_rad);
                                    let hinge_pt = le.lerp(te, xh_abs);
                                    ctrl_derivs.push(VortexControl {
                                        ctrl_idx: ci,
                                        d_normal_per_deg: d_norm,
                                        hinge_pt,
                                        hinge_axis: h_axis,
                                        share,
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
                        let c4 = le.lerp(te, 0.25);
                        let cdcl = match (s0.cdcl.or(surf.cdcl), s1.cdcl.or(surf.cdcl)) {
                            (Some(a), Some(b)) => Some(a.lerp(&b, tm)),
                            (a, b) => a.or(b),
                        };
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
                            te,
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
            let mut copies: Vec<(Option<f64>, &str)> = vec![(None, "")];
            if let Some(yd) = body.y_duplicate {
                copies.push((Some(yd), " (Ydup)"));
            }
            // the other half of a symmetric half model has its own copy of a
            // body beside the plane of symmetry
            if ac.iysym == SymFlag::Symmetric && apply_transforms_pt(Vec3::ZERO, &body.transforms).y.abs() > 1e-9 {
                copies.push((Some(0.0), " (image)"));
            }
            for (copy_y, suffix) in copies {
                let bi = body_names.len();
                body_names.push(format!("{}{suffix}", body.name));
                let x_min = body.profile.first().unwrap().0;
                let x_max = body.profile.last().unwrap().0;
                let x_span = (x_max - x_min).max(1e-9);
                let ts = avl_spacing(body.nbody, body.bspace);
                let prof_x: Vec<f64> = body.profile.iter().map(|p| p.0).collect();
                let prof_r: Vec<f64> = body.profile.iter().map(|p| p.1).collect();
                let rad_at = |x: f64| lerp_table(&prof_x, &prof_r, x);
                let height_at = |x: f64| if body.camber.len() == prof_x.len() { lerp_table(&prof_x, &body.camber, x) } else { 0.0 };
                for k in 0..body.nbody {
                    let x1_raw = x_min + ts[k] * x_span;
                    let x2_raw = x_min + ts[k + 1] * x_span;
                    let r1_raw = rad_at(x1_raw);
                    let r2_raw = rad_at(x2_raw);
                    let mut p1 = apply_transforms_pt(Vec3::new(x1_raw, 0.0, height_at(x1_raw)), &body.transforms);
                    let mut p2 = apply_transforms_pt(Vec3::new(x2_raw, 0.0, height_at(x2_raw)), &body.transforms);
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
    /// core regularization and `IYsym` / `IZsym` / `Zsym` image reflections.  The
    /// legs of a `NOWAKE` strip cancel behind it, where its circulations add up to zero.
    #[inline]
    pub fn horseshoe_velocity(&self, j: usize, p: Vec3, core: f64) -> Vec3 {
        let vj = &self.vortices[j];
        let mut v = pg_horseshoe(p, vj.va, vj.vb, core, self.beta_pg, true);
        // Y symmetry image (y -> -y)
        if self.iysym != SymFlag::None {
            let sy = self.iysym.sign();
            let pm = Vec3::new(p.x, -p.y, p.z);
            let vm = pg_horseshoe(pm, vj.va, vj.vb, core, self.beta_pg, true);
            // Reflecting a vortex across y=0 reverses circulation sense for symmetric flow (+1)
            // when mirrored velocity has y-component flipped: v_img = sy * (vm.x, -vm.y, vm.z)
            v += Vec3::new(sy * vm.x, -sy * vm.y, sy * vm.z);
        }
        // Z symmetry image (z -> 2*zsym - z)
        if self.izsym != SymFlag::None {
            let sz = self.izsym.sign();
            let pz = Vec3::new(p.x, p.y, 2.0 * self.zsym - p.z);
            let vz = pg_horseshoe(pz, vj.va, vj.vb, core, self.beta_pg, true);
            v += Vec3::new(sz * vz.x, sz * vz.y, -sz * vz.z);
            if self.iysym != SymFlag::None {
                let s = self.iysym.sign() * sz;
                let pyz = Vec3::new(p.x, -p.y, 2.0 * self.zsym - p.z);
                let vyz = pg_horseshoe(pyz, vj.va, vj.vb, core, self.beta_pg, true);
                v += Vec3::new(s * vyz.x, -s * vyz.y, -s * vyz.z);
            }
        }
        v
    }

    /// Velocity induced at `p` by all slender-body source+doublet segments for a
    /// given freestream `vinf` and rotation `omega` about `ref_xyz`.
    pub fn body_velocity(&self, p: Vec3, vinf: Vec3, omega: Vec3) -> Vec3 {
        let z_sym = (self.izsym != SymFlag::None).then_some((self.izsym.sign(), self.zsym));
        slender_body_velocity(&self.body_segs, self.ref_xyz, self.beta_pg, z_sym, p, vinf, omega, crate::avl::body::Inside::AsAtSide)
    }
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
        let te = le + Vec3::X * chord;
        let camber_pts = extract_camber(&sec.foil, foil_files);
        Self { le, te, chord, ainc_rad, camber_pts }
    }

    /// Camber line slope `dz/dx` at chord fraction `x in [0, 1]`: that of the
    /// parabola through three points at each point, linear in between.  The
    /// slopes of the straight pieces themselves would jump at every point.
    fn camber_slope(&self, x: f64) -> f64 {
        let p = &self.camber_pts;
        let n = p.len();
        if n < 2 {
            return 0.0;
        }
        let piece = |i: usize| (p[i + 1].1 - p[i].1) / (p[i + 1].0 - p[i].0);
        if n == 2 {
            return piece(0);
        }
        let slope = |i: usize| {
            let k = i.clamp(1, n - 2);
            let (a, b) = (p[k].0 - p[k - 1].0, p[k + 1].0 - p[k].0);
            let bend = (piece(k) - piece(k - 1)) / (a + b);
            piece(k - 1) + bend * (2.0 * p[i].0 - p[k - 1].0 - p[k].0)
        };
        let x = x.clamp(p[0].0, p[n - 1].0);
        let i = p.partition_point(|q| q.0 <= x).clamp(1, n - 1) - 1;
        let t = (x - p[i].0) / (p[i + 1].0 - p[i].0);
        slope(i) + t * (slope(i + 1) - slope(i))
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

/// Extract sorted `(x, z_camber)` on `[0, 1]` from a `SectionFoil`.
fn extract_camber(foil: &SectionFoil, files: &std::collections::BTreeMap<String, Vec<(f64, f64)>>) -> Vec<(f64, f64)> {
    let from_pts = |pts: &[(f64, f64)], x1: f64, x2: f64| {
        let xs: Vec<f64> = pts.iter().map(|p| p.0).collect();
        let zs: Vec<f64> = pts.iter().map(|p| p.1).collect();
        camber_from_foil_coords(&xs, &zs, x1, x2)
    };
    match foil {
        SectionFoil::Flat => Vec::new(),
        SectionFoil::Naca { code, x1, x2 } => Foil::naca(code).map(|f| camber_from_foil_coords(&f.x, &f.y, *x1, *x2)).unwrap_or_default(),
        SectionFoil::File { path, x1, x2 } => files.get(path).map(|p| from_pts(p, *x1, *x2)).unwrap_or_default(),
        SectionFoil::Coords { pts, x1, x2 } => from_pts(pts, *x1, *x2),
    }
}

fn camber_from_foil_coords(xs: &[f64], zs: &[f64], x1: f64, x2: f64) -> Vec<(f64, f64)> {
    if xs.len() < 4 {
        return Vec::new();
    }
    let min_x = xs.iter().copied().fold(f64::MAX, f64::min);
    let span = xs.iter().copied().fold(f64::MIN, f64::max) - min_x;
    if span < 1e-12 {
        return Vec::new();
    }
    let unit = Foil { name: String::new(), x: xs.iter().map(|x| (x - min_x) / span).collect(), y: zs.iter().map(|z| z / span).collect(), hinge: None, note: String::new(), recipe: None };
    // half way between the splined surfaces, as in AVL
    let (at, camber, _) = unit.camber_thickness(80);
    let lo = x1.clamp(0.0, 0.99);
    let hi = x2.clamp(lo + 1e-4, 1.0);
    // a part of an aerofoil fills the chord with its slopes unchanged
    if hi - lo > 0.999 {
        return at.into_iter().zip(camber).collect();
    }
    (0..=80)
        .map(|k| {
            let t = 0.5 * (1.0 - (PI * k as f64 / 80.0).cos());
            (t, unit.camber_at(lo + t * (hi - lo)) / (hi - lo))
        })
        .collect()
}
