//! Bidirectional bridge between `foiley_plane::Plane` and `foiley_avl::AvlAircraft`
//! so any Foiley / xflr5 / flow5 aircraft can be analysed directly in the full AVL 3.52 engine.

use crate::model::*;
use foiley_core::Vec3;
use foiley_plane::geom::Plane;
use foiley_plane::FoilDb;

/// Convert a Foiley `Plane` + `FoilDb` into an `AvlAircraft` ready for `AvlLattice::build`,
/// preserving wings, sections, dihedral, twist, airfoils, hinges/controls, fuselages as
/// slender `BODY` elements, and CoG / reference dimensions.
pub fn plane_to_avl(plane: &Plane, db: &FoilDb, mach: f64, ground_height: Option<f64>) -> AvlAircraft {
    let (sref, bref, cref) = plane.reference(true);
    let inr = plane.inertia(db);
    let ref_xyz = if inr.mass > 0.0 { inr.cog } else { Vec3::ZERO };
    let (izsym, zsym) = match ground_height {
        Some(h) => (SymFlag::Symmetric, -h),
        None => (SymFlag::None, 0.0),
    };

    let mut ac = AvlAircraft {
        name: plane.name.clone(),
        mach: mach.clamp(0.0, 0.99),
        iysym: SymFlag::None,
        izsym,
        zsym,
        sref: sref.max(1e-6),
        cref: cref.max(1e-6),
        bref: bref.max(1e-6),
        ref_xyz,
        cdp: 0.0,
        surfaces: Vec::new(),
        bodies: Vec::new(),
        foil_files: std::collections::BTreeMap::new(),
    };

    // Export all wing foils into `ac.foil_files` (Selig TE->LE->TE order from FoilShape)
    for name in plane.foil_names() {
        if let Some(sh) = db.shape(&name) {
            let mut pts = Vec::with_capacity(sh.xs.len() * 2);
            for i in (0..sh.xs.len()).rev() {
                pts.push((sh.xs[i], sh.upper[i]));
            }
            for i in 1..sh.xs.len() {
                pts.push((sh.xs[i], sh.lower[i]));
            }
            ac.foil_files.insert(name, pts);
        }
    }

    for (wi, wing) in plane.wings.iter().enumerate() {
        if wing.sections.len() < 2 {
            continue;
        }
        let frames = wing.frames(false);
        let nx = wing.sections[0].nx.max(1);
        let cspace = spacing_to_avl(wing.sections[0].xdist);
        let mut sections = Vec::with_capacity(wing.sections.len());
        let mut ctrl_name_base = match wing.kind {
            foiley_plane::WingKind::Elevator => "elevator",
            foiley_plane::WingKind::Fin => "rudder",
            foiley_plane::WingKind::Main => "aileron",
            foiley_plane::WingKind::Other => "flap",
        }
        .to_string();
        if wi > 0 && ctrl_name_base == "flap" {
            ctrl_name_base = format!("flap{wi}");
        }
        let sgn_dup = match wing.kind {
            foiley_plane::WingKind::Main => -1.0,
            _ => 1.0,
        };

        for (si, s) in wing.sections.iter().enumerate() {
            let fr = &frames[si];
            let le = fr.le();
            let foil_name = wing.foil(si, false).to_string();
            let foil = if ac.foil_files.contains_key(&foil_name) {
                SectionFoil::File { path: foil_name.clone(), x1: 0.0, x2: 1.0 }
            } else {
                SectionFoil::Flat
            };
            let mut controls = Vec::new();
            if let Some(sh) = db.shape(&foil_name) {
                if let Some((xh, _)) = sh.hinge {
                    if xh > 0.02 && xh < 0.98 {
                        controls.push(ControlSpec {
                            name: ctrl_name_base.clone(),
                            gain: 1.0,
                            x_hinge: xh,
                            hinge_vec: Vec3::ZERO,
                            sgn_dup,
                        });
                    }
                }
            }
            sections.push(AvlSection {
                xle: le.x,
                yle: le.y,
                zle: le.z,
                chord: s.chord,
                ainc_deg: s.twist + wing.ry,
                nspan: Some(s.ny.max(1)),
                sspace: Some(spacing_to_avl(s.ydist)),
                foil,
                claf: 1.0,
                cdcl: None,
                controls,
                designs: Vec::new(),
            });
        }
        let y_duplicate = if wing.two_sided { Some(wing.position.y) } else { None };
        ac.surfaces.push(AvlSurface {
            name: wing.name.clone(),
            nchord: nx,
            cspace,
            nspan: None,
            sspace: None,
            component: wi + 1,
            y_duplicate,
            transforms: Vec::new(),
            no_wake: false,
            no_albe: false,
            no_load: false,
            cdcl: None,
            sections,
        });
    }

    // Map fuselages to AVL slender `BODY` elements via `Fuse::section_cache()`
    for (fi, fuse) in plane.fuses.iter().enumerate() {
        let len = fuse.length();
        if len <= 1e-6 {
            continue;
        }
        let cache = fuse.section_cache();
        let x0 = fuse.position.x + fuse.frames.first().map(|f| f.x).unwrap_or(0.0);
        let n_pts = 20usize;
        let mut profile = Vec::with_capacity(n_pts + 1);
        for k in 0..=n_pts {
            let x = x0 + len * k as f64 / n_pts as f64;
            let r = cache.section_at(x).map(|(w, h, _)| (w * h).sqrt()).unwrap_or(0.0);
            profile.push((x, r));
        }
        ac.bodies.push(AvlBody {
            name: if fuse.name.is_empty() { format!("Body {}", fi + 1) } else { fuse.name.clone() },
            nbody: 16,
            bspace: 1.0,
            y_duplicate: None,
            transforms: Vec::new(),
            bfile: String::new(),
            profile,
        });
    }

    ac
}

/// Convert a Foiley `Plane` inertia into an AVL `MassModel`.
pub fn plane_to_mass(plane: &Plane, db: &FoilDb, rho: f64) -> MassModel {
    let inr = plane.inertia(db);
    let mut m = MassModel { density: rho, ..Default::default() };
    if inr.mass > 0.0 {
        m.items.push(MassItem {
            name: plane.name.clone(),
            mass: inr.mass,
            xyz: inr.cog,
            ixx: inr.ixx,
            iyy: inr.iyy,
            izz: inr.izz,
            ixy: 0.0,
            ixz: inr.ixz,
            iyz: 0.0,
        });
    }
    m
}

fn spacing_to_avl(sp: foiley_core::Spacing) -> f64 {
    match sp {
        foiley_core::Spacing::Uniform => 0.0,
        foiley_core::Spacing::Cosine => 1.0,
        foiley_core::Spacing::Sine => 2.0,
        foiley_core::Spacing::MinusSine => -2.0,
        foiley_core::Spacing::Tanh => 1.0,
    }
}
