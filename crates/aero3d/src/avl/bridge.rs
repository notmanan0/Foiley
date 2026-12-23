//! Bidirectional bridge between `crate::Plane` and `crate::avl::AvlAircraft`
//! so any Foiley / xflr5 / flow5 aircraft can be analysed directly in the full AVL 3.52 engine.

use crate::avl::model::*;
use foiley_core::Vec3;
use crate::geom::Plane;
use crate::FoilDb;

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
        ..Default::default()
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
        let nx = wing.sections[0].nx.max(1);
        let cspace = spacing_to_avl(wing.sections[0].xdist);
        let mut control = match wing.kind {
            crate::WingKind::Elevator => "elevator",
            crate::WingKind::Fin => "rudder",
            crate::WingKind::Main => "aileron",
            crate::WingKind::Other => "flap",
        }
        .to_string();
        if wi > 0 && control == "flap" {
            control = format!("flap{wi}");
        }
        let sgn_dup = if wing.kind == crate::WingKind::Main { -1.0 } else { 1.0 };
        // A mirrored wing is one duplicated surface, any other two-sided wing
        // two surfaces of one component.
        let mirrored = wing.halves_mirror();
        let sides: &[bool] = if mirrored { &[false] } else { wing.sides() };
        for &left in sides {
            let frames = wing.frames(left);
            let n = wing.sections.len();
            let section = |si: usize| {
                let s = &wing.sections[si];
                // listed from left to right; the strips of an entry reach to the next one
                let strips = if left { &wing.sections[si.saturating_sub(1)] } else { s };
                let sspace = spacing_to_avl(strips.ydist);
                let fr = &frames[si];
                let le = fr.le();
                let foil_name = wing.foil(si, left).to_string();
                let mut controls = Vec::new();
                if let Some((xh, _)) = db.shape(&foil_name).and_then(|sh| sh.hinge) {
                    if xh > 0.02 && xh < 0.98 {
                        let gain = if left && wing.two_sided { sgn_dup } else { 1.0 };
                        controls.push(ControlSpec { name: control.clone(), gain, x_hinge: xh, hinge_vec: Vec3::ZERO, sgn_dup });
                    }
                }
                AvlSection {
                    xle: le.x,
                    yle: le.y,
                    zle: le.z,
                    chord: s.chord,
                    ainc_deg: wing.incidence(si, fr),
                    nspan: Some(strips.ny.max(1)),
                    // one-ended spacings run the other way on the left half
                    sspace: Some(if left && sspace.abs() == 2.0 { -sspace } else { sspace }),
                    foil: if ac.foil_files.contains_key(&foil_name) { SectionFoil::File { path: foil_name, x1: 0.0, x2: 1.0 } } else { SectionFoil::Flat },
                    claf: 1.0,
                    cdcl: None,
                    controls,
                    designs: Vec::new(),
                }
            };
            let sections: Vec<AvlSection> = if left { (0..n).rev().map(section).collect() } else { (0..n).map(section).collect() };
            ac.surfaces.push(AvlSurface {
                name: wing.name.clone(),
                nchord: nx,
                cspace,
                nspan: None,
                sspace: None,
                component: wi + 1,
                y_duplicate: mirrored.then_some(wing.position.y),
                transforms: Vec::new(),
                no_wake: false,
                no_albe: false,
                no_load: false,
                cdcl: None,
                sections,
            });
        }
    }

    for (fi, fuse) in plane.fuses.iter().enumerate() {
        if fuse.length() <= 1e-6 {
            continue;
        }
        let stations = fuse.axis_stations(20);
        // an AVL body is straight: put it at the height of its thickest section
        let axis = stations.iter().max_by(|a, b| a.1.total_cmp(&b.1)).map_or(Vec3::ZERO, |s| s.0);
        let profile = stations.iter().map(|(p, r)| (p.x, *r)).collect();
        ac.bodies.push(AvlBody {
            name: if fuse.name.is_empty() { format!("Body {}", fi + 1) } else { fuse.name.clone() },
            nbody: 16,
            bspace: 1.0,
            y_duplicate: None,
            transforms: vec![SurfaceTransform::Translate(Vec3::new(0.0, axis.y, axis.z))],
            bfile: String::new(),
            profile,
            camber: Vec::new(),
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
            ixy: inr.ixy,
            ixz: inr.ixz,
            iyz: inr.iyz,
        });
    }
    m
}

fn spacing_to_avl(sp: foiley_core::Spacing) -> f64 {
    match sp {
        foiley_core::Spacing::Uniform => 0.0,
        foiley_core::Spacing::Cosine | foiley_core::Spacing::Tanh => 1.0,
        foiley_core::Spacing::Sine => -2.0,
        foiley_core::Spacing::MinusSine => 2.0,
    }
}
