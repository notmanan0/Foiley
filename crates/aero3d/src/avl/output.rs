//! AVL 3.52 formatted text report writers:
//! `FT` (total forces), `FN` (surface forces), `FS` (strip forces), `FE` (element forces),
//! `FB` (body forces), `ST` (stability derivatives), `SB` (body-axis derivatives),
//! `HM` (hinge moments), `VM` (shear & bending), `EIG` (eigenvalues), `SYS` (state matrices).

use crate::avl::dynamics::AvlDynamics;
use crate::avl::oper::AvlDerivatives;
use crate::avl::solver::{AvlSolution, AvlSystem};
use std::fmt::Write;

/// Format `FT` (Total Forces) matching AVL 3.52 layout.
pub fn format_ft(sys: &AvlSystem, sol: &AvlSolution) -> String {
    let lat = &sys.lat;
    let mut s = String::new();
    let _ = writeln!(s, " ---------------------------------------------------------------");
    let _ = writeln!(s, " Vortex Lattice Output -- Total Forces");
    let _ = writeln!(s, " Configuration: {}", lat.name);
    let _ = writeln!(s, "  Sref = {:11.5}   Cref = {:11.5}   Bref = {:11.5}", lat.sref, lat.cref, lat.bref);
    let _ = writeln!(s, "  Xref = {:11.5}   Yref = {:11.5}   Zref = {:11.5}", lat.ref_xyz.x, lat.ref_xyz.y, lat.ref_xyz.z);
    // the primed rates are about the stability axes
    let (sa, ca) = sol.alpha_deg.to_radians().sin_cos();
    let (p, r) = (sol.pb2v * ca - sol.rb2v * sa, sol.pb2v * sa + sol.rb2v * ca);
    let _ = writeln!(s, "  Alpha = {:9.5}  pb/2V = {:10.5}  p'b/2V = {:10.5}", sol.alpha_deg, p, sol.pb2v);
    let _ = writeln!(s, "  Beta  = {:9.5}  qc/2V = {:10.5}", sol.beta_deg, sol.qc2v);
    let _ = writeln!(s, "  Mach  = {:9.5}  rb/2V = {:10.5}  r'b/2V = {:10.5}", sol.mach, r, sol.rb2v);
    let _ = writeln!(s, "  CXtot = {:10.5}  Cltot = {:10.5}  Cl'tot = {:10.5}", sol.cx, sol.cl_body, sol.cl_mom);
    let _ = writeln!(s, "  CYtot = {:10.5}  Cmtot = {:10.5}", sol.cy, sol.cm_mom);
    let _ = writeln!(s, "  CZtot = {:10.5}  Cntot = {:10.5}  Cn'tot = {:10.5}", sol.cz, sol.cn_body, sol.cn_mom);
    let _ = writeln!(s, "  CLtot = {:10.5}", sol.cl);
    let _ = writeln!(s, "  CDtot = {:10.5}", sol.cd);
    let _ = writeln!(s, "  CDvis = {:10.5}  CDind = {:10.5}", sol.cdv, sol.cdi);
    let _ = writeln!(s, "  CLff  = {:10.5}  CDff  = {:10.5}", sol.cl_ff, sol.cd_ff);
    let _ = writeln!(s, "  CYff  = {:10.5}  e     = {:10.5}", sol.cy_ff, sol.oswald_e);
    for (name, val) in &sol.controls {
        let _ = writeln!(s, "  {name:<16} = {:10.5}", val);
    }
    let _ = writeln!(s, " ---------------------------------------------------------------");
    s
}

/// Format `FN` (Surface Forces).
pub fn format_fn(sol: &AvlSolution) -> String {
    let mut s = String::new();
    let _ = writeln!(s, " Surface Forces (referred to Sref, Cref, Bref about Xref,Yref,Zref)");
    let _ = writeln!(s, "  n      Area        CL        CD        Cm        CY        Cn        Cl   Name");
    for (i, sf) in sol.surfaces.iter().enumerate() {
        let _ = writeln!(
            s,
            " {:2} {:9.4} {:9.5} {:9.5} {:9.5} {:9.5} {:9.5} {:9.5}   {}",
            i + 1, sf.area, sf.cl, sf.cd, sf.cm, sf.cy, sf.cn_mom, sf.cl_mom, sf.name
        );
    }
    s
}

/// Format `FS` (Strip Forces).
pub fn format_fs(sol: &AvlSolution) -> String {
    let mut s = String::new();
    let _ = writeln!(s, " Strip Forces");
    let _ = writeln!(s, "  j     Yle       Chord     Area     c cl      ai        cl        cd       cdv     cm_c/4");
    for (j, st) in sol.strips.iter().enumerate() {
        let _ = writeln!(
            s,
            " {:3} {:9.4} {:9.4} {:9.4} {:9.4} {:9.4} {:9.5} {:9.5} {:9.5} {:9.5}",
            j + 1, st.y, st.chord, st.area, st.c_cl, st.ai_deg, st.cl, st.cd, st.cdv, st.cm_c4
        );
    }
    s
}

/// Format `FE` (Element Forces).
pub fn format_fe(sol: &AvlSolution) -> String {
    let mut s = String::new();
    let _ = writeln!(s, " Vortex Element Forces");
    let _ = writeln!(s, "    I        X           Y           Z          DX        Slope        dCp");
    for (i, e) in sol.elements.iter().enumerate() {
        let _ = writeln!(s, " {:4} {:11.5} {:11.5} {:11.5} {:11.5} {:11.5} {:11.5}", i + 1, e.x, e.y, e.z, e.dx, e.slope, e.dcp);
    }
    s
}

/// Format `FB` (Body Forces).
pub fn format_fb(sol: &AvlSolution) -> String {
    let mut s = String::new();
    let _ = writeln!(s, " Body Forces");
    let _ = writeln!(s, "  Ib     Length    Volume       CL        CD        CY        Cm        Cn   Name");
    for (i, b) in sol.bodies.iter().enumerate() {
        let _ = writeln!(s, " {:3} {:9.4} {:9.4} {:9.5} {:9.5} {:9.5} {:9.5} {:9.5}   {}", i + 1, b.length, b.volume, b.cl, b.cd, b.cy, b.cm, b.cn, b.name);
    }
    s
}

/// Format `ST` (Stability-Axis Derivatives).
pub fn format_st(d: &AvlDerivatives) -> String {
    let mut s = String::new();
    let _ = writeln!(s, " Stability-axis derivatives...");
    let _ = writeln!(s, "  CLa = {:11.6}    CLb = {:11.6}", d.cla, d.clb_l);
    let _ = writeln!(s, "  CYa = {:11.6}    CYb = {:11.6}", d.cya, d.cyb);
    let _ = writeln!(s, "  Cla = {:11.6}    Clb = {:11.6}", d.cl_a, d.clb);
    let _ = writeln!(s, "  Cma = {:11.6}    Cmb = {:11.6}", d.cma, d.cmb);
    let _ = writeln!(s, "  Cna = {:11.6}    Cnb = {:11.6}", d.cna, d.cnb);
    let _ = writeln!(s, "  CLp = {:11.6}    CLq = {:11.6}    CLr = {:11.6}", d.clp_l, d.clq, d.clr_l);
    let _ = writeln!(s, "  CYp = {:11.6}    CYq = {:11.6}    CYr = {:11.6}", d.cyp, d.cyq, d.cyr);
    let _ = writeln!(s, "  Clp = {:11.6}    Clq = {:11.6}    Clr = {:11.6}", d.clp, d.cl_q, d.clr);
    let _ = writeln!(s, "  Cmp = {:11.6}    Cmq = {:11.6}    Cmr = {:11.6}", d.cmp, d.cmq, d.cmr);
    let _ = writeln!(s, "  Cnp = {:11.6}    Cnq = {:11.6}    Cnr = {:11.6}", d.cnp, d.cnq, d.cnr);
    for (i, c) in d.control_derivs.iter().enumerate() {
        let k = i + 1;
        let _ = writeln!(
            s,
            "  Control d{k} ({}) : CLd={:10.6} CYd={:10.6} Cld={:10.6} Cmd={:10.6} Cnd={:10.6} CDffd={:10.6} ed={:10.6}",
            c.name, c.cl, c.cy, c.cl_mom, c.cm_mom, c.cn_mom, c.cd_ff, c.oswald_e
        );
    }
    for (i, g) in d.design_derivs.iter().enumerate() {
        let k = i + 1;
        let _ = writeln!(
            s,
            "  Design  g{k} ({}) : CLg={:10.6} CYg={:10.6} Clg={:10.6} Cmg={:10.6} Cng={:10.6}",
            g.name, g.cl, g.cy, g.cl_mom, g.cm_mom, g.cn_mom
        );
    }
    let _ = writeln!(s, "  Neutral point  Xnp = {:11.6}", d.x_np);
    let _ = writeln!(s, "  Clb Cnr / Clr Cnb  = {:11.6}", d.spiral_param);
    s
}

/// Format `SB` (Body-Axis Derivatives).
pub fn format_sb(d: &AvlDerivatives) -> String {
    let mut s = String::new();
    let _ = writeln!(s, " Body-axis derivatives (w.r.t. u/V, v/V, w/V, pb/2V, qc/2V, rb/2V)");
    let labels = ["CX", "CY", "CZ", "Cl", "Cm", "Cn"];
    for (i, lbl) in labels.iter().enumerate() {
        let r = d.body_derivs[i];
        let _ = writeln!(s, "  {lbl}: {:11.6} {:11.6} {:11.6} {:11.6} {:11.6} {:11.6}", r[0], r[1], r[2], r[3], r[4], r[5]);
    }
    s
}

/// Format `HM` (Control Surface Hinge Moments).
pub fn format_hm(sol: &AvlSolution) -> String {
    let mut s = String::new();
    let _ = writeln!(s, " Control Hinge Moments");
    let _ = writeln!(s, "  Control            Chinge");
    for hm in &sol.hinge_moments {
        let _ = writeln!(s, "  {:<16} {:12.6}", hm.name, hm.c_hinge);
    }
    s
}

/// Format `VM` (Spanwise Shear Force, Bending Moment & Torsion).
pub fn format_vm(sol: &AvlSolution) -> String {
    let mut s = String::new();
    let _ = writeln!(s, " Shear and Bending Moment Distributions");
    let _ = writeln!(s, "  Surf    Y (Lunit) Vz/(q*S)      Mx/(q*S*B)    My/(q*S*C)");
    for st in &sol.strips {
        let _ = writeln!(s, "  {:4} {:9.4} {:13.6} {:13.6} {:13.6}", st.surface + 1, st.y, st.shear_z, st.bend_x, st.torsion_y);
    }
    s
}

/// Format `EIG` (Dynamic Eigenmodes).
pub fn format_eig(dyn_sys: &AvlDynamics) -> String {
    let mut s = String::new();
    let _ = writeln!(s, " Eigenvalues (8-state dynamic core)");
    let _ = writeln!(s, "  #      sigma (1/s)    omega (rad/s)    freq (Hz)     zeta    T (s)    Mode");
    for (i, m) in dyn_sys.modes.iter().enumerate() {
        let per = m.period_s.map(|t| format!("{t:7.3}")).unwrap_or_else(|| "    ---".into());
        let _ = writeln!(
            s,
            " {:2}   {:12.5}   {:12.5}   {:10.4}   {:7.4}  {per}   {}",
            i + 1, m.re, m.im, m.frequency_hz, m.damping_ratio, m.label
        );
    }
    s
}

/// Format `SYS` (12-state A and B matrices).
pub fn format_sys(dyn_sys: &AvlDynamics) -> String {
    let mut s = String::new();
    let _ = writeln!(s, " System State Matrix A (12x12: u w q theta v p r phi x y z psi)");
    for row in &dyn_sys.a_12 {
        for &v in row {
            let _ = write!(s, " {:10.4}", v);
        }
        let _ = writeln!(s);
    }
    if !dyn_sys.b_12.is_empty() {
        let _ = writeln!(s, " Control Matrix B (12x{} : {})", dyn_sys.b_12.len(), dyn_sys.control_names.join(", "));
        for r in 0..12 {
            for col in &dyn_sys.b_12 {
                let _ = write!(s, " {:10.4}", col[r]);
            }
            let _ = writeln!(s);
        }
    }
    s
}
