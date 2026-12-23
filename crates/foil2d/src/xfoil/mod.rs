//! Main XFoil solver state (port of XFOIL.INC) and top-level aerodynamic
//! routines (MRCL, COMSET, CPCALC, CLCALC, CDCALC, TECALC, SPECAL, SPECCL,
//! VISCAL).
//!
//! Arrays are 1-based (index 0 unused) to mirror the Fortran exactly.

mod oper;

pub use oper::*;

use crate::blsys::BlSys;

/// Numerical conventions for wake discretization, reported pressure drag
/// and NACA seed count.  Foiley runs 6.99; `Xfoil697` exists only so the
/// regression tests can keep comparing against the 6.97 Fortran.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum SolverVersion {
    Xfoil697,
    #[default]
    Xfoil699,
}

pub const IQX: usize = 370;
pub const IWX: usize = IQX / 8 + 2;
pub const IBX: usize = 4 * IQX;
pub const IZX: usize = IQX + IWX;
pub const IVX: usize = IQX / 2 + IWX + 50;

pub const PI: f64 = std::f64::consts::PI;
pub const HOPI: f64 = 0.5 / PI;
pub const QOPI: f64 = 0.25 / PI;
pub const DTOR: f64 = PI / 180.0;

/// Row-major dense matrix with 1-based indexing helpers.
#[derive(Clone, Debug, Default)]
pub struct Mat {
    pub nr: usize,
    pub nc: usize,
    pub ld: usize,
    pub d: Vec<f64>,
}

impl Mat {
    pub fn new(nr: usize, nc: usize) -> Self {
        let ld = nc + 1;
        Mat { nr, nc, ld, d: vec![0.0; (nr + 1) * ld] }
    }
    #[inline(always)]
    pub fn at(&self, i: usize, j: usize) -> f64 {
        unsafe { *self.d.get_unchecked(i * self.ld + j) }
    }
    #[inline(always)]
    pub fn set(&mut self, i: usize, j: usize, v: f64) {
        let ld = self.ld;
        unsafe { *self.d.get_unchecked_mut(i * ld + j) = v }
    }
    #[inline(always)]
    pub fn row(&self, i: usize) -> &[f64] {
        &self.d[i * self.ld..(i + 1) * self.ld]
    }
    #[inline(always)]
    pub fn row_mut(&mut self, i: usize) -> &mut [f64] {
        let ld = self.ld;
        &mut self.d[i * ld..(i + 1) * ld]
    }
    pub fn ensure(&mut self, nr: usize, nc: usize) {
        if self.nr != nr || self.nc != nc {
            *self = Mat::new(nr, nc);
        }
    }
}

/// Outputs of PSILIN / PSWLIN (were in COMMON in Fortran).
#[derive(Clone, Debug)]
pub struct PsiOut {
    pub psi: f64,
    pub psi_ni: f64,
    pub qtan1: f64,
    pub qtan2: f64,
    pub z_qinf: f64,
    pub z_alfa: f64,
    pub z_qdof0: f64,
    pub z_qdof1: f64,
    pub z_qdof2: f64,
    pub z_qdof3: f64,
    pub dzdg: Vec<f64>,
    pub dzdn: Vec<f64>,
    pub dqdg: Vec<f64>,
    pub dzdm: Vec<f64>,
    pub dqdm: Vec<f64>,
}

impl PsiOut {
    pub fn new() -> Self {
        PsiOut {
            psi: 0.0,
            psi_ni: 0.0,
            qtan1: 0.0,
            qtan2: 0.0,
            z_qinf: 0.0,
            z_alfa: 0.0,
            z_qdof0: 0.0,
            z_qdof1: 0.0,
            z_qdof2: 0.0,
            z_qdof3: 0.0,
            dzdg: vec![0.0; IZX + 2],
            dzdn: vec![0.0; IZX + 2],
            dqdg: vec![0.0; IZX + 2],
            dzdm: vec![0.0; IZX + 2],
            dqdm: vec![0.0; IZX + 2],
        }
    }
}

impl Default for PsiOut {
    fn default() -> Self {
        Self::new()
    }
}

fn v(n: usize) -> Vec<f64> {
    vec![0.0; n + 1]
}
fn v3(n: usize) -> [Vec<f64>; 3] {
    [v(n), v(n), v(n)]
}

/// Complete solver state.
#[derive(Clone, Debug)]
pub struct XFoil {
    /// wake packets shared with other engines on this geometry (fixed-speed meshes)
    pub wake_cache: Option<std::sync::Arc<crate::wake_cache::WakeCache>>,
    /// give up a Newton iteration that has stopped converging (library
    /// analyses, not script mode or `FOILEY_EXACT=1`); see [`Stall`]
    pub stall: Option<crate::wake_cache::Stall>,
    /// checked at every Newton iteration
    pub cancel: foiley_core::Progress,
    pub solver_version: SolverVersion,
    pub name: String,
    pub prefix: String,
    pub ispars: String,

    // current (paneled) airfoil + wake
    pub n: usize,
    pub nw: usize,
    pub x: Vec<f64>,
    pub y: Vec<f64>,
    pub xp: Vec<f64>,
    pub yp: Vec<f64>,
    pub s: Vec<f64>,
    pub nx: Vec<f64>,
    pub ny: Vec<f64>,
    pub apanel: Vec<f64>,
    pub sle: f64,
    pub xle: f64,
    pub yle: f64,
    pub xte: f64,
    pub yte: f64,
    pub chord: f64,
    pub wgap: Vec<f64>,
    pub waklen: f64,

    // vorticity / sources
    pub gam: Vec<f64>,
    pub gamu: [Vec<f64>; 3],
    pub gam_a: Vec<f64>,
    pub sig: Vec<f64>,
    pub sst: f64,
    pub sst_go: f64,
    pub sst_gp: f64,
    pub gamte: f64,
    pub sigte: f64,
    pub dste: f64,
    pub ante: f64,
    pub aste: f64,
    pub sharp: bool,

    pub qinv: Vec<f64>,
    pub qvis: Vec<f64>,
    pub cpi: Vec<f64>,
    pub cpv: Vec<f64>,
    pub qinvu: [Vec<f64>; 3],
    pub qinv_a: Vec<f64>,

    // influence matrices
    pub aij: Mat,
    pub aijpiv: Vec<usize>,
    /// BIJ stored column-major: column j is bijc[j*(ldb)..], rows 1..=n+1
    pub bijc: Vec<f64>,
    pub ldb: usize,
    pub cij: Mat,
    pub dij: Mat,

    // operating point
    pub adeg: f64,
    pub alfa: f64,
    pub awake: f64,
    pub avisc: f64,
    pub mvisc: f64,
    pub xcmref: f64,
    pub ycmref: f64,
    pub cl: f64,
    pub cm: f64,
    pub cd: f64,
    pub cdp: f64,
    pub cdf: f64,
    pub cl_alf: f64,
    pub cl_msq: f64,
    pub psio: f64,
    pub cosa: f64,
    pub sina: f64,
    pub qinf: f64,
    pub gamma: f64,
    pub gamm1: f64,
    pub minf1: f64,
    pub minf: f64,
    pub minf_cl: f64,
    pub tklam: f64,
    pub tkl_msq: f64,
    pub cpstar: f64,
    pub qstar: f64,
    pub cpmn: f64,
    pub cpmni: f64,
    pub cpmnv: f64,
    pub xcpmni: f64,
    pub xcpmnv: f64,
    pub clspec: f64,

    // paneling parameters
    pub npan: usize,
    pub cvpar: f64,
    pub cterat: f64,
    pub ctrrat: f64,
    pub xsref1: f64,
    pub xsref2: f64,
    pub xpref1: f64,
    pub xpref2: f64,

    // flags
    pub lgamu: bool,
    pub lqinu: bool,
    pub lvisc: bool,
    pub lalfa: bool,
    pub lwake: bool,
    pub lpacc: bool,
    pub lblini: bool,
    pub lipan: bool,
    pub lqaij: bool,
    pub ladij: bool,
    pub lwdij: bool,
    pub lvconv: bool,
    /// Newton iterations taken by the last `viscal` call (its `iter` count)
    pub viscal_iters: usize,
    pub lclock: bool,
    pub lnorm: bool,
    pub lbflap: bool,
    pub lflap: bool,
    pub lgsame: bool,
    pub lscini: bool,
    pub lqspec: bool,

    pub retyp: i32,
    pub matyp: i32,
    pub itmax: usize,
    pub nseqex: usize,
    pub kdelim: i32,
    pub idamp: i32,

    // buffer airfoil
    pub nb: usize,
    pub xb: Vec<f64>,
    pub yb: Vec<f64>,
    pub xbp: Vec<f64>,
    pub ybp: Vec<f64>,
    pub sb: Vec<f64>,
    pub xbf: f64,
    pub ybf: f64,
    pub xof: f64,
    pub yof: f64,
    pub hmom: f64,
    pub hfx: f64,
    pub hfy: f64,
    pub sble: f64,
    pub chordb: f64,
    pub areab: f64,
    pub radble: f64,
    pub angbte: f64,
    pub ei11ba: f64,
    pub ei22ba: f64,
    pub apx1ba: f64,
    pub apx2ba: f64,
    pub ei11bt: f64,
    pub ei22bt: f64,
    pub apx1bt: f64,
    pub apx2bt: f64,
    pub thickb: f64,
    pub cambrb: f64,

    // boundary layer
    pub xssi: [Vec<f64>; 3],
    pub uedg: [Vec<f64>; 3],
    pub uinv: [Vec<f64>; 3],
    pub mass: [Vec<f64>; 3],
    pub thet: [Vec<f64>; 3],
    pub dstr: [Vec<f64>; 3],
    pub ctau: [Vec<f64>; 3],
    pub delt: [Vec<f64>; 3],
    pub tstr: [Vec<f64>; 3],
    pub tau: [Vec<f64>; 3],
    pub dis: [Vec<f64>; 3],
    pub ctq: [Vec<f64>; 3],
    pub vti: [Vec<f64>; 3],
    pub uinv_a: [Vec<f64>; 3],
    pub reinf1: f64,
    pub reinf: f64,
    pub reinf_cl: f64,
    /// Top Ncrit; also used on the bottom unless overridden.
    pub acrit: f64,
    pub acrit_bot: Option<f64>,
    /// Fractional surface panel indices of transition (TINDEX).
    pub tindex: [f64; 3],
    pub xstrip: [f64; 3],
    pub xoctr: [f64; 3],
    pub xssitr: [f64; 3],
    pub iblte: [usize; 3],
    pub nbl: [usize; 3],
    pub ipan: [Vec<usize>; 3],
    pub isys: [Vec<usize>; 3],
    pub nsys: usize,
    pub itran: [usize; 3],
    pub ist: usize,
    pub tforce: [bool; 3],
    pub rmsbl: f64,
    pub rmxbl: f64,
    pub rlx: f64,
    pub vaccel: f64,
    pub imxbl: usize,
    pub ismxbl: usize,
    pub vmxbl: char,

    // Newton system
    pub va: Vec<[[f64; 2]; 3]>,
    pub vb: Vec<[[f64; 2]; 3]>,
    pub vdel: Vec<[[f64; 2]; 3]>,
    /// VM(k,l,iv) stored at ((iv*3 + k)*ldm + l), k 0-based, l/iv 1-based
    pub vm: Vec<f64>,
    pub ldm: usize,
    pub vz: [[f64; 2]; 3],
    /// mass influence matrix M[iv][jv] (ld = ldm)
    pub uem: Vec<f64>,
    pub stcoef: Vec<crate::bl::StCoef>,

    pub bl: BlSys,

    // QDES-related arrays used by PSILIN (geolin)
    pub qf0: Vec<f64>,
    pub qf1: Vec<f64>,
    pub qf2: Vec<f64>,
    pub qf3: Vec<f64>,

    /// print iteration info to stdout
    pub verbose: bool,
    /// allow rayon parallelism inside a single solve (QDCALC, GGCALC)
    pub par_inner: bool,
    /// wake QINVU values are current (set by XYWAKE/QWCALC, cleared by GGCALC)
    pub qw_valid: bool,
    /// scratch for psilin results
    pub pso: PsiOut,
}

impl Default for XFoil {
    fn default() -> Self {
        Self::new()
    }
}

impl XFoil {
    pub fn ncrit(&self, side: usize) -> f64 {
        if side == 2 { self.acrit_bot.unwrap_or(self.acrit) } else { self.acrit }
    }

    /// VPAR WAKE: changing the wake length invalidates the wake trajectory
    /// and every BL mapping built on it.
    pub fn set_wake_length(&mut self, length: f64) {
        self.waklen = length;
        self.lwake = false;
        self.lblini = false;
        self.lvconv = false;
        self.lipan = false;
        self.lwdij = false;
    }

    pub fn new() -> Self {
        let mut xf = XFoil {
            wake_cache: None,
            stall: None,
            cancel: foiley_core::Progress::none(),
            solver_version: SolverVersion::default(),
            name: String::new(),
            prefix: String::new(),
            ispars: " -2.0  3.0  -2.5  3.5".to_string(),
            n: 0,
            nw: 0,
            x: v(IZX),
            y: v(IZX),
            xp: v(IZX),
            yp: v(IZX),
            s: v(IZX),
            nx: v(IZX),
            ny: v(IZX),
            apanel: v(IZX),
            sle: 0.0,
            xle: 0.0,
            yle: 0.0,
            xte: 0.0,
            yte: 0.0,
            chord: 0.0,
            wgap: v(IWX),
            waklen: 1.0,
            gam: v(IQX),
            gamu: v3(IQX),
            gam_a: v(IQX),
            sig: v(IZX),
            sst: 0.0,
            sst_go: 0.0,
            sst_gp: 0.0,
            gamte: 0.0,
            sigte: 0.0,
            dste: 0.0,
            ante: 0.0,
            aste: 0.0,
            sharp: false,
            qinv: v(IZX),
            qvis: v(IZX),
            cpi: v(IZX),
            cpv: v(IZX),
            qinvu: v3(IZX),
            qinv_a: v(IZX),
            aij: Mat::default(),
            aijpiv: vec![0; IQX + 2],
            bijc: Vec::new(),
            ldb: 0,
            cij: Mat::default(),
            dij: Mat::default(),
            adeg: 0.0,
            alfa: 0.0,
            awake: 0.0,
            avisc: 0.0,
            mvisc: 0.0,
            xcmref: 0.25,
            ycmref: 0.0,
            cl: 0.0,
            cm: 0.0,
            cd: 0.0,
            cdp: 0.0,
            cdf: 0.0,
            cl_alf: 0.0,
            cl_msq: 0.0,
            psio: 0.0,
            cosa: 1.0,
            sina: 0.0,
            qinf: 1.0,
            gamma: 1.4,
            gamm1: 0.4,
            minf1: 0.0,
            minf: 0.0,
            minf_cl: 0.0,
            tklam: 0.0,
            tkl_msq: 0.0,
            cpstar: 0.0,
            qstar: 0.0,
            cpmn: 0.0,
            cpmni: 0.0,
            cpmnv: 0.0,
            xcpmni: 0.0,
            xcpmnv: 0.0,
            clspec: 0.0,
            npan: 160,
            cvpar: 1.0,
            cterat: 0.15,
            ctrrat: 0.2,
            xsref1: 1.0,
            xsref2: 1.0,
            xpref1: 1.0,
            xpref2: 1.0,
            lgamu: false,
            lqinu: false,
            lvisc: false,
            lalfa: false,
            lwake: false,
            lpacc: false,
            lblini: false,
            lipan: false,
            lqaij: false,
            ladij: false,
            lwdij: false,
            lvconv: false,
            viscal_iters: 0,
            lclock: false,
            lnorm: false,
            lbflap: false,
            lflap: false,
            lgsame: false,
            lscini: false,
            lqspec: false,
            retyp: 1,
            matyp: 1,
            itmax: 20,
            nseqex: 4,
            kdelim: 0,
            idamp: 0,
            nb: 0,
            xb: v(IBX),
            yb: v(IBX),
            xbp: v(IBX),
            ybp: v(IBX),
            sb: v(IBX),
            xbf: 0.0,
            ybf: 0.0,
            xof: 0.0,
            yof: 0.0,
            hmom: 0.0,
            hfx: 0.0,
            hfy: 0.0,
            sble: 0.0,
            chordb: 0.0,
            areab: 0.0,
            radble: 0.0,
            angbte: 0.0,
            ei11ba: 0.0,
            ei22ba: 0.0,
            apx1ba: 0.0,
            apx2ba: 0.0,
            ei11bt: 0.0,
            ei22bt: 0.0,
            apx1bt: 0.0,
            apx2bt: 0.0,
            thickb: 0.0,
            cambrb: 0.0,
            xssi: v3(IVX),
            uedg: v3(IVX),
            uinv: v3(IVX),
            mass: v3(IVX),
            thet: v3(IVX),
            dstr: v3(IVX),
            ctau: v3(IVX),
            delt: v3(IVX),
            tstr: v3(IVX),
            tau: v3(IVX),
            dis: v3(IVX),
            ctq: v3(IVX),
            vti: v3(IVX),
            uinv_a: v3(IVX),
            reinf1: 0.0,
            reinf: 0.0,
            reinf_cl: 0.0,
            acrit: 9.0,
            acrit_bot: None,
            tindex: [0.0; 3],
            xstrip: [0.0, 1.0, 1.0],
            xoctr: [0.0, 1.0, 1.0],
            xssitr: [0.0; 3],
            iblte: [0; 3],
            nbl: [0; 3],
            ipan: [vec![0; IVX + 1], vec![0; IVX + 1], vec![0; IVX + 1]],
            isys: [vec![0; IVX + 1], vec![0; IVX + 1], vec![0; IVX + 1]],
            nsys: 0,
            itran: [0; 3],
            ist: 0,
            tforce: [false; 3],
            rmsbl: 0.0,
            rmxbl: 0.0,
            rlx: 1.0,
            vaccel: 0.01,
            imxbl: 0,
            ismxbl: 0,
            vmxbl: ' ',
            va: Vec::new(),
            vb: Vec::new(),
            vdel: Vec::new(),
            vm: Vec::new(),
            ldm: 0,
            vz: [[0.0; 2]; 3],
            uem: Vec::new(),
            stcoef: Vec::new(),
            bl: BlSys::new(),
            qf0: v(IQX),
            qf1: v(IQX),
            qf2: v(IQX),
            qf3: v(IQX),
            verbose: false,
            par_inner: true,
            qw_valid: false,
            pso: PsiOut::new(),
        };
        let mut r = 0.0;
        xf.mrcl(1.0, &mut r);
        xf.comset();
        xf
    }
}

impl XFoil {
    /// Extract the wake data after XYWAKE/QWCALC/QDCALC have run.
    pub fn wake_pack(&self) -> WakePack {
        #[cfg(feature = "phase-timing")]
        let _timer = crate::phase_timing::enter(crate::phase_timing::Phase::Pack);
        let (n, nw) = (self.n, self.nw);
        let r = n + 1..=n + nw;
        WakePack {
            alfa: self.awake,
            nw,
            n,
            x: self.x[r.clone()].to_vec(),
            y: self.y[r.clone()].to_vec(),
            s: self.s[r.clone()].to_vec(),
            nx: self.nx[r.clone()].to_vec(),
            ny: self.ny[r.clone()].to_vec(),
            apanel: self.apanel[r.clone()].to_vec(),
            q1: self.qinvu[1][r.clone()].to_vec(),
            q2: self.qinvu[2][r].to_vec(),
            dij: self.dij.clone(),
        }
    }

    /// Install precomputed wake data (bit-identical to computing it here).
    pub fn install_wake(&mut self, p: WakePack) {
        #[cfg(feature = "phase-timing")]
        let _timer = crate::phase_timing::enter(crate::phase_timing::Phase::Pack);
        let (n, nw) = (p.n, p.nw);
        debug_assert_eq!(n, self.n);
        self.nw = nw;
        self.x[n + 1..=n + nw].copy_from_slice(&p.x);
        self.y[n + 1..=n + nw].copy_from_slice(&p.y);
        self.s[n + 1..=n + nw].copy_from_slice(&p.s);
        self.nx[n + 1..=n + nw].copy_from_slice(&p.nx);
        self.ny[n + 1..=n + nw].copy_from_slice(&p.ny);
        self.apanel[n + 1..=n + nw].copy_from_slice(&p.apanel);
        self.qinvu[1][n + 1..=n + nw].copy_from_slice(&p.q1);
        self.qinvu[2][n + 1..=n + nw].copy_from_slice(&p.q2);
        self.dij = p.dij;
        self.xte = 0.5 * (self.x[1] + self.x[n]);
        self.yte = 0.5 * (self.y[1] + self.y[n]);
        self.awake = p.alfa;
        self.lwake = true;
        self.lwdij = true;
        self.ladij = true;
        self.qw_valid = true;
    }
}
