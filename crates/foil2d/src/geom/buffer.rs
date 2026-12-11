//! The buffer airfoil: loading, NACA generation and copying to the
//! current airfoil (ABCOPY).

use super::*;

impl XFoil {
    pub(crate) fn buffer_geopar(&mut self) {
        let nb = self.nb;
        scalc(&self.xb, &self.yb, &mut self.sb, nb);
        segspl(&self.xb, &mut self.xbp, &self.sb, nb);
        segspl(&self.yb, &mut self.ybp, &self.sb, nb);
        let g = geopar(&self.xb, &self.xbp, &self.yb, &self.ybp, &self.sb, nb, true);
        self.sble = g.sle;
        self.chordb = g.chord;
        self.areab = g.area;
        self.radble = g.radle;
        self.angbte = g.angte;
        self.ei11ba = g.ei11a;
        self.ei22ba = g.ei22a;
        self.apx1ba = g.apx1a;
        self.apx2ba = g.apx2a;
        self.ei11bt = g.ei11t;
        self.ei22bt = g.ei22t;
        self.apx1bt = g.apx1t;
        self.apx2bt = g.apx2t;
        self.thickb = g.thick;
        self.cambrb = g.cambr;
    }

    /// Set buffer airfoil from external coordinates (1-based arrays).
    pub fn set_buffer(&mut self, xb: &[f64], yb: &[f64], nb: usize, name: &str) {
        self.nb = nb;
        for i in 1..=nb {
            self.xb[i] = xb[i];
            self.yb[i] = yb[i];
        }
        self.name = name.to_string();
        self.lclock = false;
        self.xbf = 0.0;
        self.ybf = 0.0;
        self.lbflap = false;
        self.buffer_geopar();
    }

    /// NACA 4/5 digit airfoil to buffer, then panel it (NACA). Returns false if illegal.
    pub fn naca(&mut self, ides: i32) -> bool {
        let nside = if self.solver_version == crate::xfoil::SolverVersion::Xfoil697 { 120 } else { IQX / 3 };
        let r = if ides <= 9999 {
            Some(naca4(ides, nside))
        } else if ides <= 25099 {
            naca5(ides, nside)
        } else {
            crate::outln!(" This designation not implemented.");
            return false;
        };
        let (xb, yb, nb, name) = match r {
            Some(r) => r,
            None => return false,
        };
        self.set_buffer(&xb, &yb, nb, &name);
        crate::outln!("\n Buffer airfoil set using{:4} points", nb);
        self.pangen(true);
        true
    }

    /// Read buffer airfoil from file (LOAD). Returns itype (0 = failure).
    pub fn load(&mut self, fname: &str) -> i32 {
        let r = aread(fname, IBX);
        if r.itype == 0 {
            return 0;
        }
        self.nb = r.n;
        for i in 1..=r.n {
            self.xb[i] = r.x[i];
            self.yb[i] = r.y[i];
        }
        self.name = r.name.trim_end().to_string();
        if r.itype == 3 {
            self.ispars = r.ispars;
        }
        let f = fname.trim();
        self.prefix = match f.find('.') {
            Some(k) => f[..k].to_string(),
            None => f.to_string(),
        };
        let nb = self.nb;
        let mut area = 0.0;
        for i in 1..=nb {
            let ip = if i == nb { 1 } else { i + 1 };
            area += 0.5 * (self.yb[i] + self.yb[ip]) * (self.xb[i] - self.xb[ip]);
        }
        if area >= 0.0 {
            self.lclock = false;
            crate::outln!("\n Number of input coordinate points:{:4}\n Counterclockwise ordering", nb);
        } else {
            self.lclock = true;
            crate::outln!("\n Number of input coordinate points:{:4}\n Clockwise ordering", nb);
            self.xb[1..=nb].reverse();
            self.yb[1..=nb].reverse();
        }
        if self.lnorm {
            norm(&mut self.xb, &mut self.xbp, &mut self.yb, &mut self.ybp, &mut self.sb, nb);
            crate::outln!("\n Airfoil has been normalized");
        }
        self.buffer_geopar();
        let xble = seval(self.sble, &self.xb, &self.xbp, &self.sb, nb);
        let yble = seval(self.sble, &self.yb, &self.ybp, &self.sb, nb);
        let xbte = 0.5 * (self.xb[1] + self.xb[nb]);
        let ybte = 0.5 * (self.yb[1] + self.yb[nb]);
        crate::outln!("\n  LE  x,y  ={:10.5}{:10.5}  |   Chord ={:10.5}", xble, yble, self.chordb);
        crate::outln!("  TE  x,y  ={:10.5}{:10.5}  |", xbte, ybte);
        // (6.99: only when no MSES domain string is set)
        if r.itype <= 2 && self.ispars.trim().is_empty() {
            let ch = self.chordb;
            let rnd = |v: f64| ((20.0 * (v / ch).abs() + 0.5).trunc() / 20.0) * ch.abs() * v.signum();
            let xinl = rnd(xble - 2.0 * ch);
            let xout = rnd(xble + 3.0 * ch);
            let ybot = rnd(yble - 2.5 * ch);
            let ytop = rnd(yble + 3.5 * ch);
            self.ispars = format!(" {:8.2}{:8.2}{:8.2}{:8.2}", xinl, xout, ybot, ytop);
        }
        self.xbf = 0.0;
        self.ybf = 0.0;
        self.lbflap = false;
        r.itype
    }

    /// Reset solution flags after geometry change.
    pub fn invalidate_geometry(&mut self) {
        self.qw_valid = false;
        self.lgamu = false;
        self.lqinu = false;
        self.lwake = false;
        self.lqaij = false;
        self.ladij = false;
        self.lwdij = false;
        self.lipan = false;
        self.lvconv = false;
        self.lscini = false;
    }

    /// Copy buffer airfoil directly to current airfoil (ABCOPY).
    pub fn abcopy(&mut self, lconf: bool) {
        if self.nb <= 1 {
            crate::outln!(" ABCOPY: Buffer airfoil not available.");
            return;
        }
        if self.nb > IQX - 5 {
            crate::outln!(" Maximum number of panel nodes  : {}", IQX - 5);
            crate::outln!(" Number of buffer airfoil points: {}", self.nb);
            crate::outln!(" Current airfoil cannot be set.");
            crate::outln!(" Try executing PANE at Top Level instead.");
            return;
        }
        if self.n != self.nb {
            self.lblini = false;
        }
        self.n = self.nb;
        for i in 1..=self.n {
            self.x[i] = self.xb[i];
            self.y[i] = self.yb[i];
        }
        self.lgsame = true;
        if self.lbflap {
            self.xof = self.xbf;
            self.yof = self.ybf;
            self.lflap = true;
        }
        // strip out doubled points
        let mut i = 1;
        loop {
            i += 1;
            if self.x[i - 1] == self.x[i] && self.y[i - 1] == self.y[i] {
                for j in i..self.n {
                    self.x[j] = self.x[j + 1];
                    self.y[j] = self.y[j + 1];
                }
                self.n -= 1;
            }
            if i >= self.n {
                break;
            }
        }
        self.finish_current_airfoil();
        self.invalidate_geometry();
        if lconf {
            crate::outln!("\n Current airfoil nodes set from buffer airfoil nodes ({:4} )", self.n);
        }
    }

    /// Spline current airfoil, find LE/TE, normals, panel angles.
    pub fn finish_current_airfoil(&mut self) {
        let n = self.n;
        scalc(&self.x, &self.y, &mut self.s, n);
        segspl(&self.x, &mut self.xp, &self.s, n);
        segspl(&self.y, &mut self.yp, &self.s, n);
        ncalc(&self.x, &self.y, &self.s, n, &mut self.nx, &mut self.ny);
        self.sle = lefind(&self.x, &self.xp, &self.y, &self.yp, &self.s, n);
        self.xle = seval(self.sle, &self.x, &self.xp, &self.s, n);
        self.yle = seval(self.sle, &self.y, &self.yp, &self.s, n);
        self.xte = 0.5 * (self.x[1] + self.x[n]);
        self.yte = 0.5 * (self.y[1] + self.y[n]);
        self.chord = ((self.xte - self.xle).powi(2) + (self.yte - self.yle).powi(2)).sqrt();
        self.tecalc();
        self.apcalc();
    }
}
