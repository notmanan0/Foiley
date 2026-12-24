#include "foil/viscous.hpp"

#include "core/spline.hpp"

namespace foiley {
using namespace bl;

namespace {

template <class V>
constexpr int slots(int station) {
    return std::is_same_v<V, Pair> ? (station == 1 ? 0 : 4) : (station == 1 ? -1 : 0);
}
/// Carries a value of station 1 or 2 (0: free stream) into the variables of the interval.
template <class V>
V lift(const Local& a, int station) {
    V r(a.v);
    if (station)
        for (int i = 0, base = slots<V>(station); base >= 0 && i < 4; i++) r.d[base + i] = a.d[i];
    if constexpr (std::is_same_v<V, Pair>) r.d[MS] = a.d[LMS], r.d[RE] = a.d[LRE];
    return r;
}
template <class V>
Station<V> lift(const Station<Local>& a, int station) {
    Station<V> r;
    for (int i = 0; i < a.NF; i++) r.*(r.fields[i]) = lift<V>(a.*(a.fields[i]), station);
    r.dw = a.dw;
    if constexpr (std::is_same_v<V, Pair>) r.x.d[X] = 1;  // every arc length moves with the stagnation point
    return r;
}
template <class V>
Gas<V> lift(const Gas<Local>& g) {
    return {lift<V>(g.tk, 0), lift<V>(g.hinv, 0), lift<V>(g.rst, 0), lift<V>(g.rey, 0)};
}
using Value = Dual<1>;
Station<Value> values(const Station<Local>& a) {
    Station<Value> r;
    for (int i = 0; i < a.NF; i++) r.*(r.fields[i]) = (a.*(a.fields[i])).v;
    return r;
}

/// The transition point between a and b for an amplification n2 at b, and the residual of n2.
template <class V>
struct Trial {
    Station<V> t;
    V ax, res;
    Trial(const Station<V>& a, const Station<V>& b, const V& n2, const V& xf, const Gas<V>& g, double ncrit) {
        V nt = n2, w = 1.0, dx = b.x - a.x;
        if (n2.v > ncrit) nt = ncrit, w = (ncrit - a.n) / (n2 - a.n);
        if (xf.v < b.x.v) {
            V wx = (xf - a.x) / dx;
            if (wx.v <= w.v) w = wx;
        }
        t.x = a.x + w * dx, t.t = a.t + w * (b.t - a.t), t.d = a.d + w * (b.d - a.d), t.u = a.u + w * (b.u - a.u);
        t.kinematics(g);
        ax = mean_amplification(a, a.n, t.hk, t.t, t.rt, nt, ncrit);
        res = n2 - a.n - ax * dx;
    }
};

void gauss4(double z[4][4], double r[4]) {
    for (int p = 0; p < 4; p++) {
        int m = p;
        for (int i = p + 1; i < 4; i++)
            if (std::abs(z[i][p]) > std::abs(z[m][p])) m = i;
        if (m != p) std::swap_ranges(z[m], z[m] + 4, z[p]), std::swap(r[m], r[p]);
        for (int i = p + 1; i < 4; i++) {
            double l = z[i][p] / z[p][p];
            for (int k = p + 1; k < 4; k++) z[i][k] -= l * z[p][k];
            r[i] -= l * r[p];
        }
    }
    for (int p = 3; p >= 0; p--) {
        for (int k = p + 1; k < 4; k++) r[p] -= z[p][k] * r[k];
        r[p] /= z[p][p];
    }
}

double local_mach2(double ue, double hinv) { return ue * ue * hinv / (0.4 * (1 - 0.5 * ue * ue * hinv)); }
double hk_of(double h, double m2) { return (h - 0.29 * m2) / (1 + 0.113 * m2); }
/// Raises d* where Hk would fall below `lo`.
double limit_dstar(double ds, double th, double m2, double lo) { return ds + std::max(0.0, lo - hk_of(ds / th, m2)) * (1 + 0.113 * m2) * th; }

constexpr double hk_min_wall = 1.02, hk_min_wake = 1.00005;

}  // namespace

ViscousSolver::ViscousSolver(std::shared_ptr<const PanelFoil> foil, const FlowConditions& cond) : f(std::move(foil)), c(cond), n(f->n) {
    w = f->wake(0, c.wake_length);
    nt = n + w->nw;
    for (Vec* v : {&qinv, &qinv_a, &qvis}) v->assign(nt + 1, 0);
    gam.assign(n + 1, 0), gam_a = gam, wgap.assign(w->nw + 1, 0);
    for (int is = 1; is <= 2; is++) {
        Side& S = sd[is];
        S.vti = is == 1 ? 1 : -1;
        S.xtr = is == 1 ? c.xtr_top : c.xtr_bot;
        for (Vec* v : {&S.xi, &S.ue, &S.uinv, &S.uinv_a, &S.th, &S.ds, &S.ct, &S.mass, &S.tau}) v->assign(nt + 3, 0);
    }
}

// ---- inviscid flow ------------------------------------------------------------------------------

void ViscousSolver::scale(double cl_now) {
    double k = std::max(cl_now, 1e-6);
    mach = c.mach, mach_cl = 0, re = c.re, re_cl = 0;
    if (c.mach_type == 2) mach = c.mach / std::sqrt(k), mach_cl = -0.5 * mach / k;
    if (mach >= 0.99) mach = 0.99, mach_cl = 0;
    if (c.re_type == 2) re = c.re / std::sqrt(k), re_cl = -0.5 * re / k;
    if (c.re_type == 3) re = c.re / k, re_cl = -re / k;
    if (re > 100 * c.re) re = 100 * c.re, re_cl = 0;
}

/// Karman-Tsien pressure coefficient and its derivatives.
static void karman_tsien(double q, double mach, double& cp, double& cp_q, double& cp_m2) {
    double be = std::sqrt(1 - mach * mach), b = 0.5 * mach * mach / (1 + be), ci = 1 - q * q, den = be + b * ci;
    cp = ci / den, cp_q = -2 * q * (1 - b * cp) / den;
    double be_m = -0.5 / be, b_m = 0.5 / (1 + be) - b / (1 + be) * be_m;
    cp_m2 = -cp / den * (be_m + b_m * ci);
}

void ViscousSolver::forces(const Vec& g, const Vec& ga) {
    double ca = std::cos(alpha), sa = std::sin(alpha), p1, q1, m1;
    cl = cm = cl_a = cl_msq = 0;
    karman_tsien(g[1], mach, p1, q1, m1);
    double a1 = q1 * ga[1];
    for (int i = 1; i <= n; i++) {
        int k = i == n ? 1 : i + 1;
        double p2, q2, m2;
        karman_tsien(g[k], mach, p2, q2, m2);
        double a2 = q2 * ga[k], X = f->x[k] - f->x[i], Y = f->y[k] - f->y[i];
        double dx = X * ca + Y * sa, dy = Y * ca - X * sa, mx = 0.5 * (f->x[k] + f->x[i]) - 0.25, my = 0.5 * (f->y[k] + f->y[i]);
        double ag = 0.5 * (p1 + p2), dg = p2 - p1;
        cl += dx * ag;
        cm -= dx * (ag * (mx * ca + my * sa) + dg * dx / 12) + dy * (ag * (my * ca - mx * sa) + dg * dy / 12);
        cl_a += 0.5 * dx * (a1 + a2) + ag * dy, cl_msq += 0.5 * dx * (m1 + m2);
        p1 = p2, a1 = a2, m1 = m2;
    }
}

void ViscousSolver::inviscid() {
    auto set = [&] {
        double ca = std::cos(alpha), sa = std::sin(alpha);
        for (int i = 1; i <= n; i++) gam[i] = ca * f->g1[i] + sa * f->g2[i], gam_a[i] = ca * f->g2[i] - sa * f->g1[i];
    };
    if (!by_alpha) {
        scale(cl_target);
        for (int k = 0; k < 20; k++) {
            set(), forces(gam, gam_a);
            double d = (cl_target - cl) / cl_a;
            alpha += d;
            if (std::abs(d) < 1e-9) break;
        }
    }
    set(), scale(1), forces(gam, gam_a);
    for (int k = 0; k < 30; k++) {
        double was = cl;
        scale(cl), forces(gam, gam_a);
        if (std::abs(cl - was) < 1e-9) break;
    }
}

// ---- station mapping -----------------------------------------------------------------------------
// Side 1 runs from the stagnation point to the upper trailing edge, side 2 along the lower surface and on into
// the wake.  Station 1 is the stagnation point itself.

#define PAN(is, i) ((is) == 1 ? ist + 2 - (i) : ist + (i)-1)
#define ROW(is, i) ((is) == 1 ? (i)-1 : sd[1].nbl - 2 + (i))

void ViscousSolver::find_stagnation() {
    int i = 1;
    while (i < n && !(gam[i] >= 0 && gam[i + 1] < 0)) i++;
    if (i == n) i = n / 2;
    ist = i;
    double dg = gam[i + 1] - gam[i], ds = f->s[i + 1] - f->s[i];
    sst = std::clamp(f->s[i] - ds * gam[i] / dg, f->s[i] + 1e-7, f->s[i + 1] - 1e-7);
    sst_go = (sst - f->s[i + 1]) / dg, sst_gp = (f->s[i] - sst) / dg;
}

void ViscousSolver::map_stations() {
    sd[1].te = sd[1].nbl = ist + 1;
    sd[2].te = n - ist + 1, sd[2].nbl = sd[2].te + w->nw;
    nsys = sd[1].nbl + sd[2].nbl - 2;
    int l = (nsys + 3 + 7) & ~7;
    if (l != ldm) {
        ldm = l;
        vm.assign(size_t(nsys + 2) * 3 * ldm, 0), uem.assign(size_t(nsys + 2) * ldm, 0);
        va.assign(nsys + 2, {}), vb = va, vdel = va;
    }
}

void ViscousSolver::arc_lengths() {
    double eps = 1e-7 * (f->s[n] - f->s[1]);
    for (int is = 1; is <= 2; is++) {
        sd[is].xi[1] = 0;
        for (int i = 2; i <= sd[is].te; i++) sd[is].xi[i] = std::max((f->s[PAN(is, i)] - sst) * -sd[is].vti, eps);
    }
    Side& L = sd[2];
    L.xi[L.te + 1] = L.xi[L.te];
    for (int i = L.te + 2; i <= L.nbl; i++) {
        int k = PAN(2, i);
        L.xi[i] = L.xi[i - 1] + std::hypot(w->x[k] - w->x[k - 1], w->y[k] - w->y[k - 1]);
    }
    // dead air behind a blunt trailing edge closes over 2.5 gaps
    const double len = 2.5;
    double cr = (f->xp[1] * f->yp[n] - f->yp[1] * f->xp[n]) / (std::hypot(f->xp[1], f->yp[1]) * std::hypot(f->xp[n], f->yp[n]));
    double dw = std::clamp(cr / std::sqrt(1 - cr * cr), -3 / len, 3 / len), aa = 3 + len * dw, bb = -2 - len * dw;
    for (int k = 1; k <= w->nw; k++) {
        double z = f->sharp ? -1 : 1 - (L.xi[L.te + k] - L.xi[L.te]) / (len * f->ante);
        wgap[k] = z > 0 ? f->ante * (aa + bb * z) * z * z : 0;
    }
}

void ViscousSolver::move_stagnation() {
    int old = ist;
    find_stagnation();
    if (ist != old) {
        map_stations();
        for (int is = 1; is <= 2; is++)
            for (int i = 2; i <= sd[is].nbl; i++) sd[is].uinv[i] = sd[is].vti * qinv[PAN(is, i)], sd[is].uinv_a[i] = sd[is].vti * qinv_a[PAN(is, i)];
        arc_lengths();
        int k = std::abs(ist - old);
        Side &G = sd[ist > old ? 1 : 2], &R = sd[ist > old ? 2 : 1];  // the side that grows, and the other
        G.itran += k, R.itran = std::max(R.itran - k, 0);
        for (Vec Side::*v : {&Side::ct, &Side::th, &Side::ds, &Side::ue}) {
            Vec &g = G.*v, &r = R.*v;
            for (int i = G.nbl; i >= k + 2; i--) g[i] = g[i - k];
            for (int i = 2; i <= k + 1; i++) g[i] = g[k + 2];
            for (int i = 2; i <= R.nbl; i++) r[i] = r[i + k];
        }
        double slope = G.ue[k + 2] / G.xi[k + 2];
        for (int i = 2; i <= k + 1; i++) G.ue[i] = slope * G.xi[i];
        for (int is = 1; is <= 2; is++)
            for (int i = 2; i <= sd[is].nbl; i++)
                if (sd[is].ue[i] <= 1e-7) {
                    sd[is].ue[i] = 1e-7, qvis[PAN(is, i)] = sd[is].vti * 1e-7;
                    if (PAN(is, i) <= n) gam[PAN(is, i)] = qvis[PAN(is, i)];
                }
    } else {
        arc_lengths();
    }
    for (int is = 1; is <= 2; is++)
        for (int i = 2; i <= sd[is].nbl; i++) sd[is].mass[i] = sd[is].ds[i] * sd[is].ue[i];
}

// ---- local boundary-layer systems ----------------------------------------------------------------

void ViscousSolver::gas_state() {
    Local m2 = Local::var(mach * mach, LMS), r = Local::var(re, LRE), fac = 1.0 + 0.2 * m2;
    gas.tk = m2 / sq(1.0 + sqrt(1.0 - m2));
    gas.rst = pow(fac, 2.5);
    gas.hinv = 0.4 * m2 / fac;
    Local he = 1.0 - 0.5 * gas.hinv;
    gas.rey = r * he * sqrt(he) * (1 + HVRAT) / (he + HVRAT);
}

/// Forced transition location on side `is`.
void ViscousSolver::trip(int is) {
    Side& S = sd[is];
    ncrit = is == 2 && c.ncrit_bot > 0 ? c.ncrit_bot : c.ncrit;
    xiforc = S.xi[S.te];
    if (S.xtr >= 1) return;
    double cx = f->xte - f->xle, cy = f->yte - f->yle, a = f->sle, b = is == 1 ? f->s[1] : f->s[n];
    for (int k = 0; k < 50; k++) {
        double m = 0.5 * (a + b);
        double xc = ((seval(m, &f->x[1], &f->xp[1], &f->s[1], n) - f->xle) * cx + (seval(m, &f->y[1], &f->yp[1], &f->s[1], n) - f->yle) * cy) / (cx * cx + cy * cy);
        (xc < S.xtr ? a : b) = m;
    }
    double xi = (sst - a) * S.vti;
    if (xi >= 0) xiforc = std::min(xi, xiforc);
}

void ViscousSolver::primary(double xi, double ami, double cti, double thi, double dsi, double dsw, double ue) {
    c2.x = xi, c2.n = Local::var(ami, S), c2.s = Local::var(cti, S), c2.t = Local::var(thi, T), c2.d = Local::var(dsi - dsw, D), c2.dw = dsw;
    Local u = Local::var(ue, U);
    c2.u = u * (1.0 - gas.tk) / (1.0 - gas.tk * u * u);
    c2.kinematics(gas);
}

/// Looks for transition between stations 1 and 2 (second-order implicit e^n); sets `tran` and `xt`.
template <class V>
void ViscousSolver::transition() {
    double n2;
    {
        Station<Value> a = values(c1), b = values(c2);
        Gas<Value> g{gas.tk.v, gas.hinv.v, gas.rst.v, gas.rey.v};
        double dx = b.x.v - a.x.v;
        n2 = a.n.v + mean_amplification(a, a.n, b.hk, b.t, b.rt, b.n, ncrit).v * dx;
        for (int it = 0; it < 30; it++) {
            Trial<Value> q(a, b, Value::var(n2, 0), xiforc, g, ncrit);
            if (q.ax.v <= 0) break;
            double d = -q.res.v / q.res.d[0], move = std::abs(q.t.x.d[0] * d / dx), rlx = 1;
            if (move > 0.05) rlx = 0.05 / move;
            if (rlx * std::abs(d) > 1) rlx = 1 / std::abs(d);
            if (std::abs(d) < 5e-5) break;
            double nn = n2 + rlx * d;
            n2 = (n2 > ncrit && nn < ncrit) || (n2 < ncrit && nn > ncrit) ? ncrit : nn;
        }
    }
    c2.n.v = n2;
    bool forced = xiforc > c1.x.v && xiforc <= c2.x.v;
    tran = n2 >= ncrit || forced;
    if (!tran) return;
    const int n2_slot = slots<V>(2);  // borrowed from station 2's shear stress, which a laminar trial does not use
    V xf = xiforc, &at = std::get<V>(xt);
    if constexpr (std::is_same_v<V, Pair>) xf.d[X] = 1;
    Trial<V> q(lift<V>(c1, 1), lift<V>(c2, 2), V::var(n2, n2_slot), xf, lift<V>(gas), ncrit);
    if (forced && (n2 < ncrit || xiforc < q.t.x.v)) {
        at = xf;
        return;
    }
    at = q.t.x;  // eliminate n2, which the residual ties to the other variables
    at = at - at.d[n2_slot] / q.res.d[n2_slot] * (q.res - q.res.v);
    at.d[n2_slot] = 0;
}

template <class V>
void ViscousSolver::interval_system() {
    Kind k = wake ? WakeFlow : turb || tran ? Turbulent : Laminar;
    c2.secondary(k);
    if (simi) c1 = c2;
    Station<V> a = lift<V>(c1, simi ? 2 : 1), b = lift<V>(c2, 2);
    std::array<V, 3> r;
    if (!tran) {
        r = interval(simi ? Similarity : k, a, b, ncrit);
    } else {  // laminar up to xt, turbulent behind it
        Station<V> t;
        const V& at = std::get<V>(xt);
        V m = (at - a.x) / (b.x - a.x);
        t.x = at, t.t = a.t + m * (b.t - a.t), t.d = a.d + m * (b.d - a.d), t.u = a.u + m * (b.u - a.u), t.n = ncrit;
        t.kinematics(lift<V>(gas));
        t.secondary(Laminar);
        auto lam = interval(Laminar, a, t, ncrit);
        t.secondary(Turbulent);
        t.s = 1.8 * exp(-3.3 / (t.hk - 1.0)) * t.cq;
        t.secondary(Turbulent);
        r = interval(Turbulent, t, b, ncrit);
        r[1] += lam[1], r[2] += lam[2];
    }
    for (int i = 0; i < 3; i++) {
        std::copy_n(r[i].d + slots<V>(2), 4, sys.a[i]), sys.r[i] = -r[i].v;
        if constexpr (std::is_same_v<V, Pair>) {
            std::copy_n(r[i].d, 4, sys.b[i]);
            sys.x[i] = r[i].d[X], sys.ms[i] = r[i].d[MS], sys.re[i] = r[i].d[RE];
        }
    }
}

/// Continuity between the two trailing-edge layers and the first wake station.
void ViscousSolver::te_system(double cte, double tte, double dte) {
    c2.secondary(WakeFlow);
    sys = {};
    for (int i = 0; i < 3; i++) sys.b[i][i] = -1, sys.a[i][i] = 1;
    sys.r[0] = cte - c2.s.v, sys.r[1] = tte - c2.t.v, sys.r[2] = dte - c2.d.v - c2.dw;
}

std::array<double, 3> ViscousSolver::te_values() const {
    const Side &A = sd[1], &B = sd[2];
    double t = A.th[A.te] + B.th[B.te];
    return {(A.ct[A.te] * A.th[A.te] + B.ct[B.te] * B.th[B.te]) / t, t, A.ds[A.te] + B.ds[B.te] + f->ante};
}

/// Marches both layers downstream.  `initial` prescribes Ue and switches to a prescribed Hk near separation;
/// afterwards Ue and Hk may both shift along the characteristic direction, which passes separation.
void ViscousSolver::march(bool initial) {
    for (int is = 1; is <= 2; is++) {
        Side& B = sd[is];
        trip(is);
        const int was = B.itran;
        double ami = 0, cti = 0.03, thi = std::sqrt(0.45 / (B.ue[2] / B.xi[2] * 6 * gas.rey.v)), dsi = 2.2 * thi, sens = 0, sens_new = 0;
        tran = turb = false;
        B.itran = B.te;
        for (int i = 2; i <= B.nbl; i++) {
            simi = i == 2, wake = i > B.te;
            const double xi = B.xi[i], dsw = wake ? wgap[i - B.te] : 0, hk_lo = wake ? hk_min_wake : hk_min_wall;
            double ue = B.ue[i], dmax = 0, ue_ref = 0, hk_ref = 0, hk_target = 0;
            bool direct = true, done = false;
            std::array<double, 3> te{};
            if (!initial) {
                thi = B.th[i], dsi = B.ds[i];
                if (i < was) ami = B.ct[i], cti = 0.03;
                else cti = B.ct[i] > 0 ? B.ct[i] : 0.03;
                dsi = std::max(dsi - dsw, hk_lo * thi) + dsw;
            }
            for (int it = 1; it <= 25 && !done; it++) {
                primary(xi, ami, cti, thi, dsi, dsw, ue);
                if (!simi && !turb) {
                    transition<Down>();
                    ami = c2.n.v;
                    B.itran = tran ? i : i + 2;
                }
                const bool lam = i < B.itran;
                if (i == B.te + 1) te = te_values(), te_system(te[0], te[1], te[2]);
                else interval_system<Down>();
                double z[4][4], r[4];
                auto last = [&](double t, double d, double u, double rhs) {
                    std::copy_n(&sys.a[0][0], 12, &z[0][0]), std::copy_n(sys.r, 3, r);
                    z[3][0] = 0, z[3][1] = t, z[3][2] = d, z[3][3] = u, r[3] = rhs;
                    gauss4(z, r);
                };
                const Local& hk = c2.hk;
                if (initial) {
                    if (direct) {
                        last(0, 0, 1, 0);
                        dmax = std::max({std::abs(r[1] / thi), std::abs(r[2] / dsi), std::abs(r[0] / (lam ? 10 : cti))});
                        double rlx = dmax > 0.3 ? 0.3 / dmax : 1, hmax = lam ? 3.8 : 2.5;
                        if (i != B.te + 1) direct = hk_of((dsi + rlx * r[2]) / (thi + rlx * r[1]), local_mach2(ue, gas.hinv.v)) < hmax;
                        if (!direct) {
                            double dx = (c2.x.v - c1.x.v) / c1.t.v, h1 = c1.hk.v;
                            if (lam) hk_target = h1 + 0.03 * dx;
                            else if (i == B.itran) hk_target = h1 + (0.03 * (std::get<Down>(xt).v - c1.x.v) - 0.15 * (c2.x.v - std::get<Down>(xt).v)) / c1.t.v;
                            else if (wake) {
                                double h = h1;
                                for (int k = 0; k < 3; k++) h -= (h + 0.03 * dx * std::pow(h - 1, 3) - h1) / (1 + 0.09 * dx * sq2(h - 1));
                                hk_target = h;
                            } else hk_target = h1 - 0.15 * dx;
                            hk_target = std::max(hk_target, wake ? 1.01 : hmax);
                            continue;
                        }
                    } else {
                        last(hk.d[T], hk.d[D], hk.d[U], hk_target - hk.v);
                        dmax = std::max({std::abs(r[1] / thi), std::abs(r[2] / dsi), std::abs(r[3] / ue), lam ? 0 : std::abs(r[0] / cti)});
                    }
                } else {
                    if (it == 1) {
                        ue_ref = c2.u.v, hk_ref = hk.v;
                        if (lam && i >= was) hk_ref = hk_of(B.ds[i - 1] / B.th[i - 1], local_mach2(B.ue[i - 1], gas.hinv.v));
                        if (i < was && (tran || turb)) cti = turb ? B.ct[i - 1] : 0.03, B.ct[i] = cti, c2.s.v = cti;
                    }
                    if (simi || i == B.te + 1) {
                        last(0, 0, c2.u.d[U], ue_ref - c2.u.v);
                    } else {
                        if (it <= 15) {
                            last(hk.d[T], hk.d[D], hk.d[U], 1);
                            sens_new = 1000 * r[3] * hk_ref / ue_ref;
                            sens = it <= 5 ? sens_new : 0.5 * (sens + sens_new);
                        }
                        last(hk.d[T] * hk_ref, hk.d[D] * hk_ref, hk.d[U] * hk_ref + sens / ue_ref * c2.u.d[U],
                             -hk_ref * (hk.v - hk_ref) - sens * (c2.u.v / ue_ref - 1));
                    }
                    dmax = std::max({std::abs(r[1] / thi), std::abs(r[2] / dsi), std::abs(r[3] / ue), lam ? 0 : std::abs(r[0] / (10 * cti))});
                }
                double rlx = dmax > 0.3 ? 0.3 / dmax : 1;
                if (!lam) cti = std::clamp(cti + rlx * r[0], 1e-7, 0.30);
                else if (!initial) ami += rlx * r[0];
                thi += rlx * r[1], dsi += rlx * r[2];
                if (!initial || !direct) ue += rlx * r[3];
                dsi = limit_dstar(dsi - dsw, thi, local_mach2(ue, gas.hinv.v), hk_lo) + dsw;
                done = dmax <= 1e-4;  // Newton is quadratic here: the step just taken leaves far less
            }
            if (!done) {  // extrapolate from the station before and go on
                if (!(dmax <= 0.1) && i > 3) {
                    double g = std::sqrt(B.xi[i] / B.xi[i - 1]);
                    if (!wake) thi = B.th[i - 1] * g, dsi = B.ds[i - 1] * g;
                    else if (i == B.te + 1) cti = te[0], thi = te[1], dsi = te[2];
                    else {
                        double q = (B.xi[i] - B.xi[i - 1]) / (10 * B.ds[i - 1]);
                        thi = B.th[i - 1], dsi = (B.ds[i - 1] + thi * q) / (1 + q);
                    }
                    if (i == B.itran) cti = 0.05;
                    if (i > B.itran) cti = B.ct[i - 1];
                    ue = !initial ? B.ue[i - 1] : i < B.nbl ? 0.5 * (B.ue[i - 1] + B.ue[i + 1]) : B.ue[i];
                }
                primary(xi, ami, cti, thi, dsi, dsw, ue);
                if (!simi && !turb) {
                    transition<Down>();
                    ami = c2.n.v;
                    B.itran = tran ? i : i + 2;
                }
                c2.secondary(wake ? WakeFlow : i < B.itran ? Laminar : Turbulent);
            }
            sens = sens_new;
            B.ct[i] = i < B.itran ? ami : cti, B.th[i] = thi, B.ds[i] = dsi, B.ue[i] = ue, B.mass[i] = dsi * ue;
            primary(xi, ami, cti, thi, dsi, dsw, ue);
            c1 = c2;
            if (tran || i == B.te) turb = true;
            tran = false;
            if (initial && i == B.te && is == 2) {
                auto q = te_values();
                thi = q[1], dsi = q[2];
            }
        }
    }
}

// ---- global Newton system ------------------------------------------------------------------------

void ViscousSolver::influence() {
    for (int is = 1; is <= 2; is++)
        for (int i = 2; i <= sd[is].nbl; i++) {
            const double* d = &w->dij[size_t(PAN(is, i)) * w->ld];
            double *u = &uem[size_t(ROW(is, i)) * ldm], v = sd[is].vti;
            for (int j = 2; j <= sd[1].nbl; j++) u[j - 1] = -v * d[ist + 2 - j];
            double* u2 = u + sd[1].nbl - 2;
            for (int j = 2; j <= sd[2].nbl; j++) u2[j] = v * d[ist - 1 + j];
        }
}

Vec ViscousSolver::influence_times(const Vec& v) const {
    Vec r(nsys + 1);
    for (int i = 1; i <= nsys; i++) {
        const double* u = &uem[size_t(i) * ldm];
        double a = 0;
        for (int j = 1; j <= nsys; j++) a += u[j] * v[j];
        r[i] = a;
    }
    return r;
}

void ViscousSolver::assemble() {
    Vec mass(nsys + 1);
    for (int is = 1; is <= 2; is++)
        for (int i = 2; i <= sd[is].nbl; i++) mass[ROW(is, i)] = sd[is].mass[i];
    Vec du = influence_times(mass);
    // mismatch between the marched Ue and the one the mass defect induces
    auto mismatch = [&](int is, int i) { return sd[is].ue[i] - sd[is].uinv[i] - du[ROW(is, i)]; };
    const double due_l1 = mismatch(1, 2), due_l2 = mismatch(2, 2), msq_cl = 2 * mach * mach_cl;
    const double *l1 = &uem[size_t(ROW(1, 2)) * ldm], *l2 = &uem[size_t(ROW(2, 2)) * ldm];

    for (int is = 1; is <= 2; is++) {
        Side& B = sd[is];
        trip(is);
        tran = turb = false;
        double ami = 0, cti = 0, u1_a = 0, d1_a = 0, due1 = 0, dds1 = 0, d1_u = 0, d1_m = 0;
        for (int i = 2; i <= B.nbl; i++) {
            const int iv = ROW(is, i);
            simi = i == 2, wake = i > B.te, tran = i == B.itran, turb = i > B.itran;
            (i < B.itran ? ami : cti) = B.ct[i];
            const double ue = B.ue[i], dsi = B.mass[i] / ue;
            const double d2_m = 1 / ue, d2_u = -dsi / ue, u2_a = B.uinv_a[i], d2_a = d2_u * u2_a, due2 = mismatch(is, i), dds2 = d2_u * due2;
            primary(B.xi[i], ami, cti, B.th[i], dsi, wake ? wgap[i - B.te] : 0, ue);
            if (tran) transition<Pair>(), ami = c2.n.v;
            const bool te = i == B.te + 1;
            const Side &P = sd[1], &Q = sd[2];
            double ute1 = 0, ute2 = 0;
            if (te) {
                auto q = te_values();
                te_system(q[0], q[1], q[2]);
                ute1 = -P.ds[P.te] / P.ue[P.te], ute2 = -Q.ds[Q.te] / Q.ue[Q.te];
                due1 = 0, dds1 = ute1 * mismatch(1, P.te) + ute2 * mismatch(2, Q.te);
            } else {
                interval_system<Pair>();
            }
            B.tau[i] = 0.5 * c2.r.v * c2.u.v * c2.u.v * c2.cf.v;
            const double x1 = is == 1 ? sst_go : -sst_go, x2 = is == 1 ? -sst_gp : sst_gp;
            for (int k = 0; k < 3; k++) {
                const double *b = sys.b[k], *a = sys.a[k], e = sys.x[k];
                vb[iv][k] = {b[S], b[T]}, va[iv][k] = {a[S], a[T]};
                vdel[iv][k][0] = sys.r[k] + b[U] * due1 + b[D] * dds1 + a[U] * due2 + a[D] * dds2 + e * (x1 * due_l1 + x2 * due_l2);
                vdel[iv][k][1] = by_alpha ? sys.re[k] * re_cl + sys.ms[k] * msq_cl
                                          : b[U] * u1_a + b[D] * d1_a + a[U] * u2_a + a[D] * d2_a + e * (x1 * sd[1].uinv_a[2] + x2 * sd[2].uinv_a[2]);
                // this row's dependence on every mass defect
                float* v = &vm[(size_t(iv) * 3 + k) * ldm];
                const double *u2 = &uem[size_t(iv) * ldm], *u1 = simi ? u2 : u2 - ldm;
                const double k2 = a[D] * d2_u + a[U], kl1 = e * x1, kl2 = e * x2;
                if (te) {
                    const double *p = &uem[size_t(ROW(1, P.te)) * ldm], *q = &uem[size_t(ROW(2, Q.te)) * ldm], kp = b[D] * ute1, kq = b[D] * ute2;
                    for (int j = 1; j <= nsys; j++) v[j] = float(kp * p[j] + kq * q[j] + k2 * u2[j]);
                    v[ROW(1, P.te)] += float(b[D] / P.ue[P.te]), v[ROW(2, Q.te)] += float(b[D] / Q.ue[Q.te]);
                    const double thp = P.th[P.te], thq = Q.th[Q.te], tte = thp + thq, cte = (P.ct[P.te] * thp + Q.ct[Q.te] * thq) / tte;
                    vz[k][0] = b[S] * thp / tte, vz[k][1] = b[S] * (P.ct[P.te] - cte) / tte + b[T];
                    vb[iv][k] = {b[S] * thq / tte, b[S] * (Q.ct[Q.te] - cte) / tte + b[T]};
                } else {
                    const double k1 = simi ? 0 : b[D] * d1_u + b[U];
                    for (int j = 1; j <= nsys; j++) v[j] = float(k1 * u1[j] + k2 * u2[j] + kl1 * l1[j] + kl2 * l2[j]);
                    if (!simi) v[iv - 1] += float(b[D] * d1_m);
                }
                v[iv] += float(a[D] * d2_m);
            }
            if (tran) {
                turb = true;
                xtr_x[is] = std::get<Pair>(xt).v;
            }
            tran = false;
            if (i == B.te) c2.secondary(WakeFlow);
            d1_u = d2_u, d1_m = d2_m, u1_a = u2_a, d1_a = d2_a, due1 = due2, dds1 = dds2;
            c1 = c2;
        }
    }
}

/// Block elimination of the 3 x 3 rows whose mass-defect columns are full.  Coefficients that hardly couple are
/// skipped (XFoil's VACCEL), and 16 pivots at a time are applied to the rows below, which keeps them in cache.
void ViscousSolver::eliminate() {
    constexpr int NB = 16;
    const int end = nsys + 2, te1 = ROW(1, sd[1].te), ivz = ROW(2, sd[2].te + 1);
    const double small = 0.01, eps[3] = {small, 2 * small / (f->s[n] - f->s[1]), 2 * small / (f->s[n] - f->s[1])};
    auto row = [&](int k, int iv) { return &vm[(size_t(iv) * 3 + k) * ldm]; };
    for (int iv = 1; iv <= nsys; iv++)
        for (int k = 0; k < 3; k++) row(k, iv)[nsys + 1] = float(vdel[iv][k][0]), row(k, iv)[nsys + 2] = float(vdel[iv][k][1]);
    auto axpy = [](float* __restrict d, const float* __restrict p, float k, int lo, int hi) {
        for (int l = lo; l <= hi; l++) d[l] -= k * p[l];
    };

    for (int b0 = 1; b0 <= nsys; b0 += NB) {
        const int b1 = std::min(b0 + NB, nsys + 1);  // pivots b0 .. b1-1; row b1 is coupled through VB
        const bool z_inside = te1 >= b0 && te1 < b1 && ivz > b1;
        for (int iv = b0; iv < b1; iv++) {
            float *__restrict r0 = row(0, iv), *__restrict r1 = row(1, iv), *__restrict r2 = row(2, iv);
            Mat32& A = va[iv];
            const float p0 = float(1 / A[0][0]), t0 = float(A[0][1]) * p0, a10 = float(A[1][0]), a20 = float(A[2][0]);
            const float p1 = 1 / (float(A[1][1]) - a10 * t0), a21 = float(A[2][1]) - a20 * t0;
            const float m0 = r0[iv] * p0, m1 = (r1[iv] - a10 * m0) * p1, p2 = 1 / (r2[iv] - a20 * m0 - a21 * m1);
            const float k1 = m1, k0 = m0 - t0 * m1;
            for (int l = iv + 1; l <= end; l++) {
                float q0 = r0[l] * p0, q1 = (r1[l] - a10 * q0) * p1, q2 = (r2[l] - a20 * q0 - a21 * q1) * p2;
                r0[l] = q0 - t0 * q1 - k0 * q2, r1[l] = q1 - k1 * q2, r2[l] = q2;
            }
            if (iv == nsys) break;
            for (int k = 0; k < 3; k++) {
                float* __restrict d = row(k, iv + 1);
                const float v0 = float(vb[iv + 1][k][0]), v1 = float(vb[iv + 1][k][1]), v2 = d[iv];
                for (int l = iv + 1; l <= end; l++) d[l] -= v0 * r0[l] + v1 * r1[l] + v2 * r2[l];
                if (iv == te1) {
                    float* __restrict q = row(k, ivz);
                    const float z0 = float(vz[k][0]), z1 = float(vz[k][1]);
                    for (int l = iv + 1; l <= end; l++) q[l] -= z0 * r0[l] + z1 * r1[l];
                }
                for (int kv = iv + 2; kv <= std::min(b1, nsys); kv++)
                    if (float q = row(k, kv)[iv]; std::abs(q) > eps[k]) axpy(row(k, kv), r2, q, iv + 1, end);
                if (z_inside)
                    if (float q = row(k, ivz)[iv]; std::abs(q) > eps[k]) axpy(row(k, ivz), r2, q, iv + 1, end);
            }
        }
        for (int kv = b1 + 1; kv <= nsys; kv++) {
            if (z_inside && kv == ivz) continue;
            for (int k = 0; k < 3; k++) {
                float* __restrict d = row(k, kv);
                float q[NB + 3];
                const float* p[NB + 3];
                int m = 0;
                for (int iv = b0; iv < b1; iv++)
                    if (float v = d[iv]; std::abs(v) > eps[k]) {
                        const float* r = row(2, iv);
                        for (int l = iv + 1; l < b1; l++) d[l] -= v * r[l];
                        q[m] = v, p[m++] = r;
                    }
                while (m % 4 && m) q[m] = 0, p[m] = p[0], m++;
                for (int j = 0; j < m; j += 4) {
                    const float *__restrict a = p[j], *__restrict b = p[j + 1], *__restrict e = p[j + 2], *__restrict g = p[j + 3];
                    const float qa = q[j], qb = q[j + 1], qe = q[j + 2], qg = q[j + 3];
                    for (int l = b1; l <= end; l++) d[l] -= qa * a[l] + qb * b[l] + qe * e[l] + qg * g[l];
                }
            }
        }
    }
    Vec x0(nsys + 1), x1(nsys + 1);
    for (int iv = nsys; iv >= 1; iv--)
        for (int k = 2; k >= 0; k--) {
            const float* r = row(k, iv);
            double a = r[nsys + 1], b = r[nsys + 2];
            for (int l = iv + 1; l <= nsys; l++) a -= r[l] * x0[l], b -= r[l] * x1[l];
            vdel[iv][k] = {a, b};
            if (k == 2) x0[iv] = a, x1[iv] = b;
            if (k == 2) continue;
        }
}

void ViscousSolver::update() {
    Vec m(nsys + 1), ma(nsys + 1);
    for (int is = 1; is <= 2; is++)
        for (int i = 2; i <= sd[is].nbl; i++) {
            int iv = ROW(is, i);
            m[iv] = sd[is].mass[i] + vdel[iv][2][0], ma[iv] = -vdel[iv][2][1];
        }
    Vec un = influence_times(m), ua = influence_times(ma), q(n + 1), qa(n + 1);
    for (int is = 1; is <= 2; is++)
        for (int i = 2; i <= sd[is].nbl; i++) {
            int iv = ROW(is, i), k = PAN(is, i);
            un[iv] += sd[is].uinv[i];
            if (!by_alpha) ua[iv] += sd[is].uinv_a[i];
            if (k <= n) q[k] = sd[is].vti * un[iv], qa[k] = sd[is].vti * ua[iv];
        }
    // CL of the new speeds, and its sensitivities, give the change of CL or alpha
    double was = cl, cm0 = cm;
    forces(q, qa);
    double ca = std::cos(alpha), sa = std::sin(alpha), cl_da = 0, clnew = cl, cl_ms = cl_msq, dac, p1, u, v;
    karman_tsien(q[1], mach, p1, u, v);
    for (int i = 1; i <= n; i++) {
        int k = i == n ? 1 : i + 1;
        double p2;
        karman_tsien(q[k], mach, p2, u, v);
        cl_da += 0.5 * (p1 + p2) * ((f->y[k] - f->y[i]) * ca - (f->x[k] - f->x[i]) * sa);
        p1 = p2;
    }
    double cl_ac = cl_a - cl_da, rlx = 1;
    cl = was, cm = cm0;
    if (by_alpha) {
        dac = (clnew - cl) / (1 - cl_ac - cl_ms * 2 * mach * mach_cl);
        double lo = c.mach_type != 1 ? std::max(-0.5, -0.9 * cl) : -0.5;
        if (dac > 0.5) rlx = 0.5 / dac;
        if (dac < lo) rlx = lo / dac;
    } else {
        dac = (clnew - cl_target) / (-cl_ac - cl_da);
        if (std::abs(dac) > 0.5 * rad) rlx = 0.5 * rad / std::abs(dac);
    }
    rms = 0;
    for (int pass = 0; pass < 2; pass++)
        for (int is = 1; is <= 2; is++) {
            Side& B = sd[is];
            for (int i = 2; i <= B.nbl; i++) {
                const int iv = ROW(is, i);
                const Mat32& d = vdel[iv];
                double dct = d[0][0] - dac * d[0][1], dth = d[1][0] - dac * d[1][1], dm = d[2][0] - dac * d[2][1];
                double due = un[iv] + dac * ua[iv] - B.ue[i], dds = (dm - B.ds[i] * due) / B.ue[i];
                if (!pass) {
                    for (double e : {i < B.itran ? dct / 10 : dct / B.ct[i], dth / B.th[i], dds / B.ds[i], std::abs(due) / 0.25}) {
                        rms += e * e;
                        if (rlx * e > 1.5) rlx = 1.5 / e;
                        if (rlx * e < -0.5) rlx = -0.5 / e;
                    }
                    continue;
                }
                B.ct[i] += rlx * dct, B.th[i] += rlx * dth, B.ds[i] += rlx * dds, B.ue[i] += rlx * due;
                if (i >= B.itran) B.ct[i] = std::min(B.ct[i], 0.25);
                double dsw = i > B.te ? wgap[i - B.te] : 0;
                B.ds[i] = limit_dstar(B.ds[i] - dsw, B.th[i], local_mach2(B.ue[i], gas.hinv.v), i <= B.te ? hk_min_wall : hk_min_wake) + dsw;
            }
            if (!pass) continue;
            for (int i = 3; i <= B.te; i++)
                if (B.ue[i - 1] > 0 && B.ue[i] <= 0) B.ue[i] = B.ue[i - 1];
            for (int i = 2; i <= B.nbl; i++) B.mass[i] = B.ds[i] * B.ue[i];
        }
    rms = std::sqrt(rms / (4.0 * (sd[1].nbl + sd[2].nbl)));
    (by_alpha ? cl : alpha) += rlx * dac;
}

std::optional<OperatingPoint> ViscousSolver::solve(bool alpha_given, double value, int max_iter, const Progress& prog, bool patient) {
    by_alpha = alpha_given;
    if (by_alpha) alpha = value * rad;
    else cl_target = value;
    inviscid();
    if (!std::isfinite(alpha) || std::abs(alpha) > 1.5) {
        alpha = 0, started = false;
        return std::nullopt;
    }
    OperatingPoint p;
    double cdp = 0;
    auto speeds = [&] {
        double ca = std::cos(alpha), sa = std::sin(alpha);
        for (int i = 1; i <= nt; i++) qinv[i] = ca * w->q1[i] + sa * w->q2[i], qinv_a[i] = ca * w->q2[i] - sa * w->q1[i];
    };
    bool ok = !c.viscous;
    if (c.viscous) {
        w = f->wake(alpha, c.wake_length);
        speeds();
        auto edge = [&] {
            for (int is = 1; is <= 2; is++)
                for (int i = 2; i <= sd[is].nbl; i++) sd[is].uinv[i] = sd[is].vti * qinv[PAN(is, i)], sd[is].uinv_a[i] = sd[is].vti * qinv_a[PAN(is, i)];
        };
        const bool fresh = !started;
        if (fresh) find_stagnation(), map_stations(), arc_lengths();
        edge();
        if (fresh)
            for (Side& B : sd) B.ue = B.uinv;
        influence();
        started = true;
        double best = 1e30, recent = 1e30;
        for (int it = 1; it <= max_iter && !prog.cancelled(); it++) {
            p.iterations = it;
            if (by_alpha) scale(cl);
            else scale(cl_target);
            gas_state();
            if (it == 1 && fresh) march(true);
            march(false);
            assemble();
            eliminate();
            update();
            if (!std::isfinite(rms) || !std::isfinite(alpha)) break;
            if (!by_alpha) speeds(), edge();
            for (int is = 1; is <= 2; is++)
                for (int i = 2; i <= sd[is].nbl; i++) qvis[PAN(is, i)] = sd[is].vti * sd[is].ue[i];
            for (int i = 1; i <= n; i++) gam[i] = qvis[i], gam_a[i] = qinv_a[i];
            int old = ist;
            move_stagnation();
            if (ist != old) influence();
            forces(gam, gam_a);
            if (rms < 1e-4) {
                ok = true;
                break;
            }
            // hopeless once ten more iterations have not halved the best residual
            recent = std::min(recent, rms);
            if (it % 10 == 0) {
                if (!patient && it >= 20 && rms > 1e-3 && recent >= 0.5 * best) break;
                best = std::min(best, recent), recent = 1e30;
            }
        }
        if (!ok) {
            started = false;
            return std::nullopt;
        }
        const Side& B = sd[2];
        double ue = B.ue[B.nbl], tk = gas.tk.v, uc = ue * (1 - tk) / (1 - tk * ue * ue);
        p.cd = 2 * B.th[B.nbl] * std::pow(uc, 0.5 * (5 + B.ds[B.nbl] / B.th[B.nbl]));
        double cdf = 0, ca = std::cos(alpha), sa = std::sin(alpha);
        for (int is = 1; is <= 2; is++)
            for (int i = 3; i <= sd[is].te; i++) {
                int a = PAN(is, i), b = PAN(is, i - 1);
                cdf += (sd[is].tau[i] + sd[is].tau[i - 1]) * ((f->x[a] - f->x[b]) * ca + (f->y[a] - f->y[b]) * sa);
            }
        cdp = p.cd - cdf;
        double cx = f->xte - f->xle, cy = f->yte - f->yle;
        for (int is = 1; is <= 2; is++) {
            double q = sst - sd[is].vti * xtr_x[is], X = seval(q, &f->x[1], &f->xp[1], &f->s[1], n), Y = seval(q, &f->y[1], &f->yp[1], &f->s[1], n);
            (is == 1 ? p.xtr_top : p.xtr_bot) = ((X - f->xle) * cx + (Y - f->yle) * cy) / (cx * cx + cy * cy);
        }
    }
    p.alpha = alpha / rad, p.cl = cl, p.cm = cm, p.cdp = cdp, p.re = c.viscous ? re : 0, p.mach = mach;
    Vec q = cp(c.viscous);
    p.cpmin = *std::min_element(q.begin(), q.end());
    if (!std::isfinite(p.cl + p.cd + p.cm)) return std::nullopt;
    return p;
}

Vec ViscousSolver::cp(bool viscous) const {
    Vec r(n);
    double ca = std::cos(alpha), sa = std::sin(alpha), a, b;
    for (int i = 1; i <= n; i++) karman_tsien(viscous ? qvis[i] : ca * f->g1[i] + sa * f->g2[i], mach, r[i - 1], a, b);
    return r;
}

BlSide ViscousSolver::side(int k) const {
    BlSide r;
    const Side& B = sd[std::min(k, 2)];
    if (!started) return r;
    for (int i = k == 3 ? B.te + 1 : 2, e = k == 3 ? B.nbl : B.te; i <= e; i++) {
        r.x.push_back(w->x[PAN(std::min(k, 2), i)]), r.ue.push_back(B.ue[i]), r.dstar.push_back(B.ds[i]), r.theta.push_back(B.th[i]);
        r.h.push_back(B.ds[i] / B.th[i]), r.cf.push_back(2 * B.tau[i]), r.n.push_back(B.ct[i]);
    }
    return r;
}

}  // namespace foiley
