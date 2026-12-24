#include "foil/panel.hpp"

namespace foiley {
namespace {

constexpr double hopi = 0.5 / pi, qopi = 0.25 / pi;

/// A field point in the frame of the panel from node o to node p.
struct Local {
    double dsi, sx, sy, x1, x2, yy, r1, r2, g1 = 0, g2 = 0, t1 = 0, t2 = 0, sgn, branch;
    Local(const Vec& x, const Vec& y, int o, int p, double xi, double yi, bool skip1, bool skip2, bool on_line, double side) {
        double dx = x[p] - x[o], dy = y[p] - y[o];
        dsi = 1 / std::sqrt(dx * dx + dy * dy);
        sx = dx * dsi, sy = dy * dsi;
        double rx1 = xi - x[o], ry1 = yi - y[o], rx2 = xi - x[p], ry2 = yi - y[p];
        x1 = sx * rx1 + sy * ry1, x2 = sx * rx2 + sy * ry2, yy = sx * ry1 - sy * rx1;
        r1 = rx1 * rx1 + ry1 * ry1, r2 = rx2 * rx2 + ry2 * ry2;
        sgn = on_line || yy >= 0 ? 1 : -1;
        branch = side * (0.5 - 0.5 * sgn) * pi;
        if (!skip1 && r1 > 0) g1 = std::log(r1), t1 = theta(x1);
        if (!skip2 && r2 > 0) g2 = std::log(r2), t2 = theta(x2);
    }
    double theta(double X) const { return std::atan2(sgn * X, sgn * yy) + branch; }
};

/// Linear source panel o-p split at its midpoint; m and q are the neighbours used for the end slopes.
void source_panel(const Vec& x, const Vec& y, const Local& L, int m, int o, int p, int q, double apan, double nxi, double nyi, Vec& psi, Vec& qt) {
    double x0 = 0.5 * (L.x1 + L.x2), r0 = x0 * x0 + L.yy * L.yy, g0 = std::log(r0), t0 = L.theta(x0);
    double xn = L.sx * nxi + L.sy * nyi, yn = L.sx * nyi - L.sy * nxi;
    auto half = [&](double xa, double ta, double ga, double ra, double xb, double tb, double gb, double rb, double& ps, double& pd, double& psn, double& pdn) {
        double yy = L.yy, di = 1 / (xa - xb);
        ta -= apan, tb -= apan;
        ps = xb * tb - xa * ta + 0.5 * yy * (ga - gb);
        pd = ((xa + xb) * ps + ra * ta - rb * tb + (xb - xa) * yy) * di;
        double psyy = 0.5 * (ga - gb);
        double pdxa = ((xa + xb) * -ta + ps + 2 * xa * ta - pd) * di, pdxb = ((xa + xb) * tb + ps - 2 * xb * tb + pd) * di;
        double pdyy = ((xa + xb) * psyy + 2 * (xb - xa + yy * (ta - tb))) * di;
        psn = (tb - ta) * xn + psyy * yn;
        pdn = (pdxa + pdxb) * xn + pdyy * yn;
    };
    double ps, pd, sn, dn;
    half(L.x1, L.t1, L.g1, L.r1, x0, t0, g0, r0, ps, pd, sn, dn);
    double di = L.dsi, dm = 1 / std::hypot(x[p] - x[m], y[p] - y[m]);
    psi[m] += qopi * (pd - ps) * dm, psi[o] -= qopi * (ps + pd) * di, psi[p] += qopi * (ps * (di + dm) + pd * (di - dm));
    qt[m] += qopi * (dn - sn) * dm, qt[o] -= qopi * (sn + dn) * di, qt[p] += qopi * (sn * (di + dm) + dn * (di - dm));
    half(x0, t0, g0, r0, L.x2, L.t2, L.g2, L.r2, ps, pd, sn, dn);
    double dp = 1 / std::hypot(x[q] - x[o], y[q] - y[o]);
    psi[o] -= qopi * (ps * (dp + di) + pd * (dp - di)), psi[p] += qopi * (ps - pd) * di, psi[q] += qopi * (ps + pd) * dp;
    qt[o] -= qopi * (sn * (dp + di) + dn * (dp - di)), qt[p] += qopi * (sn - dn) * di, qt[q] += qopi * (sn + dn) * dp;
}

/// Linear vortex panel: psi for the sum and difference of the end strengths, and their gradients in panel axes.
struct VortexPanel {
    double ps, pd, sx, sy, dx, dy;
    explicit VortexPanel(const Local& L) {
        double x1 = L.x1, x2 = L.x2, di = 1 / (x1 - x2);
        ps = 0.5 * x1 * L.g1 - 0.5 * x2 * L.g2 + x2 - x1 + L.yy * (L.t1 - L.t2);
        pd = ((x1 + x2) * ps + 0.5 * (L.r2 * L.g2 - L.r1 * L.g1 + x1 * x1 - x2 * x2)) * di;
        sx = 0.5 * (L.g1 - L.g2), sy = L.t1 - L.t2;
        dx = ((x1 + x2) * sx + 2 * ps - x1 * L.g1 + x2 * L.g2) * di;
        dy = ((x1 + x2) * sy - L.yy * (L.g1 - L.g2)) * di;
    }
};

void setexp(Vec& s, double ds1, double smax, int nn) {
    double sigma = smax / ds1, r = nn - 1, a = r * (r - 1) * (r - 2) / 6, b = r * (r - 1) / 2, c = r - sigma;
    double q = (-b + std::sqrt(std::max(b * b - 4 * a * c, 0.0))) / (2 * a) + 1;
    if (q != 1)
        for (int k = 0; k < 100; k++) {
            double sg = (std::pow(q, r) - 1) / (q - 1);
            double res = std::pow(sg, 1 / r) - std::pow(sigma, 1 / r);
            double dr = std::pow(sg, 1 / r) / r * (r * std::pow(q, r - 1) - sg) / (std::pow(q, r) - 1), d = -res / dr;
            q += d;
            if (std::abs(d) < 1e-5) break;
        }
    s[1] = 0;
    for (int i = 2; i <= nn; i++, ds1 *= q) s[i] = s[i - 1] + ds1;
}

}  // namespace

// Paneling by curvature (PANGEN).
void PanelFoil::pangen(const Vec& xin, const Vec& yin, const Paneling& P) {
    Curve c(xin, yin);
    const int nb = c.n();
    const double smax = c.s[nb - 1], sbref = 0.5 * smax, sble = c.leading_edge();
    auto sb = [&](int i) { return c.s[i - 1]; };
    int ible = 0;
    for (int i = 1; i < nb; i++)
        if (sble == sb(i) && sble == sb(i + 1)) {
            ible = i;
            break;
        }
    Vec w1(nb + 1), w2(nb + 1), w3(nb + 1), w5(nb + 1), w6(nb + 1);
    for (int i = 1; i <= nb; i++) w5[i] = std::abs(c.curvature(sb(i))) * sbref;
    const double cvle = std::abs(c.curvature(sble)) * sbref;
    double cvavg = 0;
    for (int k = -3; k <= 3; k++) cvavg += std::abs(c.curvature(sble + k / 3.0 * sbref / std::max(cvle, 20.0))) * sbref / 7;
    if (ible) cvavg = 10;
    const double cc = 6 * P.le_bunching;
    w5[1] = w5[nb] = cvavg * P.te_ratio;
    const double smool = std::max(1 / std::max(cvavg, 20.0), 0.25 / (P.panels / 2)), sm2 = sq2(smool * sbref);
    // smooth the curvature, with the leading-edge value held at the nose
    w2[1] = w2[nb] = 1;
    for (int i = 2; i < nb; i++) {
        double dm = sb(i) - sb(i - 1), dp = sb(i + 1) - sb(i), dso = 0.5 * (dm + dp);
        w2[i] = 1;
        if (dm != 0 && dp != 0) w1[i] = -sm2 / dm / dso, w2[i] += sm2 * (1 / dp + 1 / dm) / dso, w3[i] = -sm2 / dp / dso;
    }
    for (int i = 2; i < nb; i++) {
        if (sb(i) == sble || i == ible || i == ible + 1) {
            w1[i] = w3[i] = 0, w2[i] = 1, w5[i] = cvle;
        } else if (sb(i - 1) < sble && sb(i) > sble) {
            double dm = sb(i - 1) - sb(i - 2), dp = sble - sb(i - 1), dso = 0.5 * (dm + dp);
            w1[i - 1] = -sm2 / dm / dso, w2[i - 1] = sm2 * (1 / dp + 1 / dm) / dso + 1, w3[i - 1] = 0, w5[i - 1] += sm2 * cvle / (dp * dso);
            dm = sb(i) - sble, dp = sb(i + 1) - sb(i), dso = 0.5 * (dm + dp);
            w1[i] = 0, w2[i] = sm2 * (1 / dp + 1 / dm) / dso + 1, w3[i] = -sm2 / dp / dso, w5[i] += sm2 * cvle / (dm * dso);
            break;
        }
    }
    trisol(&w2[1], &w1[1], &w3[1], &w5[1], ible ? ible : nb);
    if (ible) trisol(&w2[ible + 1], &w1[ible + 1], &w3[ible + 1], &w5[ible + 1], nb - ible);
    double cvmax = 0;
    for (int i = 1; i <= nb; i++) cvmax = std::max(cvmax, std::abs(w5[i]));
    for (int i = 1; i <= nb; i++) w5[i] /= cvmax;
    segspl(&w5[1], &w6[1], c.s.data(), nb);

    // Newton iteration for equal ds * (1 + C * curvature) on a five times finer grid
    const int fine = 5, nn = fine * (P.panels - 1) + 1;
    const double rtf = (0.667 - 1) * 2 + 1;
    Vec t(nn + 2), a(nn + 2), b(nn + 2), u(nn + 2), r(nn + 2);
    int nn1 = 0;
    t[1] = 0, t[nn] = smax;
    if (!ible) {
        double ds = smax / (nn - 3 + 2 * rtf);
        for (int i = 2; i < nn; i++) t[i] = ds * (i - 2 + rtf);
    } else {
        nn1 = fine * (P.panels * ible / nb - 1) + 1;
        double d1 = sble / (nn1 - 2 + rtf), d2 = (smax - sble) / (nn - nn1 - 1 + rtf);
        for (int i = 2; i <= nn1; i++) t[i] = d1 * (i - 2 + rtf);
        for (int i = 2; i < nn - nn1 + 1; i++) t[i - 1 + nn1] = sble + d2 * (i - 2 + rtf);
    }
    auto cv = [&](double s) { return std::pair(seval(s, &w5[1], &w6[1], c.s.data(), nb), deval(s, &w5[1], &w6[1], c.s.data(), nb)); };
    for (int it = 0; it < 20; it++) {
        auto [c1, d1] = cv(t[1]);
        auto [c2, d2] = cv(t[2]);
        double av = std::hypot(c1, c2), av1 = av ? d1 * c1 / av : 0, av2 = av ? d2 * c2 / av : 0;
        for (int i = 2; i < nn; i++) {
            double dm = t[i] - t[i - 1], dp = t[i] - t[i + 1];
            auto [c3, d3] = cv(t[i + 1]);
            double ap = std::hypot(c3, c2), ap2 = ap ? d2 * c2 / ap : 0, ap3 = ap ? d3 * c3 / ap : 0;
            double fm = cc * av + 1, fp = cc * ap + 1;
            a[i] = -fm + cc * dm * av1, b[i] = fp + fm + cc * (dp * ap2 + dm * av2), u[i] = -fp + cc * dp * ap3, r[i] = -(dp * fp + dm * fm);
            c2 = c3, d2 = d3, av = ap, av1 = ap2, av2 = ap3;
        }
        b[1] = b[nn] = 1, u[1] = r[1] = a[nn] = r[nn] = 0;
        r[2] = -(t[2] - t[1] + rtf * (t[2] - t[3])), a[2] = -1, b[2] = 1 + rtf, u[2] = -rtf;
        r[nn - 1] = -(t[nn - 1] - t[nn] + rtf * (t[nn - 1] - t[nn - 2])), u[nn - 1] = -1, b[nn - 1] = 1 + rtf, a[nn - 1] = -rtf;
        if (ible) a[nn1] = u[nn1] = 0, b[nn1] = 1, r[nn1] = sble - t[nn1];
        trisol(&b[1], &a[1], &u[1], &r[1], nn);
        double rlx = 1, dmax = 0;
        for (int i = 1; i < nn; i++) {
            double ds = t[i + 1] - t[i], dd = r[i + 1] - r[i], q = 1 + rlx * dd / ds;
            if (q > 4) rlx = 3 * ds / dd;
            if (q < 0.2) rlx = -0.8 * ds / dd;
            dmax = std::max(dmax, std::abs(r[i]));
        }
        for (int i = 2; i < nn; i++) t[i] += rlx * r[i];
        if (dmax < 1e-3) break;
    }
    Vec sn;
    for (int i = 0; i < P.panels; i++) sn.push_back(t[fine * i + 1]);
    x = {0}, y = {0};
    std::vector<int> corner;  // nodes that sit on a repeated input point
    for (int ib = 1; ib < nb; ib++)
        if (sb(ib) == sb(ib + 1)) {
            size_t i = std::upper_bound(sn.begin(), sn.end(), sb(ib)) - sn.begin();
            sn.insert(sn.begin() + i, sb(ib));
            if (i >= 2) sn[i - 1] = 0.5 * (sn[i] + sn[i - 2]);
            if (i + 2 < sn.size()) sn[i + 1] = 0.5 * (sn[i] + sn[i + 2]);
        }
    for (double v : sn) x.push_back(c.px(v)), y.push_back(c.py(v));
}

PanelFoil::PanelFoil(const Vec& xb, const Vec& yb, const Paneling& p) {
    if (p.preserve) {
        x = {0}, y = {0};
        for (size_t i = 0; i < xb.size(); i++)
            if (!i || xb[i] != xb[i - 1] || yb[i] != yb[i - 1]) x.push_back(xb[i]), y.push_back(yb[i]);
    } else {
        pangen(xb, yb, p);
    }
    n = int(x.size()) - 1;
    if (n < 10) throw Error("fewer than 10 panel nodes");
    Curve c(Vec(x.begin() + 1, x.end()), Vec(y.begin() + 1, y.end()));
    auto one = [](Vec v) {
        v.insert(v.begin(), 0.0);
        return v;
    };
    sle = c.leading_edge(), xle = c.px(sle), yle = c.py(sle);
    s = one(c.s), xp = one(c.xs), yp = one(c.ys);
    xte = 0.5 * (x[1] + x[n]), yte = 0.5 * (y[1] + y[n]);
    chord = std::hypot(xte - xle, yte - yle);
    nx.assign(n + 1, 0), ny = nx, apan = nx;
    for (int i = 1; i <= n; i++) {
        double m = std::hypot(xp[i], yp[i]);
        nx[i] = m ? yp[i] / m : -1, ny[i] = m ? -xp[i] / m : 0;
    }
    double dxt = x[1] - x[n], dyt = y[1] - y[n], dxs = 0.5 * (xp[n] - xp[1]), dys = 0.5 * (yp[n] - yp[1]);
    ante = dxs * dyt - dys * dxt, aste = dxs * dxt + dys * dyt, dste = std::hypot(dxt, dyt);
    sharp = dste < 1e-4 * chord;
    for (int i = 1; i < n; i++) apan[i] = std::atan2(x[i + 1] - x[i], y[i] - y[i + 1]);
    apan[n] = sharp ? pi : std::atan2(x[n] - x[1], y[1] - y[n]) + pi;

    // unit vorticity solutions for alpha = 0 and 90 deg (GGCALC)
    ld = n + 2;
    lu.assign(size_t(ld) * ld, 0), surf.assign(size_t(ld) * (n + 1), 0), piv.assign(ld, 0);
    g1.assign(ld, 0), g2.assign(ld, 0);
    parallel_for((n + 7) / 8, [&](size_t k) {
        Influence o;
        for (int i = int(k) * 8 + 1; i <= std::min(n, int(k) * 8 + 8); i++) {
            surface_influence(i, x[i], y[i], nx[i], ny[i], o);
            for (int j = 1; j <= n; j++) lu[i * ld + j] = o.psi_g[j], surf[j * ld + i] = -o.psi_m[j];
            lu[i * ld + n + 1] = -1;
            g1[i] = -y[i], g2[i] = x[i];
        }
    });
    lu[(n + 1) * ld + 1] = lu[(n + 1) * ld + n] = 1;
    if (sharp) {
        // zero speed just inside the trailing edge, along its bisector
        double a1 = std::atan2(-yp[1], -xp[1]), a2 = std::atan2(yp[n], xp[n]);
        a2 = a1 + std::remainder(a2 - a1, 2 * pi);
        double ab = 0.5 * (a1 + a2), cb = std::cos(ab), sn = std::sin(ab);
        double d = 0.1 * std::min(std::hypot(x[1] - x[2], y[1] - y[2]), std::hypot(x[n] - x[n - 1], y[n] - y[n - 1]));
        Influence o;
        surface_influence(0, xte - d * cb, yte - d * sn, -sn, cb, o);
        for (int j = 1; j <= n; j++) lu[n * ld + j] = o.q_g[j], surf[j * ld + n] = -o.q_m[j];
        lu[n * ld + n + 1] = 0;
        g1[n] = -cb, g2[n] = -sn;
    }
    const int N = n + 1;
    Vec scale(N + 1);
    for (int i = 1; i <= N; i++) {
        double m = 0;
        for (int j = 1; j <= N; j++) m = std::max(m, std::abs(lu[i * ld + j]));
        scale[i] = 1 / m;
    }
    for (int j = 1; j <= N; j++) {
        int im = j;
        double best = 0;
        for (int i = j; i <= N; i++)
            if (double v = scale[i] * std::abs(lu[i * ld + j]); v >= best) best = v, im = i;
        if (im != j) std::swap_ranges(&lu[im * ld + 1], &lu[im * ld + 1] + N, &lu[j * ld + 1]), scale[im] = scale[j];
        piv[j] = im;
        const double* rj = &lu[j * ld];
        for (int i = j + 1; i <= N; i++) {
            double* ri = &lu[i * ld];
            double l = ri[j] /= rj[j];
            for (int k = j + 1; k <= N; k++) ri[k] -= l * rj[k];
        }
    }
    solve(g1.data(), 1, ld), solve(g2.data(), 1, ld);
    parallel_for((n + 7) / 8, [&](size_t k) {
        int j0 = 1 + 8 * int(k);
        solve(&surf[j0 * ld], std::min(8, n - j0 + 1), ld);
    });
}

/// Solves for `columns` right-hand sides (1-based columns `stride` apart), eight at a time.
void PanelFoil::solve(double* b, int columns, int stride) const {
    const int N = n + 1;
    Vec w(size_t(N + 1) * 8);
    for (int c0 = 0; c0 < columns; c0 += 8) {
        int nc = std::min(8, columns - c0);
        double* B = b + size_t(c0) * stride;
        std::fill(w.begin(), w.end(), 0.0);
        for (int c = 0; c < nc; c++)
            for (int i = 1; i <= N; i++) w[i * 8 + c] = B[size_t(c) * stride + i];
        for (int i = 1; i <= N; i++)
            if (piv[i] != i) std::swap_ranges(&w[i * 8], &w[i * 8] + 8, &w[piv[i] * 8]);
        // the rows were swapped in full while factoring, so the permutation comes first
        for (int pass = 0; pass < 2; pass++)
            for (int q = 1; q <= N; q++) {
                int i = pass ? N + 1 - q : q;
                const double* r = &lu[i * ld];
                double a[8];
                std::copy_n(&w[i * 8], 8, a);
                for (int j = pass ? i + 1 : 1, e = pass ? N : i - 1; j <= e; j++)
                    for (int c = 0; c < 8; c++) a[c] -= r[j] * w[j * 8 + c];
                for (int c = 0; c < 8; c++) w[i * 8 + c] = pass ? a[c] / r[i] : a[c];
            }
        for (int c = 0; c < nc; c++)
            for (int i = 1; i <= N; i++) B[size_t(c) * stride + i] = w[i * 8 + c];
    }
}

void PanelFoil::surface_influence(int io, double xi, double yi, double nxi, double nyi, Influence& o) const {
    for (Vec* v : {&o.psi_g, &o.q_g, &o.psi_m, &o.q_m}) v->assign(n + 1, 0);
    bool on = io >= 1 && io <= n;
    double scs = sharp ? 1 : ante / dste, sds = sharp ? 0 : aste / dste;
    for (int jo = 1; jo <= n; jo++) {
        int jp = jo == n ? 1 : jo + 1;
        double len2 = sq2(x[jo] - x[jp]) + sq2(y[jo] - y[jp]);
        if (jo == n && len2 < sq2(1e-5 * (s[n] - s[1]))) break;
        if (len2 == 0) continue;
        Local L(x, y, jo, jp, xi, yi, io == jo, io == jp, on, 1);
        double xn = L.sx * nxi + L.sy * nyi, yn = L.sx * nyi - L.sy * nxi;
        VortexPanel v(L);
        if (jo == n) {  // trailing-edge gap: a constant source and vortex panel
            double t1 = L.t1 - apan[jo], t2 = L.t2 - apan[jo];
            double ps = 0.5 * L.yy * (L.g1 - L.g2) + L.x2 * t2 - L.x1 * t1, psn = (t2 - t1) * xn + 0.5 * (L.g1 - L.g2) * yn;
            double d = hopi * 0.5 * (ps * scs - v.ps * sds), dn = hopi * 0.5 * (psn * scs - (v.sx * xn + v.sy * yn) * sds);
            o.psi_g[jo] -= d, o.psi_g[jp] += d, o.q_g[jo] -= dn, o.q_g[jp] += dn;
            break;
        }
        source_panel(x, y, L, std::max(jo - 1, 1), jo, jp, std::min(jp + 1, n), apan[jo], nxi, nyi, o.psi_m, o.q_m);
        double sn = v.sx * xn + v.sy * yn, dn = v.dx * xn + v.dy * yn;
        o.psi_g[jo] += qopi * (v.ps - v.pd), o.psi_g[jp] += qopi * (v.ps + v.pd);
        o.q_g[jo] += qopi * (sn - dn), o.q_g[jp] += qopi * (sn + dn);
    }
}

void PanelFoil::wake_influence(const Wake& w, int io, double xi, double yi, double nxi, double nyi, Influence& o) const {
    int nt = n + w.nw;
    o.psi_m.assign(nt + 1, 0), o.q_m.assign(nt + 1, 0);
    for (int jo = n + 1; jo < nt; jo++) {
        Local L(w.x, w.y, jo, jo + 1, xi, yi, io == jo, io == jo + 1, io > n, -1);
        source_panel(w.x, w.y, L, std::max(jo - 1, n + 1), jo, jo + 1, std::min(jo + 2, nt), w.apan[jo], nxi, nyi, o.psi_m, o.q_m);
    }
}

/// Gradient of the stream function at alpha = 0 (first two) and 90 deg.
std::array<double, 4> PanelFoil::gradient(int io, double xi, double yi) const {
    std::array<double, 4> q{0, 1, -1, 0};
    double scs = sharp ? 1 : ante / dste, sds = sharp ? 0 : aste / dste;
    for (int jo = 1; jo <= n; jo++) {
        int jp = jo == n ? 1 : jo + 1;
        double len2 = sq2(x[jo] - x[jp]) + sq2(y[jo] - y[jp]);
        if (jo == n && len2 < sq2(1e-5 * (s[n] - s[1]))) break;
        if (len2 == 0) continue;
        Local L(x, y, jo, jp, xi, yi, io == jo, io == jp, false, 1);
        VortexPanel v(L);
        for (int k = 0; k < 2; k++) {
            const Vec& g = k ? g2 : g1;
            double sum = g[jp] + g[jo], dif = g[jp] - g[jo], a, b;
            if (jo == n) {
                double t = L.t2 - L.t1, sg = 0.5 * scs * dif, gm = -0.5 * sds * dif;
                a = hopi * (t * sg + v.sx * gm), b = hopi * (0.5 * (L.g1 - L.g2) * sg + v.sy * gm);
            } else {
                a = qopi * (sum * v.sx + dif * v.dx), b = qopi * (sum * v.sy + dif * v.dy);
            }
            q[2 * k] += a * L.sx - b * L.sy, q[2 * k + 1] += a * L.sy + b * L.sx;
        }
    }
    return q;
}

std::shared_ptr<const Wake> PanelFoil::wake(double alpha, double length) const {
    // the wake hardly moves within half a degree, and its speeds follow alpha exactly, so whole degrees serve all
    alpha = std::round(alpha / rad) * rad;
    double key = alpha + 1000 * length;
    {
        std::lock_guard g(cache_m);
        for (size_t i = 0; i < cache.size(); i++)
            if (cache[i].first == key) {
                auto e = cache[i];
                cache.erase(cache.begin() + i);
                cache.push_back(e);
                return e.second;
            }
    }
    std::shared_ptr<const Wake> w = build_wake(alpha, length);
    std::lock_guard g(cache_m);
    if (cache.size() >= 200) cache.erase(cache.begin());
    cache.emplace_back(key, w);
    return w;
}

std::shared_ptr<Wake> PanelFoil::build_wake(double alpha, double length) const {
    auto p = std::make_shared<Wake>();
    Wake& w = *p;
    const int nw = w.nw = n / 12 + 10 * int(length), nt = n + nw;
    w.n = n, w.alpha = alpha;
    double ca = std::cos(alpha), sa = std::sin(alpha);
    w.x = x, w.y = y, w.s = s, w.nx = nx, w.ny = ny, w.apan = apan, w.q1 = g1, w.q2 = g2;
    for (Vec* v : {&w.x, &w.y, &w.s, &w.nx, &w.ny, &w.apan, &w.q1, &w.q2}) v->resize(nt + 2);
    // trajectory: follow the streamline from the trailing edge
    Vec sn(nw + 1);
    setexp(sn, 0.5 * (s[2] - s[1] + s[n] - s[n - 1]), length * chord, nw);
    double sx = 0.5 * (yp[n] - yp[1]), sy = 0.5 * (xp[1] - xp[n]), m = std::hypot(sx, sy);
    w.nx[n + 1] = sx / m, w.ny[n + 1] = sy / m;
    w.x[n + 1] = xte - 1e-4 * w.ny[n + 1], w.y[n + 1] = yte + 1e-4 * w.nx[n + 1], w.s[n + 1] = s[n];
    w.q1[n + 1] = g1[n], w.q2[n + 1] = g2[n];
    for (int i = n + 1; i <= nt; i++) {
        if (i > n + 1) {
            double ds = sn[i - n] - sn[i - n - 1];
            w.x[i] = w.x[i - 1] - ds * w.ny[i], w.y[i] = w.y[i - 1] + ds * w.nx[i], w.s[i] = w.s[i - 1] + ds;
        }
        auto q = gradient(i, w.x[i], w.y[i]);
        if (i > n + 1) w.q1[i] = q[0] * w.nx[i] + q[1] * w.ny[i], w.q2[i] = q[2] * w.nx[i] + q[3] * w.ny[i];
        if (i == nt) break;
        double px = ca * q[0] + sa * q[2], py = ca * q[1] + sa * q[3], g = std::hypot(px, py);
        w.nx[i + 1] = -px / g, w.ny[i + 1] = -py / g, w.apan[i] = std::atan2(py, px);
    }
    // source influence (QDCALC): surface nodes first, then the wake, which also feels the changed surface vorticity
    const int L = w.ld = nt + 1;
    w.dij.assign(size_t(L) * L, 0);
    Vec col(size_t(ld) * nw);
    Influence o;
    for (int i = 1; i <= n; i++) {
        if (sharp && i == n) break;
        wake_influence(w, i, x[i], y[i], nx[i], ny[i], o);
        for (int j = 0; j < nw; j++) col[size_t(j) * ld + i] = -o.psi_m[n + 1 + j];
    }
    solve(col.data(), nw, ld);
    for (int i = 1; i <= n; i++) {
        double* d = &w.dij[size_t(i) * L];
        for (int j = 1; j <= n; j++) d[j] = surf[size_t(j) * ld + i];
        for (int j = 0; j < nw; j++) d[n + 1 + j] = col[size_t(j) * ld + i];
    }
    std::copy_n(&w.dij[size_t(n) * L], L, &w.dij[size_t(n + 1) * L]);
    for (int i = n + 2; i <= nt; i++) {
        double* d = &w.dij[size_t(i) * L];
        surface_influence(i, w.x[i], w.y[i], w.nx[i], w.ny[i], o);
        std::copy_n(&o.q_m[1], n, d + 1);
        Vec cg = o.q_g;
        wake_influence(w, i, w.x[i], w.y[i], w.nx[i], w.ny[i], o);
        std::copy_n(&o.q_m[n + 1], nw, d + n + 1);
        for (int k = 1; k <= n; k++) {
            const double *r = &w.dij[size_t(k) * L], g = cg[k];
            for (int j = 1; j <= nt; j++) d[j] += g * r[j];
        }
    }
    return p;
}

}  // namespace foiley
