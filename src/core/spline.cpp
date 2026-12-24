#include "core/spline.hpp"

namespace foiley {

void trisol(double* a, const double* b, double* c, double* d, int n) {
    for (int k = 1; k < n; k++) {
        c[k - 1] /= a[k - 1];
        d[k - 1] /= a[k - 1];
        a[k] -= b[k] * c[k - 1];
        d[k] -= b[k] * d[k - 1];
    }
    d[n - 1] /= a[n - 1];
    for (int k = n - 2; k >= 0; k--) d[k] -= c[k] * d[k + 1];
}

static void splind(const double* x, double* xs, const double* s, int n) {
    Vec a(n), b(n), c(n);
    for (int i = 1; i < n - 1; i++) {
        double dm = s[i] - s[i - 1], dp = s[i + 1] - s[i];
        b[i] = dp, a[i] = 2 * (dm + dp), c[i] = dm;
        xs[i] = 3 * ((x[i + 1] - x[i]) * dm / dp + (x[i] - x[i - 1]) * dp / dm);
    }
    a[0] = c[0] = b[n - 1] = 1;
    a[n - 1] = n == 2 ? 2 : 1;
    xs[0] = 2 * (x[1] - x[0]) / (s[1] - s[0]);
    xs[n - 1] = (n == 2 ? 3 : 2) * (x[n - 1] - x[n - 2]) / (s[n - 1] - s[n - 2]);
    trisol(a.data(), b.data(), c.data(), xs, n);
}

void segspl(const double* x, double* xs, const double* s, int n) {
    if (n < 2 || s[0] == s[1] || s[n - 1] == s[n - 2]) throw Error("the first or last contour point is repeated");
    int i0 = 0;
    for (int i = 1; i < n - 2; i++)
        if (s[i] == s[i + 1]) {
            splind(x + i0, xs + i0, s + i0, i - i0 + 1);
            i0 = i + 1;
        }
    splind(x + i0, xs + i0, s + i0, n - i0);
}

namespace {
struct Cell {
    int i;
    double ds, t, c1, c2, dx;
    Cell(double ss, const double* x, const double* xs, const double* s, int n) {
        int lo = 0;
        i = n - 1;
        while (i - lo > 1) {
            int m = (i + lo) / 2;
            (ss < s[m] ? i : lo) = m;
        }
        ds = s[i] - s[i - 1], t = (ss - s[i - 1]) / ds, dx = x[i] - x[i - 1];
        c1 = ds * xs[i - 1] - dx, c2 = ds * xs[i] - dx;
    }
    double d1() const { return dx + (1 - 4 * t + 3 * t * t) * c1 + t * (3 * t - 2) * c2; }
    double d2() const { return (6 * t - 4) * c1 + (6 * t - 2) * c2; }
};
}  // namespace

double seval(double ss, const double* x, const double* xs, const double* s, int n) {
    Cell c(ss, x, xs, s, n);
    return c.t * x[c.i] + (1 - c.t) * x[c.i - 1] + (c.t - c.t * c.t) * ((1 - c.t) * c.c1 - c.t * c.c2);
}
double deval(double ss, const double* x, const double* xs, const double* s, int n) {
    Cell c(ss, x, xs, s, n);
    return c.d1() / c.ds;
}
double d2val(double ss, const double* x, const double* xs, const double* s, int n) {
    Cell c(ss, x, xs, s, n);
    return c.d2() / (c.ds * c.ds);
}

Curve::Curve(Vec x_, Vec y_) : x(std::move(x_)), y(std::move(y_)) {
    int n = int(x.size());
    s.resize(n), xs.resize(n), ys.resize(n);
    for (int i = 1; i < n; i++) s[i] = s[i - 1] + std::hypot(x[i] - x[i - 1], y[i] - y[i - 1]);
    segspl(x.data(), xs.data(), s.data(), n);
    segspl(y.data(), ys.data(), s.data(), n);
}

double Curve::curvature(double t) const {
    Cell cx(t, x.data(), xs.data(), s.data(), n()), cy(t, y.data(), ys.data(), s.data(), n());
    double xd = cx.d1(), yd = cy.d1();
    double sd = std::max(std::hypot(xd, yd), 0.001 * cx.ds);
    return (xd * cy.d2() - yd * cx.d2()) / (sd * sd * sd);
}

double Curve::leading_edge() const {
    int n = this->n(), i = 2;
    double eps = (s[n - 1] - s[0]) * 1e-5, xt = 0.5 * (x[0] + x[n - 1]), yt = 0.5 * (y[0] + y[n - 1]);
    for (; i < n - 2; i++)
        if ((x[i] - xt) * (x[i + 1] - x[i]) + (y[i] - yt) * (y[i + 1] - y[i]) < 0) break;
    double t = s[i];
    if (s[i] == s[i - 1]) return t;
    for (int k = 0; k < 50; k++) {
        double cx = px(t) - xt, cy = py(t) - yt, xd = dx(t), yd = dy(t);
        double r = cx * xd + cy * yd;
        double rs = xd * xd + yd * yd + cx * d2val(t, x.data(), xs.data(), s.data(), n) + cy * d2val(t, y.data(), ys.data(), s.data(), n);
        double lim = 0.02 * std::abs(cx + cy), dt = std::clamp(-r / rs, -lim, lim);
        t += dt;
        if (std::abs(dt) < eps) return t;
    }
    return s[i];
}

}  // namespace foiley
