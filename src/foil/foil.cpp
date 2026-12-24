#include "foil/foil.hpp"

#include <complex>
#include <filesystem>

#include "naca6_table.hpp"

namespace foiley {
namespace {

constexpr int stations = 100;
const Vec& cosine() {
    static const Vec v = distribution(Spacing::Cosine, stations);
    return v;
}
bool digits(const std::string& s) { return !s.empty() && s.find_first_not_of("0123456789") == s.npos; }

/// Camber line and thickness at the cosine stations, edited by `f(x, camber, thickness)`.
template <class F>
Foil edit(const Foil& foil, F f) {
    auto [u, l] = foil.surfaces(cosine());
    for (int i = 0; i <= stations; i++) {
        double c = 0.5 * (u[i] + l[i]), t = u[i] - l[i];
        f(cosine()[i], c, t);
        u[i] = c + 0.5 * t, l[i] = c - 0.5 * t;
    }
    Foil r = Foil::from_surfaces(foil.name, cosine(), u, l);
    r.hinge = foil.hinge;
    return r;
}

}  // namespace

void solve_dense(std::vector<Vec>& a, Vec& b) {
    int n = int(b.size());
    for (int p = 0; p < n; p++) {
        int m = p;
        for (int i = p + 1; i < n; i++)
            if (std::abs(a[i][p]) > std::abs(a[m][p])) m = i;
        std::swap(a[m], a[p]), std::swap(b[m], b[p]);
        if (a[p][p] == 0) throw Error("singular system");
        for (int i = p + 1; i < n; i++) {
            double l = a[i][p] / a[p][p];
            if (l == 0) continue;
            for (int k = p; k < n; k++) a[i][k] -= l * a[p][k];
            b[i] -= l * b[p];
        }
    }
    for (int p = n - 1; p >= 0; p--) {
        for (int k = p + 1; k < n; k++) b[p] -= a[p][k] * b[k];
        b[p] /= a[p][p];
    }
}

Vec least_squares(const std::vector<Vec>& a0, const Vec& b0) {
    // modified Gram-Schmidt QR, stable enough for the Bernstein bases used here
    size_t m = a0.size(), n = a0[0].size();
    std::vector<Vec> q(n, Vec(m)), r(n, Vec(n));
    Vec b = b0, x(n);
    for (size_t j = 0; j < n; j++)
        for (size_t i = 0; i < m; i++) q[j][i] = a0[i][j];
    for (size_t j = 0; j < n; j++) {
        double s = 0;
        for (double v : q[j]) s += v * v;
        r[j][j] = std::sqrt(s);
        if (r[j][j] < 1e-14) throw Error("the least-squares fit is singular");
        for (double& v : q[j]) v /= r[j][j];
        for (size_t k = j + 1; k < n; k++) {
            for (size_t i = 0; i < m; i++) r[j][k] += q[j][i] * q[k][i];
            for (size_t i = 0; i < m; i++) q[k][i] -= r[j][k] * q[j][i];
        }
        for (size_t i = 0; i < m; i++) x[j] += q[j][i] * b[i];
        for (size_t i = 0; i < m; i++) b[i] -= x[j] * q[j][i];
    }
    for (size_t j = n; j-- > 0;) {
        for (size_t k = j + 1; k < n; k++) x[j] -= r[j][k] * x[k];
        x[j] /= r[j][j];
    }
    return x;
}

// ---- measurements --------------------------------------------------------------------------------

int Foil::nose() const { return int(std::min_element(x.begin(), x.end()) - x.begin()); }

void Foil::check() const {
    if (x.size() != y.size() || x.size() < 10) throw Error("'" + name + "': an airfoil needs at least 10 points");
    if (x.size() > 2000) throw Error("'" + name + "': more than 2000 points");
    for (size_t i = 0; i < x.size(); i++)
        if (!std::isfinite(x[i]) || !std::isfinite(y[i])) throw Error("'" + name + "': coordinates must be finite numbers");
    int k = nose();
    if (k < 3 || k > int(x.size()) - 4) throw Error("'" + name + "' is not an airfoil contour from trailing edge to trailing edge");
}

std::pair<Vec, Vec> Foil::surfaces(const Vec& xc) const {
    Curve c(x, y);
    const int k0 = nose();
    double lo = c.s[k0 - 1], hi = c.s[k0 + 1];  // the foremost point of the curve lies between file points
    for (int k = 0; k < 45; k++) {
        double m = 0.5 * (lo + hi);
        (c.dx(m) < 0 ? lo : hi) = m;
    }
    const double sle = 0.5 * (lo + hi), x0 = c.px(sle), x1 = std::max(x.front(), x.back());
    std::pair<Vec, Vec> r;
    for (double t : xc) {
        double X = x0 + std::clamp(t, 0.0, 1.0) * (x1 - x0);
        for (int side = 0; side < 2; side++) {
            double te = side ? c.s.back() : 0, a = sle, b = te;  // bisection: x rises from a to b
            for (int k = 0; k < 45; k++) {
                double m = 0.5 * (a + b);
                (c.px(m) < X ? a : b) = m;
            }
            (side ? r.second : r.first).push_back(c.py(t >= 1 ? te : 0.5 * (a + b)));
        }
    }
    return r;
}

double Foil::camber(double xc) const {
    auto [u, l] = surfaces({xc});
    return 0.5 * (u[0] + l[0]);
}
double Foil::camber_slope(double xc) const {
    double a = std::max(xc - 0.01, 0.0), b = std::min(xc + 0.01, 1.0);
    auto [u, l] = surfaces({a, b});
    return 0.5 * (u[1] + l[1] - u[0] - l[0]) / (b - a);
}
double Foil::thickness(double xc) const {
    auto [u, l] = surfaces({xc});
    return u[0] - l[0];
}

Foil::Props Foil::props() const {
    Foil f = normalized();
    Curve c(f.x, f.y);
    auto [u, l] = f.surfaces(cosine());
    Vec t, m;
    for (int i = 0; i <= stations; i++) t.push_back(u[i] - l[i]), m.push_back(0.5 * (u[i] + l[i]));
    // parabola through the largest value and its neighbours
    auto peak = [&](const Vec& v) {
        int k = 0;
        for (int i = 1; i < stations; i++)
            if (std::abs(v[i]) > std::abs(v[k])) k = i;
        if (k == 0) return std::pair(0.0, 0.0);
        const Vec& X = cosine();
        double a = X[k - 1] - X[k], b = X[k + 1] - X[k], p = v[k - 1] - v[k], q = v[k + 1] - v[k];
        double A = (p / a - q / b) / (a - b), B = p / a - A * a, d = A != 0 ? -B / (2 * A) : 0;
        return std::pair(X[k] + d, v[k] + d * (B + A * d));
    };
    Props p{};
    std::tie(p.x_thickness, p.thickness) = peak(t);
    std::tie(p.x_camber, p.camber) = peak(m);
    double k = c.curvature(c.leading_edge());
    p.le_radius = std::abs(k) > 1e-6 ? 1 / std::abs(k) : 0;
    p.te_gap = std::hypot(f.x.front() - f.x.back(), f.y.front() - f.y.back());
    double a = std::atan2(-c.ys.front(), -c.xs.front()), b = std::atan2(c.ys.back(), c.xs.back());
    p.te_angle = std::abs(std::remainder(b - a, 2 * pi)) / rad;
    for (size_t i = 0; i < f.x.size(); i++) {
        size_t j = (i + 1) % f.x.size();
        p.area += 0.5 * (f.y[i] + f.y[j]) * (f.x[i] - f.x[j]);
    }
    return p;
}

// ---- design operations ---------------------------------------------------------------------------

Foil Foil::from_surfaces(std::string name, const Vec& x, const Vec& u, const Vec& l) {
    Foil f;
    f.name = std::move(name);
    int n = int(x.size());
    for (int i = n - 1; i >= 0; i--) f.x.push_back(x[i]), f.y.push_back(u[i]);
    for (int i = 1; i < n; i++) f.x.push_back(x[i]), f.y.push_back(l[i]);
    for (int i = 1; i < n - 1; i++)
        if (u[i] <= l[i]) throw Error("'" + f.name + "': the upper surface dips below the lower one at x/c " + fmt("%.3f", x[i]));
    if (u[n - 1] < l[n - 1] - 1e-9) throw Error("'" + f.name + "': the trailing edge is inverted");
    f.check();
    return f;
}

Foil Foil::normalized() const {
    const Curve c(x, y);
    const double t = c.leading_edge(), x0 = c.px(t), y0 = c.py(t);
    double xt = 0.5 * (x.front() + x.back()), yt = 0.5 * (y.front() + y.back()), dx = xt - x0, dy = yt - y0, c2 = dx * dx + dy * dy;
    Foil f = *this;
    for (size_t i = 0; i < x.size(); i++) {
        double a = x[i] - x0, b = y[i] - y0;
        f.x[i] = (a * dx + b * dy) / c2, f.y[i] = (b * dx - a * dy) / c2;
    }
    return f;
}

Foil Foil::flapped(double xh, double yr, double deg) const {
    if (deg == 0) return *this;
    if (!(xh > 0.05 && xh < 0.98)) throw Error("the hinge must be between 5% and 98% of the chord");
    auto [u, l] = surfaces({xh});
    const double yh = l[0] + yr * (u[0] - l[0]), c = std::cos(deg * rad), s = std::sin(deg * rad);
    auto turn = [&](double X, double Y) {
        double a = X - xh, b = Y - yh;
        return std::pair(xh + c * a + s * b, yh + c * b - s * a);
    };
    using P = std::pair<double, double>;
    Curve cv(x, y);
    int k = nose();
    std::vector<P> side[2];  // from the nose to the trailing edge
    for (int q = 0; q < 2; q++) {
        // the point of the surface nearest to the hinge is where it bends
        double a = cv.s[k], b = q ? cv.s.back() : 0, best = 1e9, sb = a;
        for (int i = 0; i <= 400; i++) {
            double t = a + (b - a) * i / 400, d = std::hypot(cv.px(t) - xh, cv.py(t) - yh);
            if (d < best) best = d, sb = t;
        }
        double h = std::abs(b - a) / 400;
        for (int i = 0; i < 40; i++, h *= 0.6)
            for (double t : {sb - h, sb + h})
                if (double d = std::hypot(cv.px(t) - xh, cv.py(t) - yh); d < best) best = d, sb = t;
        std::vector<P> fore, aft;
        for (int i = k; i >= 0 && i < int(x.size()); i += q ? 1 : -1)
            if (std::abs(cv.s[i] - a) < std::abs(sb - a) - 1e-6) fore.emplace_back(x[i], y[i]);
            else if (std::abs(cv.s[i] - a) > std::abs(sb - a) + 1e-6) aft.push_back(turn(x[i], y[i]));
        P hp{cv.px(sb), cv.py(sb)}, hr = turn(hp.first, hp.second);
        bool opens = (deg > 0) == (hp.second > yh);
        if (opens) {
            int m = std::max(2, int(std::abs(deg) / 4) + 1);
            for (int i = 0; i <= m; i++) {
                double t = deg * rad * i / m, A = hp.first - xh, B = hp.second - yh;
                fore.emplace_back(xh + std::cos(t) * A + std::sin(t) * B, yh + std::cos(t) * B - std::sin(t) * A);
            }
        } else {  // the parts overlap: cut both where they cross
            fore.push_back(hp), aft.insert(aft.begin(), hr);
            bool cut = false;
            for (size_t i = fore.size() - 1; i > 0 && !cut; i--)
                for (size_t j = 0; j + 1 < aft.size() && !cut; j++) {
                    P p = fore[i - 1], e = fore[i], g = aft[j], w = aft[j + 1];
                    double ax = e.first - p.first, ay = e.second - p.second, bx = w.first - g.first, by = w.second - g.second;
                    double det = ax * by - ay * bx, gx = g.first - p.first, gy = g.second - p.second;
                    if (det == 0) continue;
                    double t = (gx * by - gy * bx) / det, v = (gx * ay - gy * ax) / det;
                    if (t < 0 || t > 1 || v < 0 || v > 1) continue;
                    P m{p.first + t * ax, p.second + t * ay};
                    fore.resize(i), aft.erase(aft.begin(), aft.begin() + j + 1);
                    auto near = [&](P z) { return std::hypot(z.first - m.first, z.second - m.second) < 0.003; };
                    while (fore.size() > 2 && near(fore.back())) fore.pop_back();
                    while (aft.size() > 2 && near(aft.front())) aft.erase(aft.begin());
                    fore.push_back(m);
                    cut = true;
                }
        }
        fore.insert(fore.end(), aft.begin(), aft.end());
        side[q] = std::move(fore);
    }
    Foil f;
    f.name = name, f.hinge = hinge;
    for (size_t i = side[0].size(); i-- > 1;) f.x.push_back(side[0][i].first), f.y.push_back(side[0][i].second);
    for (auto& p : side[1]) f.x.push_back(p.first), f.y.push_back(p.second);
    f.check();
    return f;
}

Foil Foil::with_te_gap(double gap, double blend) const {
    double now = std::abs(y.front() - y.back()), k = 1 / std::clamp(blend, 0.02, 1.0) - 1;
    return edit(*this, [&](double x, double&, double& t) { t += (gap - now) * x * std::exp(-(1 - x) * k); });
}
Foil Foil::with_nose_radius(double factor, double blend) const {
    if (factor <= 0) throw Error("the nose radius factor must be positive");
    return edit(*this, [&](double x, double&, double& t) { t *= 1 - (1 - std::sqrt(factor)) * std::exp(-x / std::max(blend, 1e-3)); });
}
Foil Foil::scaled(double tf, double cf) const {
    if (tf <= 0) throw Error("the thickness factor must be positive");
    return edit(*this, [&](double, double& c, double& t) { c *= cf, t *= tf; });
}
Foil Foil::with_high_points(double xt, double xc) const {
    Props p = props();
    // x -> x / (x + k (1 - x)) maps [0, 1] onto itself and keeps the nose round
    auto shifted = [&](double to, double from) {
        double k = to > 0.02 && to < 0.98 && from > 0 && from < 1 ? to * (1 - from) / (from * (1 - to)) : 1;
        Vec v;
        for (double x : cosine()) v.push_back(x / (x + k * (1 - x)));
        return surfaces(v);
    };
    auto [ut, lt] = shifted(xt, p.x_thickness);
    auto [uc, lc] = shifted(xc, p.x_camber);
    int i = 0;
    return edit(*this, [&](double, double& c, double& t) { c = 0.5 * (uc[i] + lc[i]), t = ut[i] - lt[i], i++; });
}
Foil Foil::blend(const Foil& a, const Foil& b, double t) {
    auto [u, l] = b.normalized().surfaces(cosine());
    int i = 0;
    Foil f = edit(a.normalized(), [&](double, double& c, double& th) {
        c += t * (0.5 * (u[i] + l[i]) - c), th += t * (u[i] - l[i] - th);
        i++;
    });
    f.name = fmt("%.0f%% %s + %.0f%% %s", 100 * (1 - t), a.name.c_str(), 100 * t, b.name.c_str());
    return f;
}

// ---- files ---------------------------------------------------------------------------------------

Foil Foil::parse(const std::string& text, const std::string& fallback) {
    Foil f;
    std::vector<std::pair<double, double>> p;
    for (std::string line : split(text, "\r\n")) {
        line = trim(line);
        if (line.starts_with("\xEF\xBB\xBF")) line = trim(line.substr(3));
        if (line.empty() || line[0] == '#' || line[0] == '!') continue;
        Vec v;
        for (auto& w : split(line, " \t,;")) {
            char* e;
            double d = std::strtod(w.c_str(), &e);
            if (*e) break;
            v.push_back(d);
        }
        if (v.size() >= 2) {
            if (v[0] == 999 && v[1] == 999) break;
            if (v.size() >= 4 && p.empty()) continue;  // MSES domain line
            p.emplace_back(v[0], v[1]);
        } else if (p.empty() && f.name.empty()) {
            f.name = line;
        }
    }
    if (f.name.empty()) f.name = fallback;
    if (p.size() < 10) throw Error("'" + fallback + "' holds fewer than 10 coordinate pairs");
    // Lednicer files list both surfaces from the nose, after a line with the two counts
    auto join = [&](size_t a, size_t k) {
        std::vector<std::pair<double, double>> q(p.rbegin() + (p.size() - k), p.rend() - a);
        size_t b = k + (std::hypot(p[k].first - p[a].first, p[k].second - p[a].second) < 1e-9);
        q.insert(q.end(), p.begin() + b, p.end());
        p = q;
    };
    if (p[0].first > 1.5 && p[0].second > 1.5 && size_t(p[0].first + p[0].second) == p.size() - 1) {
        join(1, 1 + size_t(p[0].first));
    } else {
        double lo = 1e9, hi = -1e9;
        for (auto& q : p) lo = std::min(lo, q.first), hi = std::max(hi, q.first);
        if (p[0].first - lo < 0.05 * (hi - lo))
            for (size_t i = 1; i < p.size(); i++)
                if (p[i - 1].first - p[i].first > 0.9 * (hi - lo)) {
                    join(0, i);
                    break;
                }
    }
    double area = 0;
    for (size_t i = 0; i < p.size(); i++) {
        auto &a = p[i], &b = p[(i + 1) % p.size()];
        area += (a.second + b.second) * (a.first - b.first);
    }
    if (area < 0) std::reverse(p.begin(), p.end());
    for (size_t i = 0; i < p.size(); i++)
        if (!i || p[i] != p[i - 1]) f.x.push_back(p[i].first), f.y.push_back(p[i].second);
    f.check();
    // other units: scale to unit chord, but leave a foil with a deflected flap as it is
    int k = f.nose();
    double c = std::hypot(0.5 * (f.x.front() + f.x.back()) - f.x[k], 0.5 * (f.y.front() + f.y.back()) - f.y[k]), x0 = f.x[k], y0 = f.y[k];
    if (c > 1.05 || c < 0.9 || std::abs(x0) > 0.01 || std::abs(y0) > 0.05)
        for (size_t i = 0; i < f.x.size(); i++) f.x[i] = (f.x[i] - x0) / c, f.y[i] = (f.y[i] - y0) / c;
    return f;
}

Foil Foil::load(const std::string& path) { return parse(read_file(path), std::filesystem::path(path).stem().string()); }

Foil Foil::find(const std::string& s) {
    if (std::filesystem::exists(s)) return load(s);
    return naca(s);
}

std::string Foil::dat() const {
    std::string s = name + "\n";
    for (size_t i = 0; i < x.size(); i++) s += fmt("%10.6f %10.6f\n", x[i], y[i]);
    return s;
}

// ---- NACA families -------------------------------------------------------------------------------

namespace {

struct Mean {
    std::function<std::pair<double, double>(double)> at = [](double) { return std::pair(0.0, 0.0); };  // ordinate, slope
};

Mean four_digit_camber(double m, double p) {
    if (m == 0) return {};
    return {[=](double x) {
        double q = x < p ? p : 1 - p, k = m / (q * q);
        return std::pair(x < p ? k * x * (2 * p - x) : k * (1 - 2 * p + 2 * p * x - x * x), 2 * k * (p - x));
    }};
}

Mean five_digit_camber(int l, int p, bool reflex, const std::string& code) {
    static const double r0[] = {0, .0580, .1260, .2025, .2900, .3910}, k0[] = {0, 361.4, 51.64, 15.957, 6.643, 3.230};
    static const double r1[] = {0, 0, .1300, .2170, .3180, .4410}, k1[] = {0, 0, 51.99, 15.793, 6.520, 3.191};
    if (l < 1 || p > 5 || p < (reflex ? 2 : 1)) throw Error("NACA " + code + ": there is no such 5-digit mean line");
    double r = reflex ? r1[p] : r0[p], f = (reflex ? k1[p] : k0[p]) * l / 12.0, xc = p / 20.0;
    double k = reflex ? (3 * sq2(r - xc) - r * r * r) / std::pow(1 - r, 3) : 0, b = k * std::pow(1 - r, 3) + r * r * r;
    return {[=](double x) {
        double d = x - r, g = x < r ? 1 : k;
        return std::pair(f * (g * d * d * d - b * x + r * r * r), f * (3 * g * d * d - b));
    }};
}

/// Mean line with uniform loading up to x = a, then linear to zero (NACA Report 824).
Mean a_line(double a, double cl) {
    auto xlx = [](double u) { return u > 0 ? u * std::log(u) : 0; };
    return {[=](double x) {
        x = std::clamp(x, 1e-7, 1 - 1e-7);
        if (a > 0.999) return std::pair(-(xlx(1 - x) + xlx(x)) * cl / (4 * pi), (std::log(1 - x) - std::log(x)) * cl / (4 * pi));
        double o = 1 - a, g = a > 0 ? -(a * a * (0.5 * std::log(a) - 0.25) + 0.25) / o : -0.25, h = g + 0.5 * o * std::log(o) - 0.25 * o;
        double d = a - x, e = 1 - x, ld = d != 0 ? std::log(std::abs(d)) : 0;
        double y = 0.25 * (d * d * (2 * ld - 1) + e * e * (1 - 2 * std::log(e))) / o - xlx(x) + g - h * x;
        double s = (e * std::log(e) - d * ld) / o - 1 - std::log(x) - h, k = cl / (2 * pi * (a + 1));
        return std::pair(k * y, k * s);
    }};
}

/// Half thickness of a 6-series form: conformal map of a near circle, scaled until t/c is right.
Vec six_series_thickness(int family, double t, const Vec& x) {
    const uint16_t *eps = naca6_table + 201 * family, *psi = naca6_table + 201 * (8 + family);
    double scale = 8 * t;
    Vec X(201), Y(201);
    for (int it = 0; it < 60; it++) {
        std::complex<double> z0, z1;
        auto z = [&](int i) {
            auto q = std::polar(std::exp(scale * psi[i] * 1e-5), pi * i / 200 - scale * eps[i] * 1e-5);
            return q + 1.0 / q;
        };
        z0 = z(0), z1 = z(200);
        double d = std::abs(z1 - z0), top = 0;
        for (int i = 0; i <= 200; i++) X[i] = (z0.real() - z(i).real()) / d, Y[i] = z(i).imag() / d;
        // the crest of the splined surface sets the thickness
        Curve c(X, Y);
        for (int i = 0; i <= 2000; i++) top = std::max(top, c.py(c.s.back() * i / 2000));
        if (std::abs(t / (2 * top) - 1) < 1e-10) break;
        scale *= t / (2 * top);
    }
    Vec xs, ys;  // spline through the nose, so that it stays round
    for (int i = 200; i > 0; i--) xs.push_back(X[i]), ys.push_back(Y[i]);
    for (int i = 0; i <= 200; i++) xs.push_back(X[i]), ys.push_back(-Y[i]);
    if (X[0] > X[200]) {
        xs.clear(), ys.clear();
        for (int i = 0; i < 200; i++) xs.push_back(X[i]), ys.push_back(Y[i]);
        for (int i = 200; i >= 0; i--) xs.push_back(X[i]), ys.push_back(-Y[i]);
    }
    Foil f;
    f.x = xs, f.y = ys;
    return f.surfaces(x).first;
}

}  // namespace

Foil Foil::naca(const std::string& designation) {
    std::string s = lower(trim(designation)), code;
    if (s.starts_with("naca")) s = trim(s.substr(4));
    bool closed = false;
    double a = 1;
    if (auto k = s.find("closed"); k != s.npos) closed = true, s = trim(s.substr(0, k));
    if (auto k = s.find("a="); k != s.npos) {
        a = std::strtod(s.c_str() + k + 2, nullptr);
        if (!(a >= 0 && a <= 1)) throw Error("NACA " + designation + ": a must be between 0 and 1");
        s = trim(s.substr(0, k));
    }
    for (char c : s)
        if (!std::isspace((unsigned char)c) && c != ',') code += c;
    auto num = [&](size_t i, size_t n) { return std::stoi(code.substr(i, n)); };
    auto unknown = [&]() -> Error {
        return Error("'" + designation + "' is neither a file nor a NACA section (2412, 23012, 23112, 0012-64, 16-212, 63-206, 64(2)-415 a=0.5, 64A010)");
    };
    Vec x = distribution(Spacing::Sine, 119), yt;
    // XFoil's spacing, dense at both edges
    for (int i = 0; i < 119; i++) {
        double f = i / 119.0;
        x[i] = 1 - 2.5 * f * std::pow(1 - f, 1.5) - std::pow(1 - f, 2.5);
    }
    Mean mean;
    auto check_t = [&](double t) {
        if (t < 0.01 || t > 0.6) throw Error("NACA " + designation + ": the thickness must be between 1% and 60%");
        return t;
    };
    std::string head = code, tail;
    if (auto k = code.find('-'); k != code.npos) head = code.substr(0, k), tail = code.substr(k + 1);
    if (digits(head) && (head.size() <= 5) && head != "16" && (tail.empty() || (tail.size() == 2 && digits(tail) && head.size() >= 4))) {
        while (code.size() < 4) code = "0" + code, head = "0" + head;
        const size_t n = head.size();
        const double t = check_t(num(n - 2, 2) / 100.0);
        if (n == 4) {
            if (num(0, 1) && !num(1, 1)) throw Error("NACA " + designation + ": a cambered section needs a camber position (second digit)");
            mean = four_digit_camber(num(0, 1) / 100.0, num(1, 1) / 10.0);
        } else {
            if (num(2, 1) > 1) throw Error("NACA " + designation + ": the third digit must be 0, or 1 for reflex");
            mean = five_digit_camber(num(0, 1), num(1, 1), num(2, 1) == 1, designation);
        }
        if (tail.empty())
            for (double v : x) yt.push_back(5 * t * (0.2969 * std::sqrt(v) + v * (-0.126 + v * (-0.3516 + v * (0.2843 - v * (closed ? 0.1036 : 0.1015))))));
        else
            code = head + "-" + tail;
        if (!tail.empty()) head = "m";
    }
    if (head == "m" || (head == "16" && tail.size() == 3 && digits(tail))) {  // modified 4-digit thickness
        const bool m16 = head == "16";
        const double t = m16 ? check_t(std::stoi(tail.substr(1)) / 100.0) : num(code.find('-') - 2, 2) / 100.0;
        const double idx = m16 ? 4 : tail[0] - '0', xm = m16 ? 0.5 : (tail[1] - '0') / 10.0;
        if (xm < 0.2 || xm > 0.6) throw Error("NACA " + designation + ": maximum thickness must lie at 20-60% (last digit 2-6)");
        if (m16) mean = a_line(1, (tail[0] - '0') / 10.0);
        static const double d1s[] = {.200, .234, .315, .465, .700};
        const double d1 = d1s[int(xm * 10 + 0.5) - 2], o = 1 - xm;
        const double r = idx >= 9 ? 3 * 1.1019 * t * t : 1.1019 / 36 * sq2(t * idx), a0 = 0.2 / t * std::sqrt(2 * r);
        const double a3 = 0.1 / (xm * xm * xm) + (d1 * o - 0.294) / (xm * o * o) - 0.375 * a0 / std::pow(xm, 2.5);
        const double a2 = -0.1 / (xm * xm) + 0.5 * a0 / std::pow(xm, 1.5) - 2 * a3 * xm, a1 = -0.5 * a0 / std::sqrt(xm) - 2 * a2 * xm - 3 * a3 * xm * xm;
        const double d3 = (3 * d1 - 0.588 / o) / (3 * o * o), d2 = -1.5 * o * d3 - 0.5 * d1 / o;
        for (double v : x) {
            double u = 1 - v;
            yt.push_back(5 * t * (v < xm ? a0 * std::sqrt(v) + v * (a1 + v * (a2 + v * a3)) : 0.002 + u * (d1 + u * (d2 + u * d3))));
        }
    }
    if (yt.empty() && code.size() >= 6 && code[0] == '6' && code[1] >= '3' && code[1] <= '7') {
        std::string r = code.substr(2);  // drop the low-drag range: 64(2)-415, 64_2-415, 642-415
        if (r[0] == '(' && r.find(')') != r.npos) r = r.substr(r.find(')') + 1);
        else if (r[0] == '_' || r[0] == ',') r = r.substr(2);
        else if (std::isdigit((unsigned char)r[0])) r = r.substr(1);
        const bool as = r[0] == 'a';
        if ((!as && r[0] != '-') || r.size() < 4) throw unknown();
        r = r.substr(r[1] == '-' ? 2 : 1);
        if (r.size() != 3 || !digits(r) || (as && code[1] > '5')) throw unknown();
        const double cl = (r[0] - '0') / 10.0, t = check_t(std::stoi(r.substr(1)) / 100.0);
        yt = six_series_thickness(as ? 5 + code[1] - '3' : code[1] - '3', t, x);
        if (as) {  // straight sides behind 82% of the chord
            double y82 = interp(x, yt, 0.82);
            for (size_t i = 0; i < x.size(); i++)
                if (x[i] > 0.82) yt[i] = y82 * (1 - x[i]) / 0.18;
            Mean m = a_line(0.8, 0.97948 * cl);
            double te = -0.24521 * cl;
            mean = {[=](double x) { return x > 0.86 ? std::pair(te * (x - 1), te) : m.at(x); }};
        } else if (cl > 0) {
            mean = a_line(a, cl);
        }
    }
    if (yt.empty()) throw unknown();
    if (closed) yt.back() = 0;
    // 4- and 5-digit sections add the thickness vertically, as XFoil does; the others normal to the mean line
    const bool vertical = digits(code) && code.size() <= 5;
    Foil f;
    f.name = "NACA " + trim(designation.substr(lower(designation).starts_with("naca") ? 4 : 0));
    const int n = int(x.size());
    for (int side : {1, -1})
        for (int i = side > 0 ? n - 1 : 1; i >= 0 && i < n; i -= side) {
            auto [yc, dy] = mean.at(x[i]);
            double th = vertical ? 0 : std::atan(dy);
            f.x.push_back(x[i] - side * yt[i] * std::sin(th)), f.y.push_back(yc + side * yt[i] * std::cos(th));
        }
    f.check();
    return f;
}

// ---- parametric sections -------------------------------------------------------------------------

static Vec bernstein(int order, double x) {
    Vec b(order + 1);
    double c = std::sqrt(std::max(x, 0.0)) * (1 - x), k = 1;
    for (int i = 0; i <= order; i++) {
        b[i] = c * k * std::pow(x, i) * std::pow(1 - x, order - i);
        k = k * (order - i) / (i + 1);
    }
    return b;
}

Foil Cst::foil(const std::string& name) const {
    if (upper.empty() || lower.empty()) throw Error("CST needs at least one weight per side");
    auto side = [&](const Vec& w, double te) {
        Vec y;
        for (double x : cosine()) {
            Vec b = bernstein(int(w.size()) - 1, x);
            y.push_back(x * te);
            for (size_t i = 0; i < w.size(); i++) y.back() += b[i] * w[i];
        }
        return y;
    };
    return Foil::from_surfaces(name, cosine(), side(upper, te_upper), side(lower, te_lower));
}

Cst Cst::fit(const Foil& foil, int order) {
    if (order < 1 || order > 20) throw Error("the CST order must be between 1 and 20");
    Foil f = foil.normalized();
    auto [u, l] = f.surfaces(cosine());
    Cst c;
    c.te_upper = u.back(), c.te_lower = l.back();
    for (int s = 0; s < 2; s++) {
        std::vector<Vec> a;
        Vec b;
        for (int i = 1; i < stations; i++) {
            a.push_back(bernstein(order, cosine()[i]));
            b.push_back((s ? l : u)[i] - cosine()[i] * (s ? c.te_lower : c.te_upper));
        }
        (s ? c.lower : c.upper) = least_squares(a, b);
    }
    return c;
}

Foil Parsec::foil(const std::string& name) const {
    if (r_le <= 0 || zxx_up >= 0 || zxx_lo <= 0 || z_up <= z_lo || dz_te < 0) throw Error("PARSEC: need r_le > 0, z_up > z_lo, zxx_up < 0 < zxx_lo and dz_te >= 0");
    auto side = [&](double sgn, double xc, double zc, double zxx) {
        std::vector<Vec> a(6, Vec(6));
        Vec b{sgn * std::sqrt(2 * r_le), z_te + sgn * 0.5 * dz_te, -std::tan((alpha_te + sgn * 0.5 * beta_te) * rad), zc, 0, zxx};
        for (int k = 0; k < 6; k++) {
            double e = k + 0.5;
            a[0][k] = k == 0, a[1][k] = 1, a[2][k] = e, a[3][k] = std::pow(xc, e), a[4][k] = e * std::pow(xc, e - 1), a[5][k] = e * (e - 1) * std::pow(xc, e - 2);
        }
        solve_dense(a, b);
        Vec y;
        for (double x : cosine()) {
            y.push_back(0);
            for (int k = 0; k < 6; k++) y.back() += b[k] * std::pow(x, k + 0.5);
        }
        return y;
    };
    return Foil::from_surfaces(name, cosine(), side(1, x_up, z_up, zxx_up), side(-1, x_lo, z_lo, zxx_lo));
}

namespace {
using Complex = std::complex<double>;
struct KtMap {
    double n, r, th, chord, rot;
    Complex c, le, te;
    explicit KtMap(const KarmanTrefftz& k) : n(2 - k.te_angle / 180), c(-k.x_center, k.y_center) {
        r = std::abs(1.0 - c), th = std::arg(1.0 - c), te = n;
        double best = 0;
        for (int i = 1; i < 20000; i++) {
            Complex z = at(th + 2 * pi * i / 20000);
            if (std::abs(z - te) > best) best = std::abs(z - te), le = z;
        }
        chord = best, rot = std::arg(te - le);
    }
    Complex at(double t) const {
        Complex z = c + std::polar(r, t), q = std::pow((z - 1.0) / (z + 1.0), n);
        return n * (1.0 + q) / (1.0 - q);
    }
};
}  // namespace

Foil KarmanTrefftz::foil(const std::string& name) const {
    if (x_center <= 0 || x_center > 0.5 || te_angle < 0 || te_angle > 60) throw Error("Karman-Trefftz: need 0 < x_center <= 0.5 and a trailing-edge angle of 0 to 60 deg");
    KtMap m(*this);
    Foil f;
    f.name = name;
    const int k = 240;
    for (int i = 0; i <= k; i++) {
        Complex z = i % k ? m.at(m.th + 2 * pi * i / k) : m.te;
        z = (z - m.le) * std::polar(1 / m.chord, -m.rot);
        f.x.push_back(z.real()), f.y.push_back(z.imag());
    }
    f.check();
    return f;
}

double KarmanTrefftz::lift(double alpha) const {
    KtMap m(*this);
    return 8 * pi * m.r / m.chord * std::sin(alpha * rad + m.rot - m.th);
}

}  // namespace foiley
