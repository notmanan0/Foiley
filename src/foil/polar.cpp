#include "foil/polar.hpp"

#include <map>
#include <random>

namespace foiley {

Vec range(double a, double b, double step) {
    if (!std::isfinite(a + b + step) || (step == 0 && a != b)) throw Error("a sweep needs finite limits and a step other than 0");
    if (a == b) return {a};
    int n = int(std::floor(std::abs((b - a) / step) + 0.5));
    if (n > 100000) throw Error("the sweep has more than 100000 points");
    Vec v;
    for (int i = 0; i <= n; i++) v.push_back(a + std::copysign(step, b - a) * i);
    return v;
}

std::string PolarSettings::label() const {
    std::string s = sweep == Sweep::Re     ? fmt("a%.2f_M%.2f", alpha, flow.mach)
                    : sweep == Sweep::Flap ? fmt("a%.2f_Re%.3f_flap", alpha, flow.re / 1e6)
                                           : fmt("T%d_Re%.3f_M%.2f", flow.re_type, flow.re / 1e6, flow.mach);
    if (!flow.viscous) return s + "_inviscid";
    s += fmt("_N%.1f", flow.ncrit);
    if (flow.xtr_top < 1 || flow.xtr_bot < 1) s += fmt("_trip%.2f-%.2f", flow.xtr_top, flow.xtr_bot);
    return s;
}

namespace {

void check(const FlowConditions& c) {
    if (c.viscous && !(c.re > 1e3 && c.re < 1e10)) throw Error(fmt("Reynolds number %g is outside 1e3 .. 1e10", c.re));
    if (!(c.mach >= 0 && c.mach < 0.95)) throw Error(fmt("Mach %g: the airfoil solver is subsonic (0 to 0.95)", c.mach));
    if (!(c.ncrit >= 0.1 && c.ncrit <= 20)) throw Error(fmt("Ncrit %g should be between 0.1 and 20", c.ncrit));
    if (!(c.wake_length >= 1 && c.wake_length <= 20)) throw Error("the wake must be 1 to 20 chords long");
}

/// Solves neighbouring points one after another and recovers from failures.
struct Marcher {
    std::shared_ptr<const PanelFoil> foil;
    FlowConditions flow;
    bool by_alpha;
    const Progress& prog;
    bool thorough;
    ViscousSolver s;
    std::optional<double> last;

    Marcher(std::shared_ptr<const PanelFoil> f, const FlowConditions& c, bool a, const Progress& p, bool thorough_ = true)
        : foil(f), flow(c), by_alpha(a), prog(p), thorough(thorough_), s(f, c) {}

    std::optional<OperatingPoint> solve(double v) {
        const int n = flow.max_iter;
        auto ok = [&](std::optional<OperatingPoint> r) {
            if (r) last = v;
            return r;
        };
        if (auto r = s.solve(by_alpha, v, n, prog)) return ok(r);
        if (!flow.viscous || prog.cancelled()) return {};
        s.reset();
        if (auto r = s.solve(by_alpha, v, n, prog, thorough)) return ok(r);
        if (!thorough) {
            s.reset();
            return {};
        }
        const double unit = by_alpha ? 1 : 0.1, out = v < 0 ? -1 : 1;
        Vec starts;
        if (last && std::abs(*last - v) > 1e-9) starts.push_back(*last);
        for (double k : {1.0, 2.0, 4.0, -1.0}) starts.push_back(v - k * unit * out);
        for (double a : starts) {
            if (prog.cancelled()) break;
            s.reset();
            if (!s.solve(by_alpha, a, n, prog)) continue;
            bool fine = true;
            for (int k = 1; k < 4 && fine; k++) fine = s.solve(by_alpha, a + (v - a) * k / 4, n, prog).has_value();
            if (!fine) continue;
            if (auto r = s.solve(by_alpha, v, n, prog)) return ok(r);
        }
        s.reset();
        last.reset();
        return {};
    }
    /// Approaches a high angle from attached flow.
    std::optional<OperatingPoint> climb(double v) {
        const double step = by_alpha ? 3 : 0.5;
        for (int k = 1, n = int(std::abs(v) / step); k <= n; k++) solve(v * k / (n + 1));
        return solve(v);
    }
};

}  // namespace

Polar run_polar(const Foil& foil, const PolarSettings& st, const Progress& prog) {
    check(st.flow);
    foil.check();
    Polar p;
    p.foil = foil.name, p.settings = st;
    Vec v = st.values;
    std::sort(v.begin(), v.end());
    v.erase(std::unique(v.begin(), v.end()), v.end());
    if (v.empty()) return p;
    prog.stage(foil.name + " " + st.label());
    std::vector<std::optional<OperatingPoint>> r(v.size());
    std::atomic<size_t> done{0};
    auto put = [&](size_t i, std::optional<OperatingPoint> q) {
        prog.check();
        r[i] = q;
        prog.set(double(++done) / double(v.size()));
    };
    if (st.sweep == Sweep::Flap) {
        parallel_for(v.size(), [&](size_t i) {
            Foil f = foil.flapped(st.hinge.first, st.hinge.second, v[i]);
            Marcher m(std::make_shared<PanelFoil>(f.x, f.y, st.paneling), st.flow, true, prog, st.thorough);
            put(i, m.climb(st.alpha));
        });
    } else {
        auto pf = std::make_shared<PanelFoil>(foil.x, foil.y, st.paneling);
        if (st.sweep == Sweep::Re) {
            Marcher m(pf, st.flow, true, prog, st.thorough);
            for (size_t i = v.size(); i-- > 0;) {
                m.flow.re = v[i];
                m.s.set_re(v[i]);
                put(i, m.last ? m.solve(st.alpha) : m.climb(st.alpha));
            }
        } else {
            size_t i0 = 0;
            for (size_t i = 0; i < v.size(); i++)
                if (std::abs(v[i]) < std::abs(v[i0])) i0 = i;
            parallel_for(2, [&](size_t up) {
                Marcher m(pf, st.flow, st.sweep == Sweep::Alpha, prog, st.thorough);
                if (up)
                    for (size_t i = i0; i < v.size(); i++) put(i, m.solve(v[i]));
                else
                    for (size_t i = i0; i-- > 0;) put(i, m.solve(v[i]));
            });
        }
    }
    for (size_t i = 0; i < v.size(); i++) {
        if (r[i]) {
            Polar::Point q;
            static_cast<OperatingPoint&>(q) = *r[i];
            q.flap = st.sweep == Sweep::Flap ? v[i] : 0;
            p.points.push_back(q);
        } else {
            p.failed.push_back(v[i]);
        }
    }
    if (!p.failed.empty()) prog.warn(fmt("%s %s: %zu of %zu points did not converge", foil.name.c_str(), st.label().c_str(), p.failed.size(), v.size()));
    prog.set(1);
    return p;
}

std::optional<PointDetail> run_point(const Foil& foil, const PolarSettings& st, double v, bool by_alpha) {
    check(st.flow);
    auto pf = std::make_shared<PanelFoil>(foil.x, foil.y, st.paneling);
    Progress prog;
    Marcher m(pf, st.flow, by_alpha, prog);
    auto r = m.climb(v);
    if (!r) return {};
    PointDetail d;
    d.point = *r;
    d.x = Vec(pf->x.begin() + 1, pf->x.end()), d.y = Vec(pf->y.begin() + 1, pf->y.end());
    d.cp = m.s.cp(st.flow.viscous), d.cp_inviscid = m.s.cp(false);
    if (st.flow.viscous) d.top = m.s.side(1), d.bottom = m.s.side(2), d.wake = m.s.side(3);
    return d;
}

std::string Polar::csv() const {
    std::string s = "alpha,cl,cd,cdp,cm,xtr_top,xtr_bot,cpmin,re,mach,flap\n";
    for (auto& p : points)
        s += fmt("%.4f,%.6f,%.7f,%.7f,%.6f,%.5f,%.5f,%.5f,%.0f,%.4f,%.3f\n", p.alpha, p.cl, p.cd, p.cdp, p.cm, p.xtr_top, p.xtr_bot, p.cpmin, p.re, p.mach, p.flap);
    return s;
}

std::string Polar::xfoil_text() const {
    const FlowConditions& c = settings.flow;
    std::string s = fmt("  \n       Foiley        polar in XFOIL format\n  \n Calculated polar for: %s\n  \n", foil.c_str());
    s += fmt(" %d %d Reynolds number %s          Mach number %s\n  \n", c.re_type, c.mach_type, c.re_type == 1 ? "fixed" : "~ CL", c.mach_type == 1 ? "fixed" : "~ CL");
    s += fmt(" xtrf =   %.3f (top)        %.3f (bottom)\n Mach = %7.3f     Re = %9.3f e 6     Ncrit = %7.3f\n  \n", c.xtr_top, c.xtr_bot, c.mach, c.re / 1e6, c.ncrit);
    s += "   alpha    CL        CD       CDp       CM     Top_Xtr  Bot_Xtr\n  ------ -------- --------- --------- -------- -------- --------\n";
    for (auto& p : points) s += fmt("%8.3f %8.4f %9.5f %9.5f %8.4f %8.4f %8.4f\n", p.alpha, p.cl, p.cd, p.cdp, p.cm, p.xtr_top, p.xtr_bot);
    return s;
}

// ---- section tables ------------------------------------------------------------------------------

SectionTable::Row SectionTable::tabulate(const Polar& p) {
    Row r;
    if (p.points.size() < 4) throw Error("too few converged points for '" + p.foil + "' at Re " + fmt("%.0f", p.settings.flow.re));
    Vec a, cl, cd, cm, xt, xb;
    for (auto& q : p.points) a.push_back(q.alpha), cl.push_back(q.cl), cd.push_back(std::log(q.cd)), cm.push_back(q.cm), xt.push_back(q.xtr_top), xb.push_back(q.xtr_bot);
    r.a_min = a.front(), r.a_max = a.back();
    size_t top = std::max_element(cl.begin(), cl.end()) - cl.begin(), bot = std::min_element(cl.begin(), cl.end()) - cl.begin();
    r.clmax = cl[top], r.a_hi = a[top], r.a_lo = a[bot];
    for (size_t i = 1; i < a.size(); i++)
        if (cl[i - 1] <= 0 && cl[i] > 0) r.a0 = a[i - 1] - cl[i - 1] * (a[i] - a[i - 1]) / (cl[i] - cl[i - 1]);
    // flat plate in separated flow, matched to the last converged point at each end
    auto plate = [](double al, double& l, double& d, double& m) {
        double s = std::sin(al * rad), c = std::cos(al * rad), n = 1.98 * s / (0.56 + 0.44 * std::abs(s));
        l = n * c, d = std::abs(n * s) + 0.01;
        m = -n * 0.16 * std::min(1.0, std::abs(al) / 20);  // the centre of pressure moves aft to about 0.4 c
    };
    for (double al = lo; al <= hi + 1e-9; al += step) {
        double x = std::clamp(al, r.a_min, r.a_max);
        std::array<double, 5> v{interp(a, cl, x), std::exp(interp(a, cd, x)), interp(a, cm, x), interp(a, xt, x), interp(a, xb, x)};
        if (al != x) {
            double l, d, m, l0, d0, m0, k = std::exp(-std::abs(al - x) / 6);
            plate(al, l, d, m), plate(x, l0, d0, m0);
            v[0] = l + (v[0] - l0) * k, v[1] = std::max(d + (v[1] - d0) * k, v[1]), v[2] = m + (v[2] - m0) * k;
        }
        r.v.push_back(v);
    }
    return r;
}

template <class F>
SectionTable::Coefficients SectionTable::blend(double re, double flap, F f) const {
    auto locate = [](const Vec& g, double x, size_t& i, double& t) {
        i = 0, t = 0;
        if (g.size() < 2) return;
        x = std::clamp(x, g.front(), g.back());
        while (i + 2 < g.size() && x > g[i + 1]) i++;
        t = (x - g[i]) / (g[i + 1] - g[i]);
    };
    size_t i, j;
    double t, u;
    locate(log_re, std::log(std::max(re, 1.0)), i, t), locate(flaps, flap, j, u);
    Coefficients c{};
    double lcd = 0;
    for (int q = 0; q < 4; q++) {
        double w = (q & 1 ? t : 1 - t) * (q & 2 ? u : 1 - u);
        if (w == 0) continue;
        Coefficients v = f(rows[(j + (q >> 1)) * log_re.size() + i + (q & 1)]);
        c.cl += w * v.cl, lcd += w * std::log(v.cd), c.cm += w * v.cm, c.xtr_top += w * v.xtr_top, c.xtr_bot += w * v.xtr_bot;
        c.extrapolated |= v.extrapolated;
    }
    c.cd = std::exp(lcd);
    return c;
}

SectionTable::Coefficients SectionTable::at(double alpha, double re, double flap) const {
    return blend(re, flap, [&](const Row& r) {
        double q = (std::clamp(alpha, lo, hi) - lo) / step;
        size_t i = std::min(size_t(q), r.v.size() - 2);
        double t = q - double(i);
        std::array<double, 5> v;
        for (int k = 0; k < 5; k++) v[k] = r.v[i][k] + t * (r.v[i + 1][k] - r.v[i][k]);
        return Coefficients{v[0], v[1], v[2], v[3], v[4], alpha < r.a_min || alpha > r.a_max};
    });
}

SectionTable::Coefficients SectionTable::at_cl(double cl, double re, double flap) const {
    return blend(re, flap, [&](const Row& r) {
        size_t a = size_t((r.a_lo - lo) / step), b = std::min(size_t((r.a_hi - lo) / step) + 1, r.v.size() - 1);
        while (b - a > 1) {
            size_t m = (a + b) / 2;
            (r.v[m][0] < cl ? a : b) = m;
        }
        double dl = r.v[b][0] - r.v[a][0], t = dl != 0 ? (cl - r.v[a][0]) / dl : 0;
        bool out = t < -0.01 || t > 1.01;
        t = std::clamp(t, 0.0, 1.0);
        std::array<double, 5> v;
        for (int k = 0; k < 5; k++) v[k] = r.v[a][k] + t * (r.v[b][k] - r.v[a][k]);
        return Coefficients{v[0], v[1], v[2], v[3], v[4], out};
    });
}

double SectionTable::alpha0(double re, double flap) const {
    return blend(re, flap, [](const Row& r) { return Coefficients{r.a0, 1, 0, 0, 0, false}; }).cl;
}
double SectionTable::cl_max(double re, double flap) const {
    return blend(re, flap, [](const Row& r) { return Coefficients{r.clmax, 1, 0, 0, 0, false}; }).cl;
}

SectionTable SectionTable::build(const Foil& foil, const FlowConditions& flow, double re_min, double re_max, const Vec& flaps, const Progress& prog) {
    SectionTable t;
    re_min = std::clamp(re_min, 2e4, 1e9), re_max = std::clamp(re_max, re_min, 1e9);
    int n = re_max > 1.02 * re_min ? 1 + int(std::ceil(std::log(re_max / re_min) / std::log(1.9))) : 1;
    for (int i = 0; i < n; i++) t.log_re.push_back(n == 1 ? std::log(re_min) : std::log(re_min) + std::log(re_max / re_min) * i / (n - 1));
    t.flaps = flaps.empty() ? Vec{0.0} : flaps;
    t.rows.resize(t.log_re.size() * t.flaps.size());
    std::pair<double, double> hinge = foil.hinge.value_or(std::pair(0.75, 0.5));
    parallel_for(t.rows.size(), [&](size_t k) {
        prog.check();
        PolarSettings s;
        s.flow = flow, s.flow.re = std::exp(t.log_re[k % t.log_re.size()]), s.flow.re_type = s.flow.mach_type = 1;
        s.flow.max_iter = 50, s.values = range(-14, 20, 1), s.thorough = false;
        Progress quiet;
        t.rows[k] = tabulate(run_polar(foil.flapped(hinge.first, hinge.second, t.flaps[k / t.log_re.size()]), s, quiet));
    });
    return t;
}

// ---- optimisation --------------------------------------------------------------------------------

OptimiseResult optimise(const Foil& start, const OptimiseSettings& s, const Progress& prog, const std::function<void(const OptimiseResult&)>& report) {
    if (s.points.empty()) throw Error("the optimiser needs at least one design point");
    const Cst base = Cst::fit(start, s.order);
    const size_t m = base.upper.size(), n = 2 * m;
    auto shape = [&](const Vec& g) {
        Cst c = base;
        for (size_t i = 0; i < m; i++) c.upper[i] += g[i], c.lower[i] += g[m + i];
        Foil f = c.foil(start.name + " opt");
        f.hinge = start.hinge;
        return f;
    };
    // drag relative to the starting foil; constraints as smooth penalties, failures as a large score
    Vec ref(s.points.size(), 1.0);
    auto score = [&](const Vec& g, bool first) {
        try {
            Foil f = shape(g);
            double pen = 0, sum = 0, w = 0;
            auto below = [&](double have, double want, double unit) { pen += have < want ? 10 * (want - have) / unit : 0; };
            if (s.min_thickness > 0) below(f.props().thickness, s.min_thickness, s.min_thickness);
            if (s.spar_thickness > 0) below(f.thickness(s.spar_x), s.spar_thickness, s.spar_thickness);
            if (pen > 1) return 1e3 + pen;
            auto pf = std::make_shared<PanelFoil>(f.x, f.y, Paneling{});
            for (size_t i = 0; i < s.points.size(); i++) {
                const DesignPoint& d = s.points[i];
                FlowConditions c = s.flow;
                c.re = d.re;
                Marcher k(pf, c, d.by_alpha, prog, false);
                auto r = k.climb(d.value);
                if (!r) return 1e3;
                double v = d.by_alpha ? r->cd / std::max(r->cl, 0.01) : r->cd;
                if (first) ref[i] = v;
                sum += d.weight * v / ref[i], w += d.weight;
                below(r->cm, s.min_cm, 0.05);
            }
            if (s.min_cl_max > 0) {
                Marcher k(pf, [&] { FlowConditions c = s.flow; c.re = s.points[0].re; return c; }(), false, prog, false);
                below(k.climb(s.min_cl_max) ? 1 : 0, 1, 1);
            }
            return sum / w + pen;
        } catch (const Cancelled&) {
            throw;
        } catch (const Error&) {
            return 1e4;
        }
    };
    OptimiseResult best;
    Vec mean(n, 0.0);
    best.foil = shape(mean), best.initial = best.score = score(mean, true);
    if (best.score >= 1e3) throw Error("the starting foil does not converge at the design points");

    // CMA-ES (Hansen): rank-mu and rank-one updates of the sampling covariance
    const int lam = s.population > 3 ? s.population : 4 + int(3 * std::log(double(n))) + 6, mu = lam / 2;
    Vec w(mu);
    double sw = 0, sw2 = 0;
    for (int i = 0; i < mu; i++) sw += w[i] = std::log(mu + 0.5) - std::log(i + 1.0);
    for (double& v : w) v /= sw, sw2 += v * v;
    const double mueff = 1 / sw2, N = double(n), cs = (mueff + 2) / (N + mueff + 5), cc = (4 + mueff / N) / (N + 4 + 2 * mueff / N);
    const double c1 = 2 / (sq2(N + 1.3) + mueff), cmu = std::min(1 - c1, 2 * (mueff - 2 + 1 / mueff) / (sq2(N + 2) + mueff));
    const double damp = 1 + cs + 2 * std::max(0.0, std::sqrt((mueff - 1) / (N + 1)) - 1), chi = std::sqrt(N) * (1 - 1 / (4 * N) + 1 / (21 * N * N));
    double sigma = s.spread;
    std::vector<Vec> C(n, Vec(n)), L;
    for (size_t i = 0; i < n; i++) C[i][i] = 1;
    Vec ps(n), pc(n);
    std::mt19937_64 rng(1);
    std::normal_distribution<double> normal;
    for (int gen = 0; gen < s.generations; gen++) {
        prog.check();
        L.assign(n, Vec(n));  // Cholesky factor of C
        for (size_t i = 0; i < n; i++)
            for (size_t j = 0; j <= i; j++) {
                double v = C[i][j];
                for (size_t k = 0; k < j; k++) v -= L[i][k] * L[j][k];
                L[i][j] = i == j ? std::sqrt(std::max(v, 1e-14)) : v / L[j][j];
            }
        std::vector<Vec> z(lam, Vec(n)), y(lam, Vec(n));
        Vec f(lam);
        for (int k = 0; k < lam; k++) {
            for (double& v : z[k]) v = normal(rng);
            for (size_t i = 0; i < n; i++)
                for (size_t j = 0; j <= i; j++) y[k][i] += L[i][j] * z[k][j];
        }
        parallel_for(size_t(lam), [&](size_t k) {
            prog.check();
            Vec x = mean;
            for (size_t i = 0; i < n; i++) x[i] += sigma * y[k][i];
            f[k] = score(x, false);
        });
        best.evaluations += lam;
        std::vector<int> order(lam);
        for (int i = 0; i < lam; i++) order[i] = i;
        std::sort(order.begin(), order.end(), [&](int a, int b) { return f[a] < f[b]; });
        if (f[order[0]] < best.score) {
            Vec x = mean;
            for (size_t i = 0; i < n; i++) x[i] += sigma * y[order[0]][i];
            best.score = f[order[0]], best.foil = shape(x);
        }
        best.history.push_back(best.score);
        Vec zw(n), yw(n);
        for (int k = 0; k < mu; k++)
            for (size_t i = 0; i < n; i++) zw[i] += w[k] * z[order[k]][i], yw[i] += w[k] * y[order[k]][i];
        double norm = 0;
        for (size_t i = 0; i < n; i++) {
            mean[i] += sigma * yw[i];
            ps[i] = (1 - cs) * ps[i] + std::sqrt(cs * (2 - cs) * mueff) * zw[i];
            norm += ps[i] * ps[i];
        }
        norm = std::sqrt(norm);
        bool h = norm / std::sqrt(1 - std::pow(1 - cs, 2.0 * (gen + 1))) < (1.4 + 2 / (N + 1)) * chi;
        for (size_t i = 0; i < n; i++) pc[i] = (1 - cc) * pc[i] + (h ? std::sqrt(cc * (2 - cc) * mueff) * yw[i] : 0);
        for (size_t i = 0; i < n; i++)
            for (size_t j = 0; j < n; j++) {
                double r = 0;
                for (int k = 0; k < mu; k++) r += w[k] * y[order[k]][i] * y[order[k]][j];
                C[i][j] = (1 - c1 - cmu) * C[i][j] + c1 * pc[i] * pc[j] + cmu * r;
            }
        sigma *= std::exp(cs / damp * (norm / chi - 1));
        prog.set(double(gen + 1) / s.generations);
        if (report) report(best);
    }
    return best;
}

Foil inverse_design(const Foil& start, double alpha, const std::function<double(int, double, double)>& target, int iterations) {
    // Gauss-Newton on CST weights; the panel method is cheap enough for finite differences
    Cst c = Cst::fit(start, 8);
    const size_t m = c.upper.size(), n = 2 * m;
    Vec xs;
    for (int i = 1; i < 60; i++) xs.push_back(0.5 * (1 - std::cos(pi * i / 60)));
    auto speeds = [&](const Cst& k) {
        Foil f = k.foil("inverse");
        PanelFoil p(f.x, f.y, Paneling{});
        double ca = std::cos(alpha * rad), sa = std::sin(alpha * rad);
        Vec q, r[2], X[2];
        for (int i = 1; i <= p.n; i++) {
            int s = p.s[i] > p.sle;
            X[s].push_back(p.x[i]), r[s].push_back(ca * p.g1[i] + sa * p.g2[i]);
        }
        std::reverse(X[0].begin(), X[0].end()), std::reverse(r[0].begin(), r[0].end());
        for (int s = 0; s < 2; s++)
            for (double x : xs) q.push_back(interp(X[s], r[s], x));
        return q;
    };
    Vec q = speeds(c), want(q.size());
    for (size_t i = 0; i < q.size(); i++) {
        int s = i >= xs.size();
        want[i] = std::copysign(target(s, xs[i % xs.size()], std::abs(q[i])), q[i]);
    }
    for (int it = 0; it < iterations; it++) {
        std::vector<Vec> d(n);
        const double h = 1e-4;
        parallel_for(n, [&](size_t k) {
            Cst t = c;
            (k < m ? t.upper[k] : t.lower[k - m]) += h;
            d[k] = speeds(t);
        });
        std::vector<Vec> a(q.size() + n, Vec(n));
        Vec b(q.size() + n);
        for (size_t i = 0; i < q.size(); i++) {
            b[i] = want[i] - q[i];
            for (size_t k = 0; k < n; k++) a[i][k] = (d[k][i] - q[i]) / h;
        }
        for (size_t k = 0; k < n; k++) a[q.size() + k][k] = 0.05;  // damping
        Vec dx = least_squares(a, b);
        for (size_t k = 0; k < n; k++) (k < m ? c.upper[k] : c.lower[k - m]) += dx[k];
        q = speeds(c);
    }
    Foil f = c.foil(start.name + " inverse");
    f.hinge = start.hinge;
    return f;
}

}  // namespace foiley
