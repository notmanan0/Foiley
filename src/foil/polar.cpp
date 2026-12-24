#include "foil/polar.hpp"

#include <random>
#include <set>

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
    using Panels = std::shared_ptr<const PanelFoil>;
    Panels foil;
    FlowConditions flow;
    bool by_alpha;
    const Progress& prog;
    bool thorough;
    ViscousSolver s;
    std::optional<double> last;
    /// Near a bursting bubble the transition point can jump back and forth between two panels for ever. Other panels end that.
    std::function<Panels(int)> repanel;
    std::vector<std::pair<Panels, std::unique_ptr<ViscousSolver>>> others;
    ViscousSolver* used = &s;  // the one that solved the last point
    Panels used_foil;

    Marcher(std::shared_ptr<const PanelFoil> f, const FlowConditions& c, bool a, const Progress& p, bool thorough_ = true)
        : foil(f), flow(c), by_alpha(a), prog(p), thorough(thorough_), s(f, c), used_foil(f) {}

    std::optional<OperatingPoint> solve(double v) {
        const int n = flow.max_iter;
        used = &s, used_foil = foil;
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
        const double near = last.value_or(v - unit * out);
        last.reset();
        for (size_t k = 0; repanel && k < 4 && !prog.cancelled(); k++) {
            if (k == others.size()) {
                Panels p = repanel(std::array{12, -12, 26, -26}[k]);
                others.emplace_back(p, std::make_unique<ViscousSolver>(p, flow));
            }
            auto& [panels, o] = others[k];
            o->set_re(flow.re);
            for (double from : {near, v - 2 * unit * out}) {
                o->reset();
                for (int j = 0; j < 4; j++) o->solve(by_alpha, from + (v - from) * j / 4, n, prog, true);
                if (auto r = o->solve(by_alpha, v, n, prog, true)) {
                    used = o.get(), used_foil = panels;
                    return r;
                }
            }
        }
        return {};
    }
    /// Approaches a high angle from attached flow.
    std::optional<OperatingPoint> climb(double v) {
        const double step = by_alpha ? 3 : 0.5;
        for (int k = 1, n = int(std::abs(v) / step); k <= n; k++) solve(v * k / (n + 1));
        return solve(v);
    }
};

/// Panels that differ by a few from the usual number, unless the coordinates themselves are the panels.
std::function<std::shared_ptr<const PanelFoil>(int)> other_panels(const Foil& f, const Paneling& p) {
    if (p.preserve) return {};
    return [&f, p](int plus) {
        Paneling q = p;
        q.panels = std::max(q.panels + plus, 40);
        return std::make_shared<const PanelFoil>(f.x, f.y, q);
    };
}

/// Pressure coefficients at the chord nodes, top then bottom. The part behind `hinge` is turned back by `flap` degrees.
std::vector<float> at_nodes(const PanelFoil& f, const Vec& cp, std::pair<double, double> hinge, double flap) {
    const double c = std::cos(flap * rad), s = std::sin(flap * rad);
    auto along = [&](size_t i) {
        if (flap == 0) return f.x[i];
        const double back = hinge.first + (f.x[i] - hinge.first) * c - (f.y[i] - hinge.second) * s;
        return back > hinge.first ? back : std::min(f.x[i], hinge.first);
    };
    int nose = 1;
    for (int i = 1; i <= f.n; i++)
        if (f.s[size_t(i)] <= f.sle) nose = i;
    std::vector<float> r;
    for (bool top : {true, false}) {
        Vec x, v;
        for (int i = nose; top ? i >= 1 : i <= f.n; i += top ? -1 : 1)
            if (const double at = along(size_t(i)); x.empty() || at > x.back() + 1e-9) x.push_back(at), v.push_back(cp[size_t(i - 1)]);
        for (double q : chord_nodes()) r.push_back(float(interp(x, v, q)));
    }
    return r;
}

}  // namespace

const Vec& chord_nodes() {
    static const Vec x = distribution(Spacing::Cosine, 40);
    return x;
}

Polar run_polar(const Foil& foil, const PolarSettings& st, const Progress& prog, std::shared_ptr<const PanelFoil> panels) {
    check(st.flow);
    foil.check();
    Polar p;
    p.foil = foil.name, p.settings = st;
    Vec v = st.values;
    std::sort(v.begin(), v.end());
    v.erase(std::unique(v.begin(), v.end()), v.end());
    if (v.empty()) return p;
    prog.stage(foil.name + " " + st.label());
    std::vector<std::optional<Polar::Point>> r(v.size());
    std::atomic<size_t> done{0};
    auto put = [&](size_t i, std::optional<OperatingPoint> q, Marcher& m) {
        prog.check();
        if (q) {
            static_cast<OperatingPoint&>(r[i].emplace()) = *q;
            r[i]->flap = st.sweep == Sweep::Flap ? v[i] : st.flap;
            if (st.pressures) {
                r[i]->cp = r[i]->layer = at_nodes(*m.used_foil, m.used->cp(st.flow.viscous), st.hinge, r[i]->flap);
                FlowConditions potential = st.flow;
                potential.viscous = false;
                ViscousSolver dry(m.used_foil, potential);
                dry.solve(false, q->cl, 0);
                const auto p = at_nodes(*m.used_foil, dry.cp(false), st.hinge, r[i]->flap);
                for (size_t k = 0; k < p.size(); k++) r[i]->layer[k] -= p[k];
            }
        }
        prog.set(double(++done) / double(v.size()));
    };
    if (st.sweep == Sweep::Flap) {
        parallel_for(v.size(), [&](size_t i) {
            Foil f = foil.flapped(st.hinge.first, st.hinge.second, v[i]);
            Marcher m(std::make_shared<PanelFoil>(f.x, f.y, st.paneling), st.flow, true, prog, st.thorough);
            m.repanel = other_panels(f, st.paneling);
            put(i, m.climb(st.alpha), m);
        });
    } else {
        auto pf = panels ? std::move(panels) : std::make_shared<const PanelFoil>(foil.x, foil.y, st.paneling);
        if (st.sweep == Sweep::Re) {
            Marcher m(pf, st.flow, true, prog, st.thorough);
            m.repanel = other_panels(foil, st.paneling);
            for (size_t i = v.size(); i-- > 0;) {
                m.flow.re = v[i];
                m.s.set_re(v[i]);
                put(i, m.last ? m.solve(st.alpha) : m.climb(st.alpha), m);
            }
        } else {
            size_t i0 = 0;
            for (size_t i = 0; i < v.size(); i++)
                if (std::abs(v[i]) < std::abs(v[i0])) i0 = i;
            // Attached flow starts anywhere, so there the sweep is cut into short runs that march side by side; the run that
            // reaches the stall goes on alone.  Quick polars run side by side themselves and use one run each way.
            std::vector<std::vector<size_t>> runs;
            for (int way : {1, -1}) {
                std::vector<size_t> run;
                for (size_t i = way > 0 ? i0 : i0 - 1; i < v.size(); i += size_t(way)) {
                    const double far = std::abs(v[i]) * (st.sweep == Sweep::Alpha ? 1 : 9);
                    if (st.thorough && run.size() >= 5 && far < 8) runs.push_back(std::exchange(run, {}));
                    run.push_back(i);
                }
                if (!run.empty()) runs.push_back(run);
            }
            parallel_for(runs.size(), [&](size_t k) {
                Marcher m(pf, st.flow, st.sweep == Sweep::Alpha, prog, st.thorough);
                m.repanel = other_panels(foil, st.paneling);
                int lost = 0;
                for (size_t i : runs[k])  // a quick polar ends where the flow has clearly broken down
                    if (st.thorough || lost < 3) put(i, m.solve(v[i]), m), lost = r[i] ? 0 : lost + (std::abs(v[i] - v[i0]) > 6);
            });
        }
    }
    for (size_t i = 0; i < v.size(); i++) {
        if (r[i]) {
            p.points.push_back(std::move(*r[i]));
        } else {
            p.failed.push_back(v[i]);
        }
    }
    if (!p.failed.empty()) prog.warn(fmt("%s %s: %d of %d points did not converge", foil.name.c_str(), st.label().c_str(), int(p.failed.size()), int(v.size())));
    prog.set(1);
    return p;
}

std::optional<PointDetail> run_point(const Foil& foil, const PolarSettings& st, double v, bool by_alpha) {
    check(st.flow);
    auto pf = std::make_shared<PanelFoil>(foil.x, foil.y, st.paneling);
    Progress prog;
    Marcher m(pf, st.flow, by_alpha, prog);
    m.repanel = other_panels(foil, st.paneling);
    auto r = m.climb(v);
    if (!r) return {};
    pf = std::const_pointer_cast<PanelFoil>(m.used_foil);
    PointDetail d;
    d.point = *r;
    d.x = Vec(pf->x.begin() + 1, pf->x.end()), d.y = Vec(pf->y.begin() + 1, pf->y.end());
    d.cp = m.used->cp(st.flow.viscous), d.cp_inviscid = m.used->cp(false);
    if (st.flow.viscous) d.top = m.used->side(1), d.bottom = m.used->side(2), d.wake = m.used->side(3);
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

SectionCurve::SectionCurve(const Polar& p) {
    if (p.points.size() < 4) throw Error("too few converged points for '" + p.foil + "' at Reynolds number " + fmt("%.0f", p.settings.flow.re));
    Vec a, cl, cd, cm, xt, xb;
    for (auto& q : p.points)
        if (!q.cp.empty()) pressures.push_back({q.alpha, q.cp, q.layer});
    for (auto& q : p.points) a.push_back(q.alpha), cl.push_back(q.cl), cd.push_back(std::log(q.cd)), cm.push_back(q.cm), xt.push_back(q.xtr_top), xb.push_back(q.xtr_bot);
    a_min = a.front(), a_max = a.back(), cl_max = *std::max_element(cl.begin(), cl.end());
    // flat plate in separated flow, matched to the last converged point at each end
    auto plate = [](double al, double& l, double& d, double& m) {
        double s = std::sin(al * rad), c = std::cos(al * rad), n = 1.98 * s / (0.56 + 0.44 * std::abs(s));
        l = n * c, d = std::abs(n * s) + 0.01;
        m = -n * 0.16 * std::min(1.0, std::abs(al) / 20);  // the centre of pressure moves aft to about 0.4 c
    };
    for (double al = lo; al <= hi + 1e-9; al += step) {
        double x = std::clamp(al, a_min, a_max);
        std::array<double, 5> r{interp(a, cl, x), interp(a, cd, x), interp(a, cm, x), interp(a, xt, x), interp(a, xb, x)};
        if (al != x) {
            double l, d, m, l0, d0, m0, k = std::exp(-std::abs(al - x) / 6), c = std::exp(r[1]);
            plate(al, l, d, m), plate(x, l0, d0, m0);
            r[0] = l + (r[0] - l0) * k, r[1] = std::log(std::max(d + (c - d0) * k, c)), r[2] = m + (r[2] - m0) * k;
        }
        v.push_back(r);
    }
}
SectionCurve::Coefficients SectionCurve::at(double alpha) const {
    double q = (std::clamp(alpha, lo, hi) - lo) / step;
    size_t i = std::min(size_t(q), v.size() - 2);
    double t = q - double(i), r[5];
    for (size_t k = 0; k < 5; k++) r[k] = v[i][k] + t * (v[i + 1][k] - v[i][k]);
    return {r[0], r[1], r[2], r[3], r[4], alpha < a_min || alpha > a_max};
}

/// Effects of a flap in potential flow by thin-airfoil theory: its lift per radian over that of an angle of attack, and its
/// hinge moments per radian of flap and of angle of attack, over the flap's own chord squared.
struct ThinFlap {
    double lift, hinge_flap, hinge_alpha;
    explicit ThinFlap(double hinge) {
        const double t = std::acos(1 - 2 * hinge), e = 1 - hinge;
        lift = 1 - (t - std::sin(t)) / pi;
        // loads: 4 cot(theta/2) alpha, and with the flap 4 cot(theta/2) lift + (2/pi) ln of a ratio of sines; summed over the flap
        const int n = 400;
        hinge_flap = hinge_alpha = 0;
        for (int i = 0; i < n; i++) {
            const double q = t + (pi - t) * (i + 0.5) / n, dx = 0.5 * std::sin(q) * (pi - t) / n, arm = 0.5 * (1 - std::cos(q)) - hinge;
            const double alpha = 4 / std::tan(q / 2), flap = 4 / std::tan(q / 2) * (1 - t / pi) + 4 / pi * std::log(std::sin(0.5 * (q + t)) / std::sin(0.5 * (q - t)));
            hinge_alpha -= alpha * arm * dx / (e * e), hinge_flap -= flap * arm * dx / (e * e);
        }
    }
};

SectionCurve::SectionCurve(const SectionCurve& clean, FlapKind kind, double hinge, double deg) : a_min(clean.a_min), a_max(clean.a_max) {
    // Fitted to section tests of flaps of a quarter of the chord: slotted and Fowler, NACA Report 664, figures 29 and 11;
    // split, Report 668, figure 8. Each column is a flap angle of 0, 10, ... 60 degrees.
    struct Fit {
        Vec lift;     // share of the lift that thin-airfoil theory gives
        double peak;  // gain of maximum lift over that at a constant angle
        double moment, chord;  // share of the lift gain in the moment; growth of the chord per flap chord, when extended
        Vec drag;
    };
    static const Vec angles{0, 10, 20, 30, 40, 50, 60};
    static const Fit fits[] = {
        {{0.48, 0.48, 0.44, 0.44, 0.40, 0.38, 0.37}, 0.95, -0.19, 0, {0, 0.015, 0.049, 0.089, 0.138, 0.182, 0.237}},
        {{0.76, 0.76, 0.72, 0.67, 0.56, 0.45, 0.37}, 0.87, -0.25, 0, {0, 0.005, 0.014, 0.027, 0.060, 0.110, 0.140}},
        {{0.93, 0.93, 0.83, 0.74, 0.42, 0.34, 0.28}, 0.65, -0.33, 0.7, {0, 0.004, 0.008, 0.016, 0.090, 0.130, 0.160}},
    };
    const Fit& f = fits[int(kind) - 1];
    const double part = 1 - hinge, slope = (clean.at(2).cl - clean.at(-2).cl) / 4;
    const double longer = 1 + f.chord * part * std::min(deg / 10, 1.0);  // the lift of the longer chord, on the area without it
    const double gain = longer * slope * ThinFlap(hinge).lift * interp(angles, f.lift, deg) * deg, peak = f.peak * gain;
    const double drag = interp(angles, f.drag, deg) * std::pow(part / 0.2566, 1.38);
    shift = (peak - gain) / (longer * slope);  // the curve of the clean section moves along alpha and up
    a_min += shift, a_max += shift;
    const double level = longer * clean.at(0).cl + gain;
    for (double al = lo; al <= hi + 1e-9; al += step) {
        const Coefficients c = clean.at(al - shift);
        const double added = al > a_max ? std::exp(-(al - a_max) / 10) : al < a_min ? std::exp(-(a_min - al) / 10) : 1;  // far beyond the stall little is left
        const double cl = longer * c.cl + added * peak;
        v.push_back({cl, std::log(longer * std::exp(c.cd) + drag), longer * c.cm + added * (f.moment * gain - 0.47 * (longer - 1) * (cl - level)), c.xtr_top, c.xtr_bot});
        cl_max = std::max(cl_max, al <= a_max ? cl : 0);
    }
    // the flap's own load; the lift of the section adds its part in hinge_moment()
    flap_load = ThinFlap(hinge).hinge_flap * interp(angles, f.lift, deg) * deg * rad;
}

std::array<const SectionCurve::Pressures*, 2> SectionCurve::around(double alpha, double& t) const {
    if (pressures.empty()) return {};
    auto b = std::ranges::upper_bound(pressures, alpha, {}, &Pressures::alpha);
    t = 0;
    if (b == pressures.begin()) return {&pressures.front(), &pressures.front()};
    if (b == pressures.end()) return {&pressures.back(), &pressures.back()};
    const auto a = b - 1;
    t = (alpha - a->alpha) / (b->alpha - a->alpha);
    return {&*a, &*b};
}

double SectionCurve::hinge_moment(double alpha, double hinge) const {
    if (hinge <= 0 || hinge >= 1) return 0;
    if (pressures.empty()) return flap_load * sq2(1 - hinge) + ThinFlap(hinge).hinge_alpha * sq2(1 - hinge) * std::clamp(alpha, a_min, a_max) * rad;
    double t;
    const auto [a, b] = around(alpha, t);
    const Vec& x = chord_nodes();
    const size_t n = x.size();
    auto load = [&](size_t i) {
        auto of = [&](const Pressures& p) { return double(p.cp[i]) - double(p.cp[n + i]); };  // top less bottom
        return of(*a) + t * (of(*b) - of(*a));
    };
    double m = 0;
    for (size_t i = 0; i + 1 < n; i++) {
        if (x[i + 1] <= hinge) continue;
        const double x0 = std::max(x[i], hinge), l0 = load(i), l1 = load(i + 1), at0 = l0 + (l1 - l0) * (x0 - x[i]) / (x[i + 1] - x[i]);
        const double mid = 0.5 * (x0 + x[i + 1]), lm = 0.5 * (at0 + l1);
        m += (x[i + 1] - x0) / 6 * (at0 * (x0 - hinge) + 4 * lm * (mid - hinge) + l1 * (x[i + 1] - hinge));
    }
    return m;
}

double SectionCurve::layer(double alpha, bool top, double at) const {
    double t;
    const auto [a, b] = around(alpha, t);
    if (!a) return 0;
    static const Vec& x = chord_nodes();
    const size_t n = x.size(), i = std::min(size_t(std::upper_bound(x.begin(), x.end(), at) - x.begin()), n - 1), k = std::max<size_t>(i, 1), side = top ? 0 : n;
    const double u = std::clamp((at - x[k - 1]) / (x[k] - x[k - 1]), 0.0, 1.0);
    auto of = [&](const Pressures& p) { return p.layer[side + k - 1] + u * (p.layer[side + k] - p.layer[side + k - 1]); };
    return of(*a) + t * (of(*b) - of(*a));
}

SectionCurve::Coefficients SectionTables::View::at(double alpha) const {
    SectionCurve::Coefficients c{0, 0, 0, 0, 0, false};
    for (size_t k = 0; k < weight.size(); k++) {
        const double w = weight[k];
        if (w == 0) continue;
        auto q = curve[k]->at(alpha);
        c.cl += w * q.cl, c.cd += w * q.cd, c.cm += w * q.cm, c.xtr_top += w * q.xtr_top, c.xtr_bot += w * q.xtr_bot, c.extrapolated |= q.extrapolated;
    }
    c.cd = std::exp(c.cd);
    return c;
}
double SectionTables::View::hinge_moment(double alpha, double hinge) const {
    double m = 0;
    for (size_t k = 0; k < weight.size(); k++)
        if (weight[k] > 0) m += weight[k] * curve[k]->hinge_moment(alpha, hinge);
    return m;
}
double SectionTables::View::layer(double alpha, bool top, double x) const {
    double m = 0;
    for (size_t k = 0; k < weight.size(); k++)
        if (weight[k] > 0) m += weight[k] * curve[k]->layer(alpha, top, x);
    return m;
}
double SectionTables::View::cl_max() const {
    double m = 0;
    for (size_t k = 0; k < weight.size(); k++)
        if (weight[k] > 0) m += weight[k] * curve[k]->cl_max;
    return m;
}

// Mach numbers of the tables. Between them the coefficients follow the square of the Mach number; below 0.06 compressibility
// changes less than a printed digit.
static constexpr double machs[] = {0.04, 0.2, 0.3, 0.4, 0.5, 0.6, 0.65, 0.7, 0.75, 0.8};

std::vector<std::pair<SectionTables::Key, double>> SectionTables::corners(const Need& n) {
    const bool high_lift = n.kind != FlapKind::Plain && n.flap > 0;
    const double r = std::log2(std::clamp(n.re, 1e4, 1e9) / 1e4), f = n.hinge > 0 ? std::clamp(n.flap, -40.0, high_lift ? 60.0 : 40.0) / 5 : 0;
    const int ir = int(std::floor(r)), jf = int(std::floor(f));
    int m = 0;
    while (m + 2 < int(std::size(machs)) && n.mach > machs[m + 1]) m++;
    auto square = [&](int k) { return sq2(k ? machs[k] : 0.06); };
    const double g = std::clamp((sq2(n.mach) - square(m)) / (square(m + 1) - square(m)), 0.0, 1.0);
    std::vector<std::pair<Key, double>> out;
    for (int q = 0; q < 8; q++) {
        const double w = (q & 1 ? r - ir : 1 - (r - ir)) * (q & 2 ? f - jf : 1 - (f - jf)) * (q & 4 ? g : 1 - g);
        const int flap = 5 * (jf + (q >> 1 & 1));
        if (w > 0) out.push_back({{n.foil, flap ? n.hinge : 0, flap, ir + (q & 1), m + (q >> 2), flap > 0 ? n.kind : FlapKind::Plain}, w});
    }
    return out;
}
SectionTables::View SectionTables::view(const Need& n) const {
    View v;
    size_t i = 0;
    for (auto& [k, w] : corners(n)) {
        auto near = [&](Key q) {  // this curve or that of the nearest Reynolds number, then Mach number, that was computed
            for (int m = 0; m < int(std::size(machs)); m++)
                for (int down : {-m, m})
                    for (int d = 0; d < 20; d++)
                        for (int side : {-d, d})
                            if (auto c = curves.find({q.foil, q.hinge, q.flap, q.re + side, q.mach + down, q.kind}); c != curves.end()) return c;
            return curves.end();
        };
        auto c = near(k);
        for (int f = k.flap; c == curves.end() && f;) {  // or the nearest flap angle
            f -= f > 0 ? 5 : -5;
            c = near({k.foil, f ? k.hinge : 0, f, k.re, k.mach, f > 0 ? k.kind : FlapKind::Plain});
        }
        if (c == curves.end()) throw Error("no section polar for '" + n.foil + "'");
        v.curve[i] = &c->second, v.weight[i++] = w;
    }
    return v;
}
void SectionTables::prepare(const FoilMap& foils, const std::vector<Need>& needs, const FlowConditions& flow, const Progress& prog) {
    const std::array<double, 3> now{flow.ncrit, flow.xtr_top, flow.xtr_bot};
    if (now != settings) curves.clear(), settings = now;
    std::map<Key, std::optional<SectionCurve>> todo;
    std::set<Key> derived;  // flaps that follow from the section without a flap
    for (auto& n : needs)
        for (auto& [k, w] : corners(n)) {
            if (curves.contains(k)) continue;
            if (k.kind == FlapKind::Plain) {
                todo[k];
                continue;
            }
            derived.insert(k);
            if (Key clean{k.foil, 0, 0, k.re, k.mach, FlapKind::Plain}; !curves.contains(clean)) todo[clean];
        }
    // sections, whose panel matrices serve every Reynolds number, then polars
    struct Section {
        Foil foil;
        std::shared_ptr<const PanelFoil> panels;
        std::pair<double, double> hinge;  // x, y
    };
    std::map<std::tuple<std::string, double, int>, Section> sections;
    for (auto& [k, c] : todo) sections[{k.foil, k.hinge, k.flap}];
    std::vector<decltype(&*sections.begin())> shapes;
    for (auto& t : sections) shapes.push_back(&t);
    parallel_for(shapes.size(), [&](size_t i) {
        auto& [name, hinge, flap] = shapes[i]->first;
        Section& s = shapes[i]->second;
        const Foil& base = foils.at(name);
        const double height = base.hinge && std::abs(base.hinge->first - hinge) < 1e-9 ? base.hinge->second : 0.5;
        s.foil = flap ? base.flapped(hinge, height, flap) : base;
        if (flap) {
            auto [u, l] = base.surfaces({hinge});
            s.hinge = {hinge, l[0] + height * (u[0] - l[0])};
        }
        s.panels = std::make_shared<PanelFoil>(s.foil.x, s.foil.y, Paneling{});
    });
    std::vector<std::pair<const Key, std::optional<SectionCurve>>*> list;
    for (auto& t : todo) list.push_back(&t);
    std::atomic<size_t> done{0};
    parallel_for(list.size(), [&](size_t i) {
        prog.check();
        auto& [k, curve] = *list[i];
        const Section& f = sections.at({k.foil, k.hinge, k.flap});
        PolarSettings s;
        s.flow = flow, s.flow.re = 1e4 * std::exp2(k.re), s.flow.re_type = s.flow.mach_type = 1;
        s.values = range(-14, 20, 1), s.pressures = true, s.hinge = f.hinge, s.flap = k.flap;
        for (int m = k.mach; !curve; m--) {  // where shocks end the boundary-layer solution, the polar of a lower Mach number stands in
            s.flow.mach = machs[m], s.flow.max_iter = 50, s.thorough = false;
            Polar p = run_polar(f.foil, s, {}, f.panels);
            if (p.points.size() < 8 && machs[m] < 0.65) s.thorough = true, s.flow.max_iter = 100, p = run_polar(f.foil, s, {}, f.panels);
            if (p.points.size() >= 8 || m <= 4) curve.emplace(p);
        }
        prog.stage(fmt("section polar %d of %d", int(++done), int(list.size())));
        prog.set(double(done) / double(list.size()));
    });
    for (auto& [k, c] : todo) curves.emplace(k, std::move(*c));
    for (const Key& k : derived) curves.emplace(k, SectionCurve(curves.at({k.foil, 0, 0, k.re, k.mach, FlapKind::Plain}), k.kind, k.hinge, k.flap));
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
