// Checks against exact solutions, thin-airfoil and lifting-line theory, published measurements and conservation laws.
// Usage: foiley_tests [group...]; without arguments every group runs.
#include "aero/rotor.hpp"
#include "aero/study.hpp"

#include <cstdio>
#include <cstring>
#include <filesystem>
#include <random>

using namespace foiley;

static int failures = 0, checks = 0;
static void check(bool ok, const std::string& what) {
    checks++;
    if (!ok) failures++, std::printf("  FAILED %s\n", what.c_str());
}
static void near(double value, double expected, double tolerance, const std::string& what) {
    check(std::abs(value - expected) <= tolerance, fmt("%s: %.6g, expected %.6g +- %.2g", what.c_str(), value, expected, tolerance));
}
template <class F>
static void throws(F f, const std::string& what) {
    try {
        f();
    } catch (const Error&) {
        return check(true, what);
    }
    check(false, what + " should be refused");
}

// ---- core ----------------------------------------------------------------------------------------------------------

static void core() {
    std::mt19937 g(7);
    std::normal_distribution<> N;
    for (size_t n : {1u, 5u, 48u, 49u, 193u}) {
        const size_t m = 3;
        Vec a(n * (n + m)), x(n), b(n);
        for (auto& v : a) v = N(g);
        for (auto& v : x) v = N(g);
        for (size_t j = 0; j < n; j++)
            for (size_t i = 0; i < n; i++) b[i] += a[i + j * n] * x[j];
        Lu lu(a, n);
        lu.solve(b.data());
        double e = 0, r = 0;
        for (size_t i = 0; i < n; i++) {
            e = std::max(e, std::abs(b[i] - x[i]));
            double s = -a[i + (n + 2) * n];
            for (size_t j = 0; j < n; j++) s += a[i + j * n] * lu.extra(2)[j];
            r = std::max(r, std::abs(s));
        }
        check(e < 1e-8 && r < 1e-8, fmt("LU of size %d", int(n)));
    }
    throws([] { Lu(Vec{1, 2, 2, 4}, 2); }, "a singular matrix");
    auto e = eigen({{0, 1, 0, 0}, {-4, -0.4, 0, 0}, {0, 0, -3, 1}, {0, 0, 0, 0.01}});
    double found = 0;
    for (auto& q : e)
        for (Complex want : {Complex(-0.2, std::sqrt(3.96)), Complex(-0.2, -std::sqrt(3.96)), Complex(-3), Complex(0.01)}) found += std::abs(q.value - want) < 1e-9;
    near(found, 4, 0, "eigenvalues");

    std::string text = R"({"a":[1,-2.5e-3,true,null],"b":{"c":"h\u00e9\"\n\ud83d\ude00"},"e":[],"f":{}})";
    Json j = Json::parse(text);
    check(j["b"]["c"].string() == "h\xC3\xA9\"\n\xF0\x9F\x98\x80", "JSON escapes");
    check(Json::parse(j.dump()).dump(2) == j.dump(2), "JSON round trip");
    check(Json::parse(Json(0.1 + 0.2).dump()).number(0) == 0.1 + 0.2, "JSON keeps every bit of a number");
    for (auto s : {"[1,", "{\"a\" 1}", "[1] x", "\"abc", "", "nul", "[01x]", "[0x10]", "[+1]", "[1.2.3]", "[inf]"}) throws([&] { Json::parse(s); }, std::string("JSON ") + s);

    // automatic derivatives against differences
    auto f = [](auto x) { return exp(-1.3 * x) * log(x) / sqrt(x) + tanh(x) * pow(x, 1.7); };
    using D = Dual<1>;
    near(f(D::var(1.4, 0)).d[0], (f(D(1.4 + 1e-6)).v - f(D(1.4 - 1e-6)).v) / 2e-6, 1e-8, "automatic derivative");

    std::atomic<int> sum{0};
    parallel_for(100, [&](size_t i) { parallel_for(10, [&](size_t k) { sum += int(i * k); }); });
    near(sum, 4950 * 45, 0, "nested parallel loops");
    throws([] { parallel_for(50, [](size_t i) { if (i == 33) throw Error("x"); }); }, "an exception in a parallel loop");
    near(atmosphere(0).rho, 1.225, 1e-3, "sea-level density");
    near(atmosphere(11000).rho, 0.3639, 1e-3, "density at 11 km");
}

// ---- airfoil geometry and potential flow -----------------------------------------------------------------------------

static double inviscid_cl(const Foil& f, double alpha, double mach = 0) {
    PolarSettings s;
    s.flow.viscous = false, s.flow.mach = mach;
    return run_point(f, s, alpha, true).value().point.cl;
}

static void foil() {
    auto p = Foil::naca("2412").props();
    near(p.thickness, 0.12, 2e-4, "2412 thickness"), near(p.camber, 0.02, 2e-4, "2412 camber"), near(p.x_camber, 0.4, 0.01, "2412 camber position");
    near(p.le_radius, 1.1019 * 0.0144, 3e-4, "2412 nose radius");
    near(Foil::naca("0012-64").props().x_thickness, 0.4, 0.01, "0012-64 thickness position");
    near(Foil::naca("64A010").props().thickness, 0.10, 1e-3, "64A010 thickness");
    near(Foil::naca("2412 closed TE").props().te_gap, 0, 1e-9, "closed trailing edge");
    throws([] { Foil::naca("99999999"); }, "a wrong designation");
    throws([] { Foil::parse("x\n1 0\n0 0\n", "x"); }, "a file with two points");

    const Foil f = Foil::naca("2412");
    const Foil again = Foil::parse(f.dat(), "x");
    check(again.name == f.name && again.x.size() == f.x.size(), "coordinate file round trip");
    const auto e = Foil::load(TEST_DATA "/foils/e387.dat").props();
    near(e.thickness, 0.0907, 2e-4, "E387 thickness"), near(e.camber, 0.0378, 3e-4, "E387 camber");
    near(f.scaled(1.2, 0.5).props().thickness, 0.144, 5e-4, "scaled thickness");
    near(f.with_te_gap(0.01).props().te_gap, 0.01, 1e-6, "trailing-edge gap");
    near(f.with_high_points(0.4, 0.5).props().x_thickness, 0.4, 0.01, "moved thickness");
    near(Foil::blend(f, Foil::naca("0012"), 0.5).props().camber, 0.01, 2e-4, "blend");
    near(Cst::fit(f, 7).foil("c").props().thickness, 0.12, 5e-4, "class-shape fit");
    near(Parsec{}.foil("p").props().thickness, 0.12, 1e-3, "PARSEC thickness");

    // the potential flow of a Karman-Trefftz section is known exactly
    for (auto [x, y, te] : {std::array{0.08, 0.0, 10.0}, {0.08, 0.08, 10.0}, {0.05, 0.1, 5.0}}) {
        KarmanTrefftz k{x, y, te};
        for (double a : {-3.0, 0.0, 5.0}) near(inviscid_cl(k.foil("k"), a), k.lift(a), 0.004 + 0.003 * std::abs(k.lift(a)), "Karman-Trefftz lift");
    }
    // thin-airfoil theory for the zero-lift angle, d'Alembert, Prandtl-Glauert to first order
    const double slope = inviscid_cl(Foil::naca("0006"), 1) / rad;
    check(slope > 2 * pi && slope < 2 * pi * 1.06, fmt("lift slope of a thin section %.3f", slope));
    near(-inviscid_cl(Foil::naca("2406"), 0) / slope / rad, -2.077, 0.06, "zero-lift angle of a 2 %% camber line");
    const double pg = 1 / std::sqrt(0.75), kaplan = pg + 0.06 / 1.06 * (pg * (pg - 1) + 0.6 * sq2(pg * pg - 1));
    near(inviscid_cl(Foil::naca("0006"), 1, 0.5) / inviscid_cl(Foil::naca("0006"), 1), kaplan, 0.02, "Kaplan's compressibility rule");
    // a flap of 30 % chord: thin-airfoil effectiveness 0.66
    const Foil s = Foil::naca("0006");
    const double tau = inviscid_cl(s.flapped(0.7, 0.5, 3), 0) / (3 * slope * rad), th = std::acos(1 - 2 * 0.7);
    near(tau, 1 - (th - std::sin(th)) / pi, 0.03, "flap effectiveness");

    // inverse design reaches the speeds of another section
    const Foil start = Foil::naca("0012"), goal = Foil::naca("0010");
    PolarSettings i;
    i.flow.viscous = false;
    auto g = run_point(goal, i, 2, true).value();
    auto speed = [&](int side, double x) {
        Vec X, q;
        const size_t nose = size_t(std::min_element(g.x.begin(), g.x.end()) - g.x.begin());
        for (size_t k = side ? nose : nose + 1; side ? k < g.x.size() : k-- > 0; k += size_t(side)) X.push_back(g.x[k]), q.push_back(std::sqrt(std::max(0.0, 1 - g.cp[k])));
        return interp(X, q, x);
    };
    near(inverse_design(start, 2, [&](int side, double x, double q) { return x > 0.005 ? speed(side, x) : q; }).props().thickness, 0.10, 0.004, "inverse design");
}

// ---- boundary layers -------------------------------------------------------------------------------------------------

static void viscous() {
    PolarSettings s;
    // polars of XFOIL 6.99, digit for digit but for the last one
    for (auto [file, foil, top, bottom, wake] : {std::tuple{"n0012", "0012", 9.0, 9.0, 1.0}, {"n23012", "23012", 9.0, 9.0, 1.0}, {"n2412_split", "2412", 5.0, 11.0, 1.0}, {"n2412_wake", "2412", 9.0, 9.0, 2.5}}) {
        s.flow = {}, s.flow.ncrit = top, s.flow.ncrit_bot = bottom, s.flow.wake_length = wake, s.values = range(0, 8, 2);
        const Polar p = run_polar(Foil::naca(foil), s);
        size_t rows = 0;
        for (auto& l : split(read_file(std::string(TEST_DATA "/xfoil/") + file + ".pol"), "\r\n")) {
            auto w = split(l, " ");
            if (w.size() != 9 || !std::isdigit(w[0][0])) continue;
            Vec v;
            for (auto& x : w) v.push_back(std::strtod(x.c_str(), nullptr));
            if (rows >= p.points.size()) break;
            const auto& q = p.points[rows++];
            const std::string id = fmt("XFOIL %s at %g deg: ", file, v[0]);
            near(q.alpha, v[0], 1e-9, id + "angle"), near(q.cl, v[1], 2e-4, id + "lift"), near(q.cd, v[2], 1.6e-5, id + "drag"), near(q.cm, v[4], 2e-4, id + "moment");
            near(q.xtr_top, v[5], 2e-4, id + "upper transition"), near(q.xtr_bot, v[6], 2e-4, id + "lower transition");
        }
        check(rows == 5, std::string("all points of ") + file);
    }
    s = {};
    s.flow.re = 1e6;
    // a very thin section with a tripped, or a wholly laminar, layer is close to a flat plate
    const Foil thin = Foil::naca("0003");
    s.flow.re = 1e5, s.flow.ncrit = 20;
    near(run_point(thin, s, 0, true).value().point.cd, 2 * 1.328 / std::sqrt(1e5), 0.0012, "laminar flat-plate drag");
    s.flow.re = 3e6, s.flow.ncrit = 9, s.flow.xtr_top = s.flow.xtr_bot = 0.02;
    near(run_point(thin, s, 0, true).value().point.cd, 2 * 0.455 / std::pow(std::log10(3e6), 2.58), 0.0008, "turbulent flat-plate drag");

    // NACA 0012 as measured (Abbott & von Doenhoff, smooth, Re 6 million)
    s.flow = {}, s.flow.re = 6e6;
    s.values = range(0, 20, 1);
    auto p = run_polar(Foil::naca("0012"), s);
    check(p.failed.empty(), "0012 polar converges");
    double top = 0;
    for (auto& q : p.points) top = std::max(top, q.cl);
    near(p.points[0].cd, 0.0057, 0.0007, "0012 minimum drag"), near(p.points[8].cl, 0.87, 0.05, "0012 lift at 8 deg"), check(top > 1.5 && top < 1.85, fmt("0012 maximum lift %.3f (measured 1.6; the method is known to give some 10 %% more)", top));
    near(p.points[0].cl, 0, 1e-5, "symmetric section at zero angle"), near(p.points[0].xtr_top, p.points[0].xtr_bot, 1e-3, "symmetric transition");

    // most of the angle range converges at low and high Reynolds numbers, and more drag comes with less Reynolds number
    s.values = range(-8, 14, 1);
    double last = 0;
    for (double re : {3e6, 3e5, 1e5}) {
        s.flow.re = re;
        auto q = run_polar(Foil::naca("2412"), s);
        check(q.failed.size() <= 2, fmt("2412 at Re %.0f: %d points failed", re, int(q.failed.size())));
        double low = 1;
        for (auto& k : q.points) low = std::min(low, k.cd);
        check(low > last, "drag rises as the Reynolds number falls"), last = low;
    }
    // prescribed lift gives the same point as prescribed angle
    s.flow = {}, s.flow.re = 1e6;
    auto a = run_point(Foil::naca("2412"), s, 3, true).value().point, b = run_point(Foil::naca("2412"), s, a.cl, false).value().point;
    near(b.alpha, 3, 0.02, "fixed lift"), near(b.cd, a.cd, 2e-5, "fixed-lift drag");
    s.flow.xtr_top = s.flow.xtr_bot = 0.1;
    check(run_point(Foil::naca("2412"), s, 3, true).value().point.cd > a.cd * 1.2, "a trip raises the drag");
    throws([&] { s.flow.re = -1, run_polar(Foil::naca("2412"), s); }, "a negative Reynolds number");

    OptimiseSettings o;
    o.points = {{0.5, 1e6, 1, false}}, o.generations = 6, o.min_thickness = 0.115;
    auto r = optimise(Foil::naca("2412"), o);
    check(r.score < r.initial * 0.97 && r.foil.props().thickness > 0.1145, fmt("optimiser: %.4f to %.4f, t/c %.4f", r.initial, r.score, r.foil.props().thickness));
    Progress stop;
    stop.cancel();
    throws([&] { run_polar(Foil::naca("2412"), PolarSettings{{}, {}, Sweep::Alpha, {0, 1}}, stop); }, "a cancelled run");
}

// ---- wings -----------------------------------------------------------------------------------------------------------

static const FoilMap& foils() {
    static const FoilMap m{{"0012", Foil::naca("0012")}, {"2412", Foil::naca("2412")}, {"0009", Foil::naca("0009")}};
    return m;
}
static Plane wing(double span, double root, double tip, double sweep_offset, const std::string& foil = "0012") {
    Plane p;
    Wing w;
    w.sections = {{0, root, 0, 0, 0, foil, ""}, {span / 2, tip, sweep_offset, 0, 0, foil, ""}};
    p.wings = {w};
    return p;
}
static State at(double alpha, double speed = 15) {
    State s;
    s.alpha = alpha, s.speed = speed;
    return s;
}

static void wings() {
    AeroSettings i;
    i.viscous = false;
    auto slope = [&](const Plane& p, double speed = 15) { return AeroModel(p, foils(), i).solve(at(1, speed)).cl / rad; };
    // lifting-surface values of rectangular flat plates
    near(slope(wing(2, 1, 1, 0)), 2.474, 0.02, "lift slope, aspect ratio 2");
    near(slope(wing(1, 1, 1, 0)), 1.460, 0.02, "lift slope, aspect ratio 1");
    near(slope(wing(1000, 1, 1, 0)), 2 * pi, 0.03, "lift slope, infinite span");
    // sweep: 2 pi cos(sweep) for a long wing; compressibility for a long straight wing
    near(slope(wing(200, 1, 1, 100)), 2 * pi * std::cos(pi / 4), 0.09, "lift slope of a long swept wing");
    near(slope(wing(1000, 1, 1, 0), 0.5 * 340.294) / slope(wing(1000, 1, 1, 0)), 1 / std::sqrt(0.75), 0.01, "Prandtl-Glauert");

    // an elliptic planform: efficiency 1 and Prandtl's lift slope
    Plane e = wing(20, 1, 1, 0);
    e.wings[0].sections.clear();
    for (int k = 0; k <= 30; k++) {
        double y = 10 * std::sin(0.5 * pi * std::min(k / 30.0, 0.995)), c = std::sqrt(1 - y * y / 100);
        e.wings[0].sections.push_back({y, c, 0.25 * (1 - c), 0, 0, "0012", ""});
    }
    auto el = AeroModel(e, foils(), i).solve(at(2));
    near(el.efficiency, 1, 0.012, "elliptic wing efficiency");
    const double AR = 400 / (pi * 5);
    near(el.cl / (2 * rad), 2 * pi / (1 + 2 / AR), 0.12, "elliptic wing lift slope");

    // the induced drag of the pressures and of the far wake agree, and it does not depend on the resolution
    Plane t = wing(10, 1.4, 0.6, 0.2);
    Vec drag;
    for (int n : {12, 24, 48}) {
        i.strips = n;
        auto p = AeroModel(t, foils(), i).solve(at(4));
        drag.push_back(p.cdi);
        if (n == 48) {
            const Vec3 w{std::cos(4 * rad), 0, std::sin(4 * rad)};
            near(p.wing_force[0].dot(w) / p.drag, 1, 0.03, "near-field and far-field induced drag");
        }
    }
    near(drag[0] / drag[2], 1, 0.004, "convergence of the induced drag");
    i.strips = 20;

    // near the ground lift rises and induced drag falls; far away nothing changes
    auto free = AeroModel(t, foils(), i).solve(at(4));
    i.height = 1;
    auto low = AeroModel(t, foils(), i).solve(at(4));
    i.height = 1000;
    auto high = AeroModel(t, foils(), i).solve(at(4));
    i.height = 0;
    check(low.cl > 1.05 * free.cl && low.cdi / sq2(low.cl) < 0.7 * free.cdi / sq2(free.cl), "ground effect");
    near(high.cl, free.cl, 1e-5, "ground out of reach");
    near(low.cdi / sq2(low.cl) / (free.cdi / sq2(free.cl)), 1 - (1 - 1.32 * 0.1) / (1.05 + 7.4 * 0.1), 0.03, "Wieselsberger's ground factor");

    // symmetry: a mirrored condition gives mirrored loads
    State s = at(3), m = s;
    s.beta = 6, m.beta = -6;
    AeroModel k(t, foils(), i);
    auto a = k.solve(s), b = k.solve(m);
    near(a.cl, b.cl, 1e-9, "lift in mirrored sideslip"), near(a.cr, -b.cr, 1e-9, "roll in mirrored sideslip"), near(a.cn, -b.cn, 1e-7, "yaw in mirrored sideslip");

    // coupled to section polars: a very long wing carries its section's lift and drag, stall included
    Plane big = wing(400, 1, 1, 0, "2412");
    AeroSettings v;
    AeroModel w(big, foils(), v);
    std::vector<State> st;
    for (double x : {0.0, 6.0, 20.0}) st.push_back(at(x));
    w.prepare(st);
    PolarSettings ps;
    ps.flow.re = 15 / v.air.nu, ps.flow.mach = 0.04;
    for (auto& x : st) {
        auto q = w.solve(x);
        auto& mid = q.strips[0];
        check(q.converged, "coupled solution converges");
        if (x.alpha < 10) {
            auto two = run_point(Foil::naca("2412"), ps, x.alpha, true).value().point;
            near(mid.cl, two.cl, 0.05, "lift of a very long wing"), near(mid.cd, two.cd, 0.0006, "drag of a very long wing");
        } else check(q.stalled, "a wing at 20 degrees is stalled");
    }
    // a finite wing reaches nearly, but not more than, the section's maximum lift
    Plane r = wing(8, 1, 1, 0, "2412");
    AeroModel f(r, foils(), v);
    st.clear();
    for (double x = 10; x <= 24; x++) st.push_back(at(x));
    f.prepare(st);
    double cl = 0, section = 0;
    for (auto& x : st) {
        auto q = f.solve(x);
        cl = std::max(cl, q.cl), section = q.strips[0].cl_max;
        check(q.converged, fmt("stalled solution at %g degrees", x.alpha));
    }
    check(cl > 0.82 * section && cl < section, fmt("maximum lift of a wing %.3f, of its section %.3f", cl, section));
}

// ---- surface method ------------------------------------------------------------------------------------------------

static void surface() {
    AeroSettings s, l;
    s.viscous = l.viscous = false, s.surface = true;
    // the middle of a very long wing has the pressures of its section
    PolarSettings two;
    two.flow.viscous = false;
    const auto section = run_point(Foil::naca("2412"), two, 4, true).value();
    const size_t nose = size_t(std::min_element(section.x.begin(), section.x.end()) - section.x.begin());
    AeroModel m(wing(200, 1, 1, 0, "2412"), foils(), s);
    auto r = m.solve(at(4));
    const size_t mid = m.strip_count() / 2, around = size_t(4 * s.chordwise);
    near(r.strips[mid].cl, section.point.cl, 0.01, "lift of a long wing's section");
    double error = 0;
    for (size_t i = 0; i < around; i++) {
        const auto& p = m.skin()[mid * around + i];
        Vec X, C;
        if (p.normal.z > 0)
            for (size_t k = nose + 1; k-- > 0;) X.push_back(section.x[k]), C.push_back(section.cp[k]);
        else
            for (size_t k = nose; k < section.x.size(); k++) X.push_back(section.x[k]), C.push_back(section.cp[k]);
        if (p.centre.x > 0.03 && p.centre.x < 0.97) error = std::max(error, std::abs(r.cp[mid * around + i] - interp(X, C, p.centre.x)));
    }
    check(error < 0.05, fmt("pressures of a long wing's section, error %.3f", error));

    // the pressures and the far wake give the same drag, and the result hardly depends on the number of panels
    const Vec3 w{std::cos(4 * rad), 0, std::sin(4 * rad)};
    const auto a = AeroModel(wing(6, 1, 1, 0), foils(), s).solve(at(4)), thin = AeroModel(wing(6, 1, 1, 0), foils(), l).solve(at(4));
    near(a.wing_force[0].dot(w) / a.drag, 1, 0.03, "drag of the pressures and of the far wake");
    check(a.cl > 1.05 * thin.cl && a.cl < 1.1 * thin.cl, fmt("thickness raises the lift slope: %.4f and %.4f", a.cl, thin.cl));
    s.strips = 12, s.chordwise = 5;
    near(AeroModel(wing(6, 1, 1, 0), foils(), s).solve(at(4)).cl, a.cl, 0.003, "lift with fewer panels");
    s.strips = 20, s.chordwise = 8;
    // Goethert: the section in the stretched space is thinner, so thickness adds less
    const double beta = std::sqrt(0.75);
    near(AeroModel(wing(1000, 1, 1, 0), foils(), s).solve(at(1, 0.5 * 340.294)).cl / AeroModel(wing(1000, 1, 1, 0), foils(), s).solve(at(1)).cl, (1 / beta + 0.77 * 0.12) / (1 + 0.77 * 0.12), 0.01, "Goethert's rule");

    // spheroids: their highest speed and Munk's moment (Lamb's inertia coefficients)
    for (auto [radius, speed, munk] : {std::tuple{0.5, 1.2101, 0.4932}, {0.1, 1.0207, 0.9391}}) {
        Plane b = wing(0.02, 0.01, 0.01, 0);
        b.wings[0].position = {1, 0, 3};
        Body body;
        for (double x : distribution(Spacing::Cosine, 60)) body.frames.push_back({2 * x, 0, 2 * radius * std::sqrt(x * (1 - x)), 2 * radius * std::sqrt(x * (1 - x))});
        b.bodies = {body};
        AeroModel k(b, foils(), s);
        k.set_cog({1, 0, 0});
        const auto level = k.solve(at(0)), up = k.solve(at(2));
        double low = 0;
        for (size_t i = 0; i < level.cp.size(); i++)
            if (k.skin()[i].body >= 0) low = std::min(low, double(level.cp[i]));
        near(std::sqrt(1 - low), speed, 0.003, "highest speed on a spheroid");
        near(up.moment.y / (0.5 * 1.225 * 225 * 2 * 2 * rad * 4 / 3 * pi * radius * radius), munk, 0.01, "Munk moment of a spheroid");
    }

    // symmetry, with the fast symmetric solution and, for a plane that is a hair off, without it
    Project p = Project::starter();
    Plane g = p.planes[0];
    State x = at(3), y = x;
    x.beta = 5, y.beta = -5, x.controls = {{"aileron", 4}, {"rudder", 3}}, y.controls = {{"aileron", -4}, {"rudder", -3}};
    for (bool skin : {false, true}) {
        s.surface = skin;
        AeroModel k(g, p.foils, s);
        const auto c = k.solve(x), d = k.solve(y);
        near(c.cl, d.cl, 1e-8, "lift in mirrored sideslip"), near(c.cr, -d.cr, 1e-8, "roll in mirrored sideslip"), near(c.cn, -d.cn, 1e-8, "yaw in mirrored sideslip");
        Plane off = g;
        off.wings[1].position.y = 1e-6;
        const auto e = AeroModel(off, p.foils, s).solve(x);
        near(e.cl, c.cl, 2e-5, "lift without use of the symmetry"), near(e.cn, c.cn, 1e-5, "yaw without use of the symmetry"), near(e.cdi, c.cdi, 2e-6, "drag without use of the symmetry");
    }
    // the wake of the wing passes above, through and below the tail and the fin without a jump in the pitching moment
    AeroModel k(g, p.foils, s);
    Vec cm;
    for (double q = 0; q <= 9; q += 0.5) cm.push_back(k.solve(at(q)).cm);
    double jump = 0;
    for (size_t i = 1; i + 1 < cm.size(); i++) jump = std::max(jump, std::abs(cm[i - 1] - 2 * cm[i] + cm[i + 1]));
    check(jump < 0.0015, fmt("the pitching moment is smooth in angle: %.4f", jump));
    // trimmed viscous flight agrees with the lattice
    Study t;
    t.vary = Vary::Speed, t.values = {11}, t.level = true, t.trim = "elevator", t.stability = true;
    auto tables = std::make_shared<SectionTables>();
    const auto lat = run_study(g, p.foils, t, {}, tables);
    t.aero.surface = true;
    const auto sur = run_study(g, p.foils, t, {}, tables);
    check(lat.points.size() == 1 && sur.points.size() == 1, "trimmed flight with the surface method");
    near(sur.points.at(0).cd, lat.points.at(0).cd, 3e-4, "drag of both methods"), near(sur.points[0].stability->static_margin, lat.points[0].stability->static_margin, 0.04, "static margin of both methods");
    check(study_from_json(to_json(t)).aero.surface, "the method is saved with a study");

    // a fuselage that wing and tail enter: the wing's wake runs inside it and leaves it at some angles
    Body f;
    for (double q : distribution(Spacing::Cosine, 18)) {
        const double w = std::max(0.05, q < 0.35 ? std::sqrt(1 - sq2(1 - q / 0.35)) : 1 - 0.8 * sq2((q - 0.35) / 0.65));
        f.frames.push_back({1.5 * q, 0.03 * q, 0.055 * w, 0.066 * w});
    }
    f.position = {-0.3, 0, -0.01};
    g.bodies = {f}, g.wings[2].position.z = 0.03;
    AeroModel n(g, p.foils, s);
    cm.clear();
    Vec cl;
    for (double q = -2; q <= 6; q += 0.5) {
        const auto e = n.solve(at(q));
        cl.push_back(e.cl), cm.push_back(e.cm);
    }
    jump = 0;
    double bend = 0;
    for (size_t i = 1; i + 1 < cm.size(); i++) jump = std::max(jump, std::abs(cm[i - 1] - 2 * cm[i] + cm[i + 1])), bend = std::max(bend, std::abs(cl[i - 1] - 2 * cl[i] + cl[i + 1]));
    check(jump < 0.006 && bend < 0.001, fmt("lift and moment with a fuselage are smooth in angle: %.4f, %.4f", bend, jump));
    const auto c = n.solve(x), d = n.solve(y);
    near(c.cl, d.cl, 1e-8, "lift with a fuselage in mirrored sideslip"), near(c.cr, -d.cr, 1e-8, "roll with a fuselage in mirrored sideslip"), near(c.cn, -d.cn, 1e-8, "yaw with a fuselage in mirrored sideslip");
    for (int strips : {12, 30}) {
        AeroSettings o = s;
        o.strips = strips;
        const auto e = AeroModel(g, p.foils, o).solve(at(2));
        near(e.cl, cl[8], 0.006, fmt("lift with a fuselage and %.0f strips", double(strips))), near(e.cm, cm[8], 0.006, fmt("moment with a fuselage and %.0f strips", double(strips)));
    }
}

// ---- wind tunnels ----------------------------------------------------------------------------------------------------

static void tunnel() {
    // NACA Report 530, table VI: rectangular NACA 23012 wing of 6 by 36 ft at 85.5 ft/s in the full-scale tunnel;
    // CL, and Cm about the measured aerodynamic centre
    const double ft = 0.3048, c = 6 * ft;
    FoilMap f{{"23012", Foil::naca("23012")}, {"0012", Foil::naca("0012")}};
    Plane p = wing(36 * ft, c, c, 0, "23012");
    AeroSettings s;
    s.ncrit = 5;
    const Vec3 centre{(0.25 - 0.0191) * c, 0, 0.0887 * c};
    const std::array<double, 3> measured[] = {{-2.6, -0.1, -0.005}, {0.3, 0.1, -0.006}, {3.1, 0.3, -0.006}, {5.8, 0.5, -0.008}, {8.4, 0.7, -0.008}};
    std::vector<State> st;
    for (auto& x : measured) st.push_back(at(x[0], 85.5 * ft));
    for (bool skin : {false, true}) {
        s.surface = skin;
        AeroModel m(p, f, s);
        m.set_cog(centre), m.prepare(st);
        for (size_t i = 0; i < st.size(); i++) {
            auto r = m.solve(st[i]);
            near(r.cl, measured[i][1], skin ? 0.03 : 0.025, fmt("23012 wing, lift at %.1f deg", measured[i][0]));
            near(r.cm, measured[i][2], 0.008, fmt("23012 wing, moment at %.1f deg", measured[i][0]));
        }
    }
    // NACA Report 540, table V: lift slope of a 5 by 30 inch NACA 0012 wing with a round fuselage, over that of the wing
    // alone; the wing's quarter chord lies `ahead` chords in front of the fuselage's
    const double radius = std::sqrt(9.29 / pi) / 5, length = 20.156 / 5;
    s.viscous = false;
    auto cl = [&](std::optional<double> ahead) {
        Plane q = wing(6, 1, 1, 0);
        if (ahead) {
            Body b;
            for (double t : distribution(Spacing::Cosine, 24)) {
                double y = radius * std::max(0.02, t < 0.4 ? std::sqrt(1 - sq2(1 - t / 0.4)) : 1 - sq2((t - 0.4) / 0.6));  // a guess: the report gives no ordinates
                b.frames.push_back({t * length, 0, y, y});
            }
            b.position = {0.25 + *ahead - 0.25 * length, 0, 0}, q.bodies = {b};
        }
        return AeroModel(q, f, s).solve(at(2)).cl;
    };
    for (bool skin : {false, true}) {
        s.surface = skin;
        const double alone = cl({});
        for (auto [ahead, slope] : {std::pair{0.64, 0.078}, {0.25, 0.079}, {0.0, 0.080}, {-0.25, 0.081}, {-0.75, 0.082}})
            near(cl(ahead) / alone, slope / 0.077, 0.045, fmt("lift with a fuselage %.2f chords back", ahead));
    }
}

// ---- aircraft --------------------------------------------------------------------------------------------------------

static void aircraft() {
    Project p = Project::starter();
    Plane& g = p.planes[0];
    AeroSettings i;
    i.viscous = false;
    AeroModel m(g, p.foils, i);
    auto base = m.solve(at(3));
    auto with = [&](auto change) {
        State s = at(3);
        change(s);
        return m.solve(s);
    };
    check(with([](State& s) { s.controls["elevator"] = 5; }).cm < base.cm - 0.03, "elevator down pitches down");
    check(with([](State& s) { s.controls["aileron"] = 5; }).cr < -0.005, "starboard aileron down rolls to port");
    check(with([](State& s) { s.controls["rudder"] = 5; }).cn != 0, "rudder yaws");
    check(with([](State& s) { s.beta = 5; }).cn > 0, "weathercock stability");
    check(with([](State& s) { s.beta = 5; }).cr < 0, "dihedral effect");
    check(with([](State& s) { s.p = 0.5; }).cr < 0 && with([](State& s) { s.q = 0.5; }).cm < base.cm && with([](State& s) { s.r = 0.5; }).cn < 0, "rates are damped");
    // strip theory: a rolling wing has about the damping of its lift slope
    const double clp = with([](State& s) { s.p = 0.2; }).cr / (0.2 * m.span / 30);
    check(clp < -0.4 && clp > -0.65, fmt("roll damping %.3f", clp));

    // a slender body in potential flow: no lift, and Munk's moment 2 q alpha volume (k2 - k1 = 1)
    Plane b = wing(0.02, 0.01, 0.01, 0);
    b.wings[0].position = {1, 0, 3};
    Body body;
    double volume = 0;
    for (double x : distribution(Spacing::Cosine, 60)) body.frames.push_back({2 * x, 0, 0.1 * std::sqrt(4 * x * (1 - x)), 0.1 * std::sqrt(4 * x * (1 - x))});
    b.bodies = {body};
    volume = 4.0 / 3 * pi * 1.0 * 0.01;
    AeroModel bm(b, foils(), i);
    bm.set_cog({1, 0, 0});
    auto bp = bm.solve(at(2));
    near(bp.moment.y / (0.5 * 1.225 * 225 * 2 * 2 * rad * volume), 1, 0.06, "Munk moment");
    check(std::abs(bp.force.z) < 0.2 * bp.moment.y, "a closed body carries almost no lift");
    near(body.wetted_area(), 2 * pi * 0.01 * (1 + 1 / 0.1 / std::sqrt(0.99) * std::asin(std::sqrt(0.99))), 0.01, "wetted area of an ellipsoid");

    // inertia of point masses
    Plane q = g;
    for (auto& w : q.wings) w.mass = 0;
    q.point_masses = {{"a", 1, {1, 0, 0}}, {"b", 1, {-1, 0, 0}}, {"c", 2, {0, 0, 1}}, {"d", 2, {0, 0, -1}}};
    auto in = q.inertia(p.foils);
    near(in.ixx, 4, 1e-12, "Ixx"), near(in.iyy, 6, 1e-12, "Iyy"), near(in.izz, 2, 1e-12, "Izz"), near(in.mass, 6, 1e-12, "mass");

    // trimmed level flight and its modes
    Study s;
    s.vary = Vary::Speed, s.values = {9, 12}, s.level = true, s.trim = "elevator", s.stability = true;
    auto tables = std::make_shared<SectionTables>();
    auto r = run_study(g, p.foils, s, {}, tables);
    check(r.points.size() == 2, "trimmed points");
    for (auto& x : r.points) {
        near(x.lift, r.mass * 9.80665, 0.01, "lift carries the weight"), near(x.cm, 0, 1e-4, "trimmed moment");
        auto& z = *x.stability;
        near(z.static_margin, (z.neutral_point - r.cog.x) / r.mac, 1e-9, "static margin");
        check(z.static_margin > 0.03 && z.static_margin < 0.3, "the example is stable in pitch");
        check(z.derivative("Cm_q") < -5 && z.derivative("Cl_p") < -0.3 && z.derivative("Cn_beta") > 0, "damping derivatives");
        bool roll = false, dutch = false;
        for (auto& k : z.modes) {
            if (k.name == "roll") roll = k.value.real() < -5;
            if (k.name == "dutch roll") dutch = k.damping() > 0 && k.frequency() > 0.1;
        }
        check(roll && dutch, "lateral modes");
        auto h = response(z, "aileron", 1, 0, 2);
        check(h.x.back()[5] < -1, "an aileron step rolls the aircraft");
    }
    // in thin air pitch damping hardly matters, and the phugoid approaches Lanchester's period pi sqrt(2) V / g
    {
        Study t = s;
        t.altitude = 19000, t.values = {40}, t.aero.viscous = false;
        auto u = run_study(g, p.foils, t);
        check(u.points.size() == 1, "flight at 19 km");
        for (auto& k : u.points.at(0).stability->modes)
            if (k.name == "phugoid") near(k.frequency() * pi * std::sqrt(2.0) * 40 / 9.80665, 0.93, 0.08, "Lanchester's phugoid");
    }
    // the same study a second time, with the section polars at hand, is identical
    auto r2 = run_study(g, p.foils, s, {}, tables);
    near(r2.points[0].cd, r.points[0].cd, 1e-12, "repeatable");
    s.values = {2};
    check(run_study(g, p.foils, s, {}, tables).failed.size() == 1, "flight below the stalling speed is reported as impossible");
    s.trim = "nothing";
    throws([&] { run_study(g, p.foils, s); }, "an unknown control");

    // a slipstream raises the lift of the wing in it
    Plane blown = g;
    blown.propellers = {{"p", {-0.3, 0, 0}, 0.4, 8, 6000, 0.7, true, 0, 0, {}}};
    check(AeroModel(blown, p.foils, i).solve(at(3)).cl > base.cl * 1.01, "slipstream lift");
}

// ---- propellers ------------------------------------------------------------------------------------------------------

static void propeller() {
    // the momentum bound, and a design that does at its design point what was asked
    RotorModel prop({{"4412", Foil::naca("4412")}}, Air{});
    RotorDesign d;
    d.foil = "4412", d.thrust = 5;
    Rotor rotor = prop.design(d);
    auto o = prop.at(rotor, d.speed, d.rpm);
    near(o.thrust, 5, 0.1, "design thrust");
    const double w = 0.5 * (std::sqrt(225 + 2 * 5 / (1.225 * pi * 0.0225)) - 15);
    check(o.efficiency > 0.5 && o.efficiency < 15 / (15 + w), fmt("propeller efficiency %.3f", o.efficiency));
    check(prop.at(rotor, 30, d.rpm).thrust < 0, "a propeller far beyond its pitch brakes");
}

// ---- files -----------------------------------------------------------------------------------------------------------

static void files() {
    const std::string data = TEST_DATA, tmp = (std::filesystem::temp_directory_path() / ("foiley_test_" + std::to_string(std::random_device{}()) + ".foiley")).string();
    int read = 0;
    for (auto& e : std::filesystem::directory_iterator(data + "/projects")) {
        if (e.path().extension() != ".foiley") continue;
        Project p = Project::load(e.path().string());
        for (auto& q : p.planes) q.check(p.foils);
        p.save(tmp);
        check(Project::load(tmp).json().dump() == p.json().dump(), "round trip of " + e.path().filename().string());
        read++;
    }
    check(read >= 3, "projects of older versions");
    auto old = Project::load(data + "/projects/flapped.foiley");
    check(!old.planes[0].controls().empty(), "hinged foils become control surfaces");
    auto x = Project::load(data + "/glider.xml");
    near(x.planes[0].main_wing().span(), 3, 1e-9, "span from XML"), check(x.planes[0].wings.size() == 3 && x.foils.size() == 2, "wings and foils from XML");
    near(x.planes[0].inertia(x.foils).mass, 1.55, 1e-9, "mass from XML");

    Plane& g = x.planes[0];
    const std::string stl = g.stl(x.foils), avl = g.avl(x.foils);
    uint32_t n = 0;
    std::memcpy(&n, &stl[80], 4);
    check(n > 1000 && stl.size() == 84 + 50 * size_t(n), "STL size");
    // a closed surface encloses the wings' volume, whatever the origin
    double volume = 0;
    for (size_t k = 0; k < n; k++) {
        float v[12];
        std::memcpy(v, &stl[84 + 50 * k], 48);
        Vec3 a{v[3], v[4], v[5]}, b{v[6], v[7], v[8]}, c{v[9], v[10], v[11]};
        volume += a.dot(b.cross(c)) / 6;
    }
    double solid = 0;
    for (const Wing& w : g.wings)
        for (size_t k = 0; k + 1 < w.sections.size(); k++) {
            const double a = w.sections[k].chord, c = w.sections[k + 1].chord;
            solid += (w.two_sided ? 2 : 1) * x.foils.at(w.sections[k].foil).props().area * (a * a + a * c + c * c) / 3 * (w.sections[k + 1].y - w.sections[k].y);
        }
    near(volume / solid, 1, 0.01, "volume inside the STL surface");
    check(avl.find("SURFACE") != avl.npos && avl.find("AIRFOIL") != avl.npos, "AVL file");

    write_file(tmp, stl);
    Body b = Body::from_stl(tmp, 1);
    check(b.length() > 1, "STL read back");
    throws([] { Project::from_json(Json::parse("{}")); }, "a file that is not a project");
    throws([] { study_from_json(Json::parse(R"({"alfa": 1})")); }, "a misspelt setting");
    // projects of xflr5 and flow5
    auto x5 = Project::load(data + "/import/xflr5_all.xfl");
    const Plane& xp = x5.planes.at(0);
    check(x5.planes.size() == 1 && xp.name == "Glider" && x5.foils.size() == 2 && xp.wings.size() == 4 && xp.bodies.size() == 1, "xflr5 project: aircraft and foils");
    near(xp.wings[0].ry, 1.5, 1e-12, "xflr5 incidence"), near(xp.wings[0].sections[1].chord, 0.15, 1e-12, "xflr5 chord"), near(xp.wings[1].position.x, 0.9, 1e-12, "xflr5 tail position");
    {   // the two fins mirror each other and stand up
        const Frame a = xp.wings[2].frame(0.2, true), b = xp.wings[3].frame(0.2, false);
        near(a.le.y, -b.le.y, 1e-12, "xflr5 fins, y"), near(a.le.z, b.le.z, 1e-12, "xflr5 fins, z"), near(a.le.z, 0.2, 1e-12, "xflr5 fins stand up"), near(a.le.y, -0.15, 1e-12, "left fin");
    }
    near(xp.bodies[0].length(), 0.9, 1e-9, "xflr5 body length"), near(xp.inertia(x5.foils).mass, 0.5 + 0.05 + 0.03 + 0.3 + 0.6 + 3 * 0.05, 1e-9, "xflr5 mass");
    auto xs = Project::load(data + "/import/xflr5_polar.xfl").studies;
    check(xs.size() == 1 && xs[0].level && xs[0].aero.viscous, "xflr5 fixed-lift polar"), near(xs.at(0).state.speed, 12, 1e-12, "xflr5 polar speed"), near(xs[0].aero.extra_cda, 0.005, 1e-12, "xflr5 extra drag");
    near(xs[0].mass, 1.1, 1e-12, "xflr5 polar mass"), near(xs[0].cog.value().x, 0.08, 1e-12, "xflr5 polar CoG"), near(atmosphere(xs[0].altitude).rho, 1.2, 1e-3, "xflr5 air density");
    auto f5 = Project::load(data + "/import/flow5_all.fl5");
    const Plane& fp = f5.planes.at(0);
    check(fp.name == "Flow plane" && fp.wings.size() == 2 && fp.wings[1].kind == WingKind::Fin && fp.bodies.size() == 1, "flow5 project: aircraft");
    near(fp.wings[0].ry, 2, 1e-12, "flow5 incidence"), check(fp.wings[1].frame(0.3, true).le.z > 0.29, "flow5 fin stands up"), near(fp.bodies[0].position.x, -0.25, 1e-12, "flow5 body");
    check(Project::load(data + "/import/flow5_polar.fl5").studies.size() == 1, "flow5 plane polar");
    // damaged files end in an error, never in a crash
    for (auto name : {"xflr5_all.xfl", "xflr5_polar.xfl", "flow5_all.fl5", "flow5_polar.fl5"}) {
        const std::string whole = read_file(data + "/import/" + name);
        const bool flow5 = name[0] == 'f';
        auto read_it = [&](std::string_view b) {
            try {
                (void)(flow5 ? read_fl5(b) : read_xfl(b));
            } catch (const Error&) {
            }
        };
        for (size_t n = 0; n < whole.size(); n += 5) read_it(std::string_view(whole).substr(0, n));
        uint32_t seed = 1;
        for (int k = 0; k < 1500; k++) {
            std::string b = whole;
            for (int j = 0; j < 1 + k % 3; j++) seed = seed * 1664525 + 1013904223, b[seed % b.size()] = char(seed >> 24);
            read_it(b);
        }
    }
    // a NURBS body stays inside the net of its control points: this one is a parabola of half the width
    const std::vector<Vec3> net{{0, 0, 0.1}, {0, 0.1, 0}, {0, 0, -0.1}};
    auto far = net;
    for (Vec3& q : far) q.x = 1;
    const Body tube = Body::from_nurbs("tube", {}, {net, far}, 1, 2);
    near(tube.frames[0].half_height, 0.1, 1e-12, "NURBS body height"), near(tube.frames[0].half_width, 0.05, 1e-12, "NURBS body width"), near(tube.length(), 1, 1e-12, "NURBS body length");
    // flow5's plane XML keeps its angles
    const Plane fx = Plane::from_xml("<xflplane><Units><meter_to_length_unit>0.001</meter_to_length_unit></Units><Plane><Name>P</Name><wing><Name>W</Name><Type>MAINWING</Type><Rx_angle>0</Rx_angle>"
                                     "<Ry_angle>3</Ry_angle><Two_sided>true</Two_sided><Sections><Section><y_position>0</y_position><Chord>200</Chord><Left_Side_FoilName>A</Left_Side_FoilName></Section>"
                                     "<Section><y_position>1000</y_position><Chord>100</Chord><Left_Side_FoilName>A</Left_Side_FoilName></Section></Sections></wing></Plane></xflplane>");
    near(fx.wings.at(0).ry, 3, 1e-12, "flow5 XML incidence"), near(fx.wings[0].span(), 2, 1e-12, "flow5 XML units"), check(fx.wings[0].sections[0].foil == "A", "flow5 XML foil");

    throws([&] { Project::load(data + "/none.foiley"); }, "a missing file");
    std::filesystem::remove(tmp);
}

// ---- physics added in 3.1 --------------------------------------------------------------------------------------------

/// A glider with a slender fuselage, its fin `fin` above the axis.
static Plane with_fuselage(Plane g, double fin) {
    Body f;
    for (double q : distribution(Spacing::Cosine, 18)) {
        const double w = std::max(0.05, q < 0.35 ? std::sqrt(1 - sq2(1 - q / 0.35)) : 1 - 0.8 * sq2((q - 0.35) / 0.65));
        f.frames.push_back({1.5 * q, 0.03 * q, 0.055 * w, 0.066 * w});
    }
    f.position = {-0.3, 0, -0.01};
    g.bodies = {f}, g.wings[2].position.z = fin;
    return g;
}

static void physics() {
    const Project p = Project::starter();
    const Plane& g = p.planes.at(0);
    auto study = [&](Vary vary, Vec values) {
        Study s;
        s.vary = vary, s.values = std::move(values);
        return s;
    };

    // a point of a speed sweep is the point computed alone, up to where shocks form
    {
        Study s = study(Vary::Speed, {40, 240});
        s.state.alpha = 4;
        const auto both = run_study(g, p.foils, s);
        for (size_t i = 0; i < 2; i++) {
            s.values = {both.points.at(i).state.speed};
            const auto one = run_study(g, p.foils, s);
            near(both.points[i].cl, one.points.at(0).cl, 1e-6, "lift in and out of a speed sweep"), near(both.points[i].cd, one.points[0].cd, 1e-7, "drag in and out of a speed sweep");
        }
        check(both.points[0].cdw == 0 && both.points[1].cdw > 1e-3 && both.points[1].past_divergence, "shock drag at 240 m/s only");
        s.aero.technology = 0;
        near(run_study(g, p.foils, s).points.at(0).cdw, 0, 0, "shock drag switched off");
    }

    // the propeller pushes the aircraft: force, moment of the thrust line, torque
    {
        Plane q = g;
        q.propellers = {{"P", {-0.3, 0, 0.1}, 0.25, 4, 8000, 0.75, true, 0, 0, {}}};
        AeroSettings a;
        a.viscous = false;
        const auto off = AeroModel(g, p.foils, a).solve(at(0));
        AeroModel m(q, p.foils, a);
        m.set_cog(AeroModel(g, p.foils, a).inertia().cog);
        const auto on = m.solve(at(0));
        near(on.thrust.norm(), 4, 1e-9, "thrust that is given"), near(on.thrust.x, -4, 1e-9, "direction of the thrust");
        check(on.shaft_power > 4 * 15, "shaft power exceeds the useful power");
        // behind the aircraft, where its slipstream touches nothing, only the moment of the thrust line is left
        q.propellers[0].position.x = 5;
        AeroModel behind(q, p.foils, a);
        behind.set_cog(m.inertia().cog);
        near(behind.solve(at(0)).moment.y - off.moment.y, -4 * (0.1 - m.inertia().cog.z), 0.01, "thrust above the centre of gravity pushes the nose down");
        q.propellers[0].position.x = -0.3;
        State idle = at(0);
        idle.throttle = 0;
        near(m.solve(idle).thrust.norm(), 0, 1e-12, "no throttle, no thrust");
        q.propellers[0].pitch = 10;
        near(AeroModel(q, p.foils, a).solve(at(0)).thrust.z, 4 * std::sin(10 * rad), 1e-9, "tilted thrust line");

        // the throttle balances the drag, with blades too
        RotorModel r({{"4412", Foil::naca("4412")}}, Air{});
        RotorDesign d;
        d.diameter = 0.22, d.hub = 0.022, d.speed = 14, d.rpm = 9000, d.thrust = 3, d.foil = "4412";
        q.propellers[0].pitch = 0, q.propellers[0].rotor = r.design(d), q.propellers[0].rpm = 9000, q.propellers[0].diameter = 0.22;
        FoilMap foils = p.foils;
        foils["4412"] = Foil::naca("4412");
        near(rotor_curve(*q.propellers[0].rotor, foils, Air{}, 9000, 9)->thrust(1.225, 14, 9000, 0.22), 3, 0.06, "thrust curve at the design point");
        Study s = study(Vary::Speed, {12, 16});
        s.level = true, s.trim = "elevator", s.power = true;
        const auto f = run_study(q, foils, s);
        check(f.points.size() == 2, "flight at balanced thrust");
        for (auto& k : f.points) near(k.thrust.norm(), k.drag, 0.01 * k.drag, "thrust equals drag"), near(k.cm, 0, 1e-4, "trimmed with thrust");
        const Plane back = Plane::from_json(Json::parse(q.json().dump()));
        check(back.propellers.at(0).rotor && back.json().dump() == q.json().dump(), "a propeller with blades survives a file");
        foils.erase("4412");
        throws([&] { q.check(foils); }, "blades of an unknown foil");
    }

    // the flow across a fuselage adds drag with the angle, by both methods
    for (bool skin : {false, true}) {
        AeroSettings a;
        a.surface = skin;
        AeroModel m(with_fuselage(g, 0.05), p.foils, a);
        m.prepare({at(0), at(12)});
        const double low = m.solve(at(0)).cdp, high = m.solve(at(12)).cdp;
        check(high > 1.2 * low && high < 3 * low, fmt("body drag at 0 and 12 degrees: %.5f, %.5f", low, high));
    }

    // flexible wings: a cantilever with a load of constant direction at its tip (Bisshopp and Drucker, 1945)
    for (auto [k, up, in] : {std::tuple{1.0, 0.3017, 0.0564}, {5.0, 0.7138, 0.3876}, {10.0, 0.8106, 0.5550}}) {
        Plane b = wing(2, 0.1, 0.1, 0, "0012");
        Wing& w = b.wings[0];
        for (auto& s : w.sections) s.ei = 100, s.gj = 1e9;
        for (int it = 0; it < 300; it++) {
            const Frame f = w.frame(1, false);
            Bend n = bend(w, false, {{1, 1, f.le + f.chord * w.elastic_axis, {0, 0, 100 * k}, {}}});
            const Bend o = w.bend[0];
            for (size_t i = 0; i < o.y.size(); i++) n.move[i] = lerp(o.move[i], n.move[i], 0.3), n.turn[i] = lerp(o.turn[i], n.turn[i], 0.3);
            w.bend[0] = n;
        }
        near(w.bend[0].move.back().z, up, 3e-4, "elastica, height of the tip"), near(-w.bend[0].move.back().y, in, 3e-4, "elastica, shortening");
    }
    // divergence of a long straight wing: q = GJ (pi / 2 L)^2 / (e c^2 a) for strips, and somewhat later for a finite span
    {
        const FoilMap f{{"0012", Foil::naca("0012")}};
        const double L = 20, gj = 2e5, V = std::sqrt(2 * gj * sq2(pi / 2 / L) / (0.2 * 2 * pi) / 1.225);
        Plane b = wing(2 * L, 1, 1, 0, "0012");
        for (auto& s : b.wings[0].sections) s.ei = 1e12, s.gj = gj;
        b.wings[0].elastic_axis = 0.45;
        AeroSettings s;
        s.viscous = false;
        auto bent = [&](double speed) {
            return aeroelastic(b, [&](const Plane& q, const Point*, bool) {
                AeroModel m(q, f, s);
                m.set_cog({});
                return std::optional(m.solve(at(0.05, speed)));
            }, 0);
        };
        const auto slow = bent(0.5 * V), fast = bent(0.9 * V);
        check(slow && fast && slow->divergence > V && slow->divergence < 1.12 * V, fmt("divergence speed %.2f, strip theory %.2f", slow ? slow->divergence : 0, V));
        if (slow && fast) near(slow->divergence, fast->divergence, 0.01 * V, "divergence speed from two speeds");
        check(!bent(1.2 * V), "a wing past its divergence speed");
        Plane stiff = g, soft = g;
        for (auto& k : soft.wings[0].sections) k.ei = 30, k.gj = 20;
        Study t = study(Vary::Alpha, {4});
        const auto r = run_study(soft, p.foils, t);
        check(r.points.size() == 1 && r.points[0].bent && r.points[0].bent->wings[0].bend[0].move.back().z > 0.02, "a loaded wing bends upwards");
        for (auto& k : stiff.wings[0].sections) k.ei = 1e8, k.gj = 1e8;
        near(run_study(stiff, p.foils, t).points.at(0).cl, run_study(g, p.foils, t).points.at(0).cl, 1e-4, "a very stiff wing is a rigid one");
    }

    // small inputs in free flight follow the linear system
    {
        Study s = study(Vary::Speed, {12});
        s.level = true, s.trim = "elevator", s.stability = true, s.aero.viscous = false;  // the polars' kinks have no single slope
        const auto z = *run_study(g, p.foils, s).points.at(0).stability;
        for (auto [c, amount, hold] : {std::tuple{"elevator", -0.3, 0.0}, {"aileron", 0.3, 0.5}}) {
            const Flight f = run_flight(g, p.foils, s, {{c, amount, 0, hold}}, 2);
            const Response h = response(z, c, amount, hold, 2, 40);
            check(f.path.size() == 41 && f.note.empty(), "the flight has its length");
            double error = 0, peak = 0;
            for (size_t i = 0; i < std::min(f.path.size(), h.x.size()); i++) {
                const auto& k = f.path[i];
                const double a = c[0] == 'e' ? k.pitch - f.path[0].pitch : k.bank, b = h.x[i][c[0] == 'e' ? 3 : 7];
                error = std::max(error, std::abs(a - b)), peak = std::max(peak, std::abs(b));
            }
            check(error < 0.03 * peak, fmt("free flight and linear response: %.4f of %.4f deg", error, peak));
        }
        const Flight calm = run_flight(g, p.foils, s, {}, 1);
        near(calm.path.back().state.speed, 12, 0.01, "steady flight stays steady"), near(calm.path.back().load_factor, 1, 0.002, "at one g");
        throws([&] { run_flight(g, p.foils, s, {{"flaps", 1, 0, 0}}, 1); }, "an unknown control in flight");
    }

    // everything new survives a file
    {
        Plane q = g;
        q.wings[0].sections[0].ei = 12, q.wings[0].sections[0].gj = 7, q.wings[0].elastic_axis = 0.4, q.wings[0].flaps[0].kind = FlapKind::Slotted;
        q.propellers = {{"P", {}, 0.2, 1, 5000, 0.7, false, 2, -3, {}}};
        const Plane b = Plane::from_json(Json::parse(q.json().dump()));
        check(b.wings[0].sections[0].ei == 12 && b.wings[0].sections[0].gj == 7 && b.wings[0].elastic_axis == 0.4 && b.wings[0].flaps[0].kind == FlapKind::Slotted && b.propellers[0].pitch == 2 && b.propellers[0].yaw == -3,
              "stiffness, flap type and thrust line survive a file");
        Study s;
        s.power = true, s.state.throttle = 0.5, s.aero.technology = 0.95, s.aero.seal = 0.1;
        const Study t = study_from_json(to_json(s));
        check(t.power && t.state.throttle == 0.5 && t.aero.technology == 0.95 && t.aero.seal == 0.1, "study options survive a file");
        throws([] { flap_kind("krueger"); }, "an unknown flap type");
    }
}

// ---- parts that touch, with the surface method -------------------------------------------------------------------------

static void joints() {
    const Project p = Project::starter();
    // a fin through the wing's wake, on, through or just above the tail and the fuselage, and a T-tail: no false pressures,
    // and forces that the lattice confirms
    auto scan = [&](const Plane& plane, const std::string& what, double fin_limit) {
        AeroSettings a;
        a.viscous = false;
        AeroModel l(plane, p.foils, a);
        a.surface = true;
        AeroModel m(plane, p.foils, a);
        for (double alpha : {-2.0, 5.0}) {
            State s = at(alpha), t = s;
            s.beta = 4, t.beta = -4;
            const auto x = m.solve(s), y = m.solve(t), z = l.solve(s);
            auto fin = [&](const Point& q) {
                double f = 0;
                for (auto& k : q.strips)
                    if (k.wing == 2) f += k.force.y;
                return f;
            };
            check(fin(x) / fin(z) > 0.65 && fin(x) / fin(z) < fin_limit, fmt("%s, alpha %.0f: fin force %.3f, lattice %.3f", what.c_str(), alpha, fin(x), fin(z)));
            near(x.cl, z.cl, 0.02 + 0.13 * std::abs(z.cl), what + ": lift of both methods");
            near(x.cn, -y.cn, 2e-5, what + ": mirrored sideslip");
            float low = 0;
            for (size_t i = 0; i < x.cp.size(); i++)
                if (m.skin()[i].body < 0) low = std::min(low, x.cp[i]);
            check(low > -30, fmt("%s, alpha %.0f: lowest pressure coefficient %.1f", what.c_str(), alpha, double(low)));
        }
    };
    for (double z : {-0.267, -0.12, 0.0, 0.025, 0.03, 0.04, 0.08}) {
        Plane g = p.planes.at(0);
        g.wings[2].position.z = z;
        scan(g, fmt("fin at %.3f m", z), 1.65);
    }
    for (double z : {-0.05, 0.0, 0.03, 0.06}) scan(with_fuselage(p.planes.at(0), z), fmt("fuselage, fin at %.2f m", z), 1.7);

    // fins at the tips of a tail: wherever they touch, the corner is the same. Its thickness gives a little lift
    {
        const FoilMap f{{"0009", Foil::naca("0009")}};
        for (double y : {0.243, 0.25, 0.2565})
            for (double z : {-0.01, 0.0, 0.003}) {
                Plane g = wing(0.5, 0.15, 0.15, 0, "0009");
                for (double side : {-1.0, 1.0}) {
                    Wing w = wing(0.24, 0.15, 0.09, 0.06, "0009").wings[0];
                    w.two_sided = false, w.rx = 90, w.position = {0, side * y, z}, w.name = side < 0 ? "Left" : "Right";
                    g.wings.push_back(w);
                }
                AeroSettings a;
                a.viscous = false, a.surface = true;
                AeroModel m(g, f, a);
                a.surface = false;
                AeroModel l(g, f, a);
                m.set_cog({}), l.set_cog({});
                const auto flat = m.solve(at(0)), up = m.solve(at(4));
                near(flat.cl, 0.0237, 0.007, fmt("tail with fins at y %.4f, z %.3f: lift at 0 degrees", y, z)), near(flat.cy, 0, 1e-5, "and no side force");
                near(up.cl - flat.cl, l.solve(at(4)).cl, 0.065, "its lift at 4 degrees, against the lattice");
            }
    }
}

// ---- published measurements of wings, flaps, propellers ------------------------------------------------------------------

static void published() {
    // sections. NACA Reports 664 and 668: NACA 23012 with flaps at Re 3.5 million; lift at no angle of attack
    {
        const FoilMap f{{"23012", Foil::naca("23012")}, {"0012", Foil::naca("0012")}};
        SectionTables t;
        FlowConditions c;
        c.ncrit = 5;
        struct Row {
            FlapKind kind;
            double hinge, deg, cl, cl_max, tolerance;
        };
        const Row rows[] = {{FlapKind::Slotted, 0.7434, 20, 1.10, 2.43, 0.08}, {FlapKind::Slotted, 0.7434, 30, 1.48, 2.67, 0.08}, {FlapKind::Fowler, 0.7333, 20, 1.5, 2.64, 0.1},
                            {FlapKind::Fowler, 0.7333, 30, 1.95, 2.90, 0.1},   {FlapKind::Split, 0.8, 20, 0.63, 2.12, 0.08},   {FlapKind::Split, 0.8, 30, 0.90, 2.28, 0.08},
                            {FlapKind::Split, 0.8, 60, 1.45, 2.56, 0.08}};
        std::vector<SectionTables::Need> need;
        for (auto& r : rows) need.push_back({"23012", r.hinge, 3.5e6, r.deg, 0.1, r.kind});
        // moment of a plain flap of 0.2 chords about its hinge, on the flap's chord; Report 664, figure 9
        const std::pair<double, double> hinge[] = {{10, -0.08}, {20, -0.18}, {30, -0.27}, {45, -0.38}};
        for (auto& h : hinge) need.push_back({"23012", 0.8, 3.5e6, h.first, 0.1, FlapKind::Plain});
        t.prepare(f, need, c, {});
        for (size_t i = 0; i < std::size(rows); i++) {
            const auto v = t.view(need[i]);
            near(v.at(0).cl, rows[i].cl, rows[i].tolerance, fmt("lift with flap type %d at %.0f degrees", int(rows[i].kind), rows[i].deg));
            // the maximum lift is too high, as it is without a flap (1.74 for 1.52)
            check(v.cl_max() > rows[i].cl_max && v.cl_max() < rows[i].cl_max + 0.5, fmt("maximum lift %.2f, measured %.2f", v.cl_max(), rows[i].cl_max));
        }
        for (size_t i = 0; i < std::size(hinge); i++) near(t.view(need[std::size(rows) + i]).hinge_moment(0, 0.8) / 0.04, hinge[i].second, 0.065, fmt("hinge moment at %.0f degrees", hinge[i].first));

        // NASA TM 81927 (Harris): drag rise of the NACA 0012 without lift at Re 9 million
        AeroSettings s;
        const Plane w = wing(200, 1, 1, 0, "0012");
        Study q;
        s.air.nu = 0.74 * s.air.a / 9e6;
        auto drag = [&](double mach) {
            AeroModel m(w, f, s);
            m.set_cog({});
            m.prepare({at(0, mach * s.air.a)});
            return m.solve(at(0, mach * s.air.a)).cdw;
        };
        near(drag(0.70), 0, 1e-4, "no shock drag at Mach 0.70"), near(drag(0.76), 0.0005, 0.0009, "shock drag at Mach 0.76"), near(drag(0.80), 0.0057, 0.0015, "shock drag at Mach 0.80");
    }

    // NACA TN 1270: wing of aspect ratio 8, taper 2.5, NACA 4416 to 4412, washout 4.5 degrees, Re 4.3 million
    {
        const double ft = 0.3048, b = 15 * ft, S = 27.994 * ft * ft, cr = 2 * S / (b * 1.4), ct = cr / 2.5;
        const FoilMap f{{"4416", Foil::naca("4416")}, {"4412", Foil::naca("4412")}};
        Plane w = wing(b, cr, ct, 0.25 * (cr - ct), "4416");
        w.wings[0].sections[1].foil = "4412", w.wings[0].sections[1].twist = -4.5;
        AeroSettings s;
        s.air.nu = 58 * 1.990 * ft / 4.32e6;
        AeroModel m(w, f, s);
        m.set_cog({0.25 * cr, 0, 0});
        std::vector<State> st;
        for (double a : {0.0, 12.0, 18.0, 20.0, 22.0, 24.0}) st.push_back(at(a, 58));
        m.prepare(st);
        std::vector<Point> r;
        double top = 0;
        for (auto& x : st) r.push_back(m.solve(x)), top = std::max(top, r.back().cl);
        near(r[0].cl, 0.26, 0.02, "tapered wing, lift at 0 degrees"), near(r[1].cl, 1.18, 0.09, "tapered wing, lift at 12 degrees");
        near(r[0].cd - r[0].cdi, 0.0070, 0.0009, "tapered wing, profile drag from the wake survey");
        check(top > 1.54 && top < 1.80, fmt("tapered wing, maximum lift %.2f, measured 1.54", top));
    }

    // NACA TN 1835 and 1669: roll and sideslip derivatives of untapered wings, NACA 0012 across the leading edge
    struct Row {
        double aspect, sweep, damping, dihedral, yaw;  // Clp without lift; -Clbeta per degree and Cnp, over CL
    };
    for (Row r : {Row{2.61, 0, -0.19, 0.0045, -0.05}, {2.61, 45, -0.225, 0.0080, -0.20}, {5.16, 0, -0.365, 0.0012, -0.04}, {5.16, 45, -0.31, 0.0055, -0.13}, {5.16, 60, -0.26, 0.0100, -0.24}}) {
        const FoilMap f{{"s", Foil::naca("0012").scaled(std::cos(r.sweep * rad), 1)}};
        const double b = std::sqrt(r.aspect), c = 1 / b, back = 0.5 * b * std::tan(r.sweep * rad);
        Plane w = wing(b, c, c, back, "s");
        w.wings[0].mass = 1;
        AeroSettings s;
        s.air.nu = 58 * c / 1.2e6;
        AeroModel m(w, f, s);
        m.set_cog({0.25 * c + 0.5 * back, 0, 0});
        m.prepare({at(-1, 58), at(1, 58), at(5, 58)});
        const auto flat = stability(m, at(0, 58), 1), lift = stability(m, at(4, 58), 1);
        const double cl = m.solve(at(4, 58)).cl;
        const std::string what = fmt("aspect ratio %.2f, sweep %.0f: ", r.aspect, r.sweep);
        near(flat.derivative("Cl_p"), r.damping, 0.065, what + "roll damping"), near(-lift.derivative("Cl_beta") * rad / cl, r.dihedral, 0.0017, what + "roll due to sideslip");
        near(lift.derivative("Cn_p") / cl, r.yaw, 0.18, what + "yaw due to roll");
    }

    // UIUC propeller data base (Brandt, Deters, Ananda, Dantsker and Selig): APC Thin Electric 10x7 at 6020 rpm. Its
    // sections are not published; NACA 4409 stands in for them
    {
        const double geometry[][3] = {{0.15, 0.138, 37.86}, {0.20, 0.154, 45.82}, {0.25, 0.175, 44.19}, {0.30, 0.190, 38.35}, {0.35, 0.198, 33.64}, {0.40, 0.202, 29.90}, {0.45, 0.200, 27.02}, {0.50, 0.195, 24.67}, {0.55, 0.186, 22.62},
                                      {0.60, 0.174, 20.88}, {0.65, 0.161, 19.36}, {0.70, 0.145, 17.98}, {0.75, 0.129, 16.74}, {0.80, 0.112, 15.79}, {0.85, 0.096, 14.64}, {0.90, 0.081, 13.86}, {0.95, 0.061, 12.72}, {1.00, 0.040, 11.53}};
        const double measured[][3] = {{0.097, 0.1096, 0.0522}, {0.192, 0.1041, 0.0530}, {0.290, 0.0964, 0.0534}, {0.384, 0.0873, 0.0533}, {0.479, 0.0711, 0.0496}};
        Rotor r;
        r.diameter = 0.254, r.hub = 0.038;
        for (auto& g : geometry) r.stations.push_back({g[0] * 0.127, g[1] * 0.127, g[2], "4409"});
        RotorModel m({{"4409", Foil::naca("4409")}}, Air{});
        for (auto& k : measured) {
            const auto q = m.at(r, k[0] * 6020 / 60 * 0.254, 6020);
            near(q.CT, k[1], 0.009, fmt("thrust coefficient at J = %.3f", k[0])), near(q.CP, k[2], 0.005, fmt("power coefficient at J = %.3f", k[0]));
        }
    }
}

int main(int argc, char** argv) {
    const std::pair<const char*, void (*)()> groups[] = {{"core", core}, {"foil", foil}, {"viscous", viscous}, {"wing", wings}, {"surface", surface}, {"tunnel", tunnel}, {"aircraft", aircraft}, {"propeller", propeller}, {"files", files}, {"physics", physics}, {"joints", joints}, {"published", published}};
    for (auto& [name, run] : groups) {
        bool wanted = argc < 2;
        for (int i = 1; i < argc; i++) wanted |= !std::strcmp(argv[i], name);
        if (!wanted) continue;
        const int before = checks, bad = failures;
        try {
            run();
        } catch (const std::exception& e) {
            failures++, std::printf("  FAILED %s: %s\n", name, e.what());
        }
        std::printf("%-9s %d checks, %d failed\n", name, checks - before, failures - bad);
        std::fflush(stdout);
    }
    return failures ? 1 : 0;
}
