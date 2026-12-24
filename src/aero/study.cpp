#include "aero/study.hpp"

namespace foiley {

static constexpr double g0 = 9.80665;

double Stability::derivative(std::string_view n) const {
    for (auto& [k, v] : derivatives)
        if (k == n) return v;
    throw Error("no derivative '" + std::string(n) + "'");
}

Stability stability(const AeroModel& m, const State& s0, double mass) {
    if (mass <= 0) throw Error("stability needs the aircraft's mass");
    const auto shared = m.influence(s0);
    const double V = s0.speed, rho = m.settings().air.rho, q = 0.5 * rho * V * V, S = m.area, b = m.span, c = m.mac, a = s0.alpha * rad;
    const Vec3 xs{-std::cos(a), 0, -std::sin(a)}, zs{std::sin(a), 0, -std::cos(a)};
    using Six = std::array<double, 6>;  // X Y Z L M N in stability axes
    auto loads = [&](const Point& p) { return Six{p.force.dot(xs), p.force.y, p.force.dot(zs), p.moment.dot(xs), p.moment.y, p.moment.dot(zs)}; };

    // central differences; each entry moves the state by +-1 step
    struct Move {
        std::string name;
        double step;
        std::function<void(State&, double)> apply;
    };
    auto rates = [a](State& s, double p, double r) { s.p += p * std::cos(a) - r * std::sin(a), s.r += p * std::sin(a) + r * std::cos(a); };
    std::vector<Move> moves{
        {"u", 0.02 * V, [](State& s, double h) { s.speed += h; }},
        {"alpha", 1 * rad, [](State& s, double h) { s.alpha += h / rad; }},
        {"beta", 1 * rad, [](State& s, double h) { s.beta += h / rad; }},
        {"p", 0.02 * 2 * V / b, [&](State& s, double h) { rates(s, h, 0); }},
        {"q", 0.01 * 2 * V / c, [](State& s, double h) { s.q += h; }},
        {"r", 0.02 * 2 * V / b, [&](State& s, double h) { rates(s, 0, h); }},
    };
    for (auto& n : m.plane().controls()) moves.push_back({n, 1 * rad, [n](State& s, double h) { s.controls[n] += h / rad; }});
    std::vector<Point> pts(2 * moves.size());
    parallel_for(pts.size(), [&](size_t i) {
        State s = s0;
        moves[i / 2].apply(s, i % 2 ? -moves[i / 2].step : moves[i / 2].step);
        pts[i] = m.solve(s, shared.get());
    });
    std::map<std::string, Six> d;
    Stability out;
    out.speed = V;
    const char* names[6] = {"CX", "CY", "CZ", "Cl", "Cm", "Cn"};
    for (size_t i = 0; i < moves.size(); i++) {
        Six f = loads(pts[2 * i]), e = loads(pts[2 * i + 1]), &r = d[moves[i].name];
        const std::string& n = moves[i].name;
        const double unit = n == "u" ? V : n == "p" || n == "r" ? 2 * V / b : n == "q" ? 2 * V / c : 1;
        for (size_t k = 0; k < 6; k++) {
            r[k] = (f[k] - e[k]) / (2 * moves[i].step);
            const bool lon = n == "u" || n == "alpha" || n == "q", sym = k % 2 == 0;  // X, Z, M belong to the symmetric motion
            if (i >= 6 || lon == sym) out.derivatives.emplace_back(std::string(names[k]) + "_" + n, r[k] * unit / (q * S * (k < 3 ? 1 : k == 4 ? c : b)));
        }
        if (n == "alpha") {
            double cl = (pts[2 * i].cl - pts[2 * i + 1].cl) / (2 * moves[i].step), cm = (pts[2 * i].cm - pts[2 * i + 1].cm) / (2 * moves[i].step);
            out.static_margin = -cm / cl, out.neutral_point = m.inertia().cog.x + out.static_margin * c;
            out.derivatives.insert(out.derivatives.begin(), {"CL_alpha", cl});
        }
    }

    // The tail feels a change of the wing's downwash only after the air has travelled there: loads that follow d(alpha)/dt.
    // The missing downwash is the difference between the tail on its own and the tail behind the wing.
    double z_wdot = 0, m_wdot = 0;
    {
        const Plane& pl = m.plane();
        const Wing& main = pl.main_wing();
        auto quarter = [](const Wing& w) { return w.position.x + w.sections[0].offset + 0.25 * w.sections[0].chord; };
        AeroSettings inviscid = m.settings();
        inviscid.viscous = inviscid.surface = false;
        const FoilMap& foils = m.foils();
        Plane tail = pl;
        std::vector<size_t> aft;
        tail.wings.clear(), tail.bodies.clear(), tail.propellers.clear();
        for (size_t i = 0; i < pl.wings.size(); i++)
            if (&pl.wings[i] != &main && pl.wings[i].kind != WingKind::Fin && quarter(pl.wings[i]) > quarter(main)) aft.push_back(i), tail.wings.push_back(pl.wings[i]);
        if (!aft.empty()) {
            Plane whole = pl;
            whole.bodies.clear(), whole.propellers.clear();
            AeroModel A(tail, foils, inviscid), B(whole, foils, inviscid);
            A.set_cog(m.inertia().cog), B.set_cog(m.inertia().cog);
            auto slope = [&](const AeroModel& k) {
                State up = s0, dn = s0;
                up.alpha += 0.5, dn.alpha -= 0.5;
                auto w = k.influence(s0);
                return std::pair(k.solve(up, w.get()), k.solve(dn, w.get()));
            };
            auto [au, ad] = slope(A);
            auto [bu, bd] = slope(B);
            for (size_t i = 0; i < aft.size(); i++) {
                const double lag = (quarter(pl.wings[aft[i]]) - quarter(main)) / V;
                auto diff = [&](auto f) { return ((f(au, i) - f(ad, i)) - (f(bu, aft[i]) - f(bd, aft[i]))) / rad; };
                z_wdot += lag * diff([&](const Point& p, size_t k) { return p.wing_force[k].dot(zs); }) / V;
                m_wdot += lag * diff([&](const Point& p, size_t k) { return p.wing_moment[k].y; }) / V;
            }
            out.z_wdot = z_wdot, out.m_wdot = m_wdot;
            out.derivatives.emplace_back("Cm_alphadot", m_wdot * V * 2 * V / c / (q * S * c));
        }
    }

    const Inertia& in = m.inertia();
    const double ca = std::cos(a), sa = std::sin(a);
    const double Ix = ca * ca * in.ixx + sa * sa * in.izz - 2 * sa * ca * in.ixz, Iz = sa * sa * in.ixx + ca * ca * in.izz + 2 * sa * ca * in.ixz;
    const double Ixz = in.ixz * (ca * ca - sa * sa) + ca * sa * (in.ixx - in.izz), Iy = in.iyy, det = Ix * Iz - Ixz * Ixz;
    if (!(Iy > 0 && det > 0)) return out;  // point masses alone may leave an axis without inertia: no modes
    auto &U = d["u"], &A = d["alpha"], &B = d["beta"], &P = d["p"], &Q = d["q"], &R = d["r"];
    // m w' = Z_w w + Z_w' w' + ..., solved for w' first
    auto lon = [&](double X, double Z, double M, double kin) {  // kin: V q or 0
        double w = (Z + mass * kin) / (mass - z_wdot);
        return Vec{X / mass, w, (M + m_wdot * w) / Iy};
    };
    auto lat = [&](double Y, double L, double N) { return Vec{Y / mass, (Iz * L + Ixz * N) / det, (Ixz * L + Ix * N) / det}; };
    Vec cu = lon(U[0], U[2], U[4], 0), cw = lon(A[0] / V, A[2] / V, A[4] / V, 0), cq = lon(Q[0], Q[2], Q[4], V);
    out.longitudinal = {{cu[0], cw[0], cq[0], -g0}, {cu[1], cw[1], cq[1], 0}, {cu[2], cw[2], cq[2], 0}, {0, 0, 1, 0}};
    Vec cv = lat(B[1] / V, B[3] / V, B[5] / V), cp = lat(P[1], P[3], P[5]), cr = lat(R[1] - mass * V, R[3], R[5]);
    out.lateral = {{cv[0], cp[0], cr[0], g0}, {cv[1], cp[1], cr[1], 0}, {cv[2], cp[2], cr[2], 0}, {0, 1, 0, 0}};
    for (size_t i = 6; i < moves.size(); i++) {
        const Six& f = d[moves[i].name];
        Vec x = lon(f[0], f[2], f[4], 0), y = lat(f[1], f[3], f[5]);
        x.push_back(0), y.push_back(0);
        out.inputs[moves[i].name] = {x, y};
    }

    auto collect = [](const std::vector<Vec>& k) {
        std::vector<Complex> v;
        for (auto& e : eigen(k))
            if (e.value.imag() >= 0) v.push_back(e.value);
        std::sort(v.begin(), v.end(), [](Complex x, Complex y) { return std::abs(x) > std::abs(y); });
        return v;
    };
    auto L = collect(out.longitudinal), T = collect(out.lateral);
    for (size_t i = 0; i < L.size(); i++)
        out.modes.push_back({L.size() == 2 ? (i ? "phugoid" : "short period") : L[i].imag() > 0 ? (i ? "phugoid" : "short period") : fmt("pitch %d", int(i + 1)), L[i]});
    int real = 0;
    const bool pairs = T.size() == 2;
    for (size_t i = 0; i < T.size(); i++) out.modes.push_back({T[i].imag() > 0 ? (pairs && i ? "roll-spiral" : "dutch roll") : real++ ? "spiral" : "roll", T[i]});
    return out;
}

Response response(const Stability& s, const std::string& control, double degrees, double hold, double duration, int steps) {
    if (s.longitudinal.empty()) throw Error("the aircraft's inertia is missing");
    auto in = s.inputs.find(control);
    if (in == s.inputs.end()) throw Error("no control '" + control + "'");
    Response r;
    std::array<Vec, 2> x{Vec(4), Vec(4)};
    const int sub = 8;
    const double h = duration / steps / sub;
    auto rate = [&](int k, const Vec& y, double t) {
        const auto& A = k ? s.lateral : s.longitudinal;
        const Vec& B = k ? in->second.second : in->second.first;
        Vec f(4);
        for (size_t i = 0; i < 4; i++) {
            if (hold <= 0 || t < hold) f[i] = B[i] * degrees * rad;
            for (size_t j = 0; j < 4; j++) f[i] += A[i][j] * y[j];
        }
        return f;
    };
    for (int n = 0; n <= steps; n++) {
        const auto &l = x[0], &a = x[1];
        r.t.push_back(n * h * sub);
        r.x.push_back({l[0], l[1] / s.speed / rad, l[2] / rad, l[3] / rad, a[0] / s.speed / rad, a[1] / rad, a[2] / rad, a[3] / rad});
        for (int m = 0; m < sub; m++)
            for (int k = 0; k < 2; k++) {
                const double t = (n * sub + m) * h;
                auto plus = [&](const Vec& d, double w) {
                    Vec y = x[size_t(k)];
                    for (size_t i = 0; i < 4; i++) y[i] += w * d[i];
                    return y;
                };
                Vec k1 = rate(k, x[size_t(k)], t), k2 = rate(k, plus(k1, h / 2), t + h / 2), k3 = rate(k, plus(k2, h / 2), t + h / 2), k4 = rate(k, plus(k3, h), t + h);
                for (size_t i = 0; i < 4; i++) x[size_t(k)][i] += h / 6 * (k1[i] + 2 * k2[i] + 2 * k3[i] + k4[i]);
            }
    }
    return r;
}

// ---- studies -------------------------------------------------------------------------------------------------------

StudyResult run_study(const Plane& plane, const FoilMap& foils, const Study& s, const Progress& prog, std::shared_ptr<SectionTables> tables) {
    AeroSettings aero = s.aero;
    aero.air = atmosphere(s.altitude);
    AeroModel m(plane, foils, aero, std::move(tables));
    StudyResult out;
    out.study = s;
    if (s.cog) m.set_cog(*s.cog);
    out.mass = s.mass > 0 ? s.mass : m.inertia().mass;
    out.cog = m.inertia().cog, out.area = m.area, out.span = m.span, out.mac = m.mac;
    const auto names = plane.controls();
    auto known = [&](const std::string& c) {
        if (std::find(names.begin(), names.end(), c) == names.end()) throw Error("plane '" + plane.name + "' has no control '" + c + "'");
    };
    if (s.vary == Vary::Control) known(s.control);
    if (!s.trim.empty()) known(s.trim);
    for (auto& [c, v] : s.state.controls) known(c);
    if (s.level && out.mass <= 0) throw Error("level flight needs the aircraft's mass");
    if (s.power && std::ranges::none_of(plane.propellers, [](auto& p) { return p.thrust > 0 || p.rotor; })) throw Error("thrust can only balance the drag of an aircraft with a propeller that has a thrust or blades");
    const double weight = out.mass * g0;

    std::vector<State> start;
    for (double v : s.values) {
        State t = s.state;
        (s.vary == Vary::Alpha ? t.alpha : s.vary == Vary::Beta ? t.beta : s.vary == Vary::Speed ? t.speed : t.controls[s.control]) = v;
        if (!(t.speed > 0)) throw Error("the speed must be positive");
        start.push_back(t);
    }
    // unknowns of a point: the speed or the angle of attack where the weight is carried, and the trimming control
    const bool find_speed = s.level && s.vary == Vary::Alpha;
    auto solve = [&](const AeroModel& model, State t) -> std::optional<Point> {
        enum Unknown { Speed, Alpha, Trim, Throttle };
        std::vector<Unknown> vary;
        if (s.level) vary.push_back(find_speed ? Speed : Alpha);
        if (!s.trim.empty()) vary.push_back(Trim);
        if (s.power) vary.push_back(Throttle);
        const size_t unknowns = vary.size();
        auto move = [&](State& x, size_t i, double h) {
            if (vary[i] == Speed) x.speed *= std::exp(h);
            else if (vary[i] == Alpha) x.alpha += h;
            else if (vary[i] == Trim) x.controls[s.trim] += h;
            else x.throttle *= std::exp(h);
        };
        auto error = [&](const Point& p) {
            Vec e;
            const double a = p.state.alpha * rad, lift = p.lift + p.thrust.dot({-std::sin(a), 0, std::cos(a)}), qs = 0.5 * aero.air.rho * sq2(p.state.speed) * m.area;
            for (Unknown u : vary) {
                if (u == Speed) e.push_back(std::log(std::max(lift, 1e-3 * weight) / weight));
                if (u == Alpha) e.push_back((lift - weight) / qs);
                if (u == Trim) e.push_back(p.cm);
                if (u == Throttle) e.push_back(-(p.thrust.dot({std::cos(a), 0, std::sin(a)}) + p.drag) / (0.05 * qs));
            }
            return e;
        };
        Point p;
        std::shared_ptr<const AeroModel::Influence> w;
        for (int it = 0; it < 15; it++) {
            prog.check();
            w = model.influence(t, w.get());
            p = model.solve(t, w.get());
            if (!unknowns) return p;
            Vec e = error(p);
            if (find_speed && p.cl <= 0.01) return std::nullopt;
            double worst = 0;
            for (double x : e) worst = std::max(worst, std::abs(x));
            if (worst < 1e-5) return p;
            const size_t n = unknowns;
            Vec J(n * (n + 1));
            for (size_t j = 0; j < n; j++) {
                State x = t;
                const double h = vary[j] == Speed || vary[j] == Throttle ? 0.02 : 0.5;
                move(x, j, h);
                Vec f = error(model.solve(x, w.get()));
                for (size_t i = 0; i < n; i++) J[i + j * n] = (f[i] - e[i]) / h;
            }
            for (size_t i = 0; i < n; i++) J[i + n * n] = -e[i];
            Lu lu(std::move(J), n);
            for (size_t j = 0; j < n; j++) {
                const double lim = vary[j] == Speed || vary[j] == Throttle ? 0.5 : 6;
                move(t, j, std::clamp(lu.extra(0)[j], -lim, lim));
            }
            if (std::abs(t.alpha) > 25 || t.throttle > 20 || (!s.trim.empty() && std::abs(t.controls[s.trim]) > 40)) return std::nullopt;
        }
        double worst = 0;
        for (double x : error(p)) worst = std::max(worst, std::abs(x));
        return worst < 1e-3 ? std::optional(p) : std::nullopt;
    };

    if (aero.viscous) {
        // speeds and deflections to expect, from the inviscid solution
        std::vector<State> expect = start;
        if (s.level || !s.trim.empty()) {
            AeroSettings plain = aero;
            plain.viscous = plain.surface = false;
            AeroModel quick(plane, foils, plain);
            quick.set_cog(m.inertia().cog);
            parallel_for(start.size(), [&](size_t i) {
                if (auto p = solve(quick, start[i])) expect[i] = p->state;
            });
        }
        if (find_speed) {
            auto slow = std::min_element(expect.begin(), expect.end(), [](auto& a, auto& b) { return a.speed < b.speed; });
            State t = *slow;
            t.speed *= 0.85, expect.push_back(t);
        }
        std::vector<State> more;
        for (const State& e : expect) {
            if (!s.trim.empty())
                for (double v : {-4.0, 4.0}) {
                    State t = e;
                    t.controls[s.trim] = std::clamp(t.controls[s.trim] + v, -25.0, 25.0), more.push_back(t);
                }
            if (s.stability)
                for (auto& c : names)
                    for (double v : {-1.0, 1.0}) {
                        State t = e;
                        t.controls[c] += v, more.push_back(t);
                    }
        }
        expect.insert(expect.end(), more.begin(), more.end());
        prog.stage("section polars");
        m.prepare(expect, prog);
    }

    prog.stage("aircraft");
    const bool flexible = std::ranges::any_of(plane.wings, &Wing::flexible);
    std::vector<std::optional<StudyPoint>> pts(start.size());
    std::atomic<size_t> done{0};
    m.influence(start[0]);  // on every core; the points then share its factorisation
    auto one = [&](size_t i) {
        prog.check();
        if (flexible) {
            std::shared_ptr<AeroModel> bent;
            auto r = aeroelastic(plane, [&](const Plane& shape, const Point* last, bool hold) -> std::optional<Point> {
                bent = std::make_shared<AeroModel>(shape, foils, aero, m.tables());
                bent->set_cog(m.inertia().cog);
                if (hold) return bent->solve(last->state);
                return solve(*bent, last ? last->state : start[i]);
            }, weight);
            if (r) {
                pts[i].emplace();
                static_cast<Point&>(*pts[i]) = std::move(r->point);
                pts[i]->divergence = r->divergence;
                pts[i]->bent = std::make_shared<const Plane>(std::move(r->plane));
                if (s.stability) {
                    AeroModel k(*pts[i]->bent, foils, aero, m.tables());
                    k.set_cog(m.inertia().cog);
                    pts[i]->stability = stability(k, pts[i]->state, out.mass);
                }
            }
        } else if (auto p = solve(m, start[i])) {
            pts[i].emplace();
            static_cast<Point&>(*pts[i]) = std::move(*p);
            if (s.stability) pts[i]->stability = stability(m, pts[i]->state, out.mass);
        }
        prog.set(double(++done) / double(start.size()));
    };
    // the matrices of the surface method are too large to hold one per core
    if (aero.surface)
        for (size_t i = 0; i < start.size(); i++) one(i);
    else parallel_for(start.size(), one);
    size_t loose = 0;
    for (size_t i = 0; i < pts.size(); i++) {
        if (!pts[i]) {
            out.failed.push_back(s.values[i]);
            continue;
        }
        loose += !pts[i]->converged;
        out.points.push_back(std::move(*pts[i]));
    }
    if (flexible && !out.failed.empty()) prog.warn("where there is no solution, the flexible wings may have diverged, or the flight condition cannot be reached");
    if (const auto fast = std::ranges::count_if(out.points, &Point::past_divergence)) prog.warn(fmt("%d of %d points: past the drag-divergence Mach number. Shock drag is an estimate, and shocks lower the lift, which is not modelled", int(fast), int(out.points.size())));
    if (loose) prog.warn(fmt("%d of %d points: the section lift is not fully matched (deep stall)", int(loose), int(out.points.size())));
    return out;
}

Flight run_flight(const Plane& plane, const FoilMap& foils, const Study& s, const std::vector<ControlInput>& inputs, double duration, const Progress& prog) {
    if (std::ranges::any_of(plane.wings, &Wing::flexible)) prog.warn("the flight keeps the shape that the wings have in the trimmed state");
    if (!(duration > 0 && duration <= 600)) throw Error("a flight lasts between 0 and 600 seconds");
    auto tables = std::make_shared<SectionTables>();
    Study first = s;
    first.values.resize(std::min<size_t>(first.values.size(), 1));
    const StudyResult trim = run_study(plane, foils, first, prog, tables);
    if (trim.points.empty()) throw Error("the start of the flight could not be trimmed");
    const StudyPoint& p = trim.points[0];
    AeroSettings aero = s.aero;
    aero.air = atmosphere(s.altitude);
    AeroModel m(p.bent ? *p.bent : plane, foils, aero, tables);
    m.set_cog(trim.cog);
    std::vector<State> expect;
    for (double speed : {0.7, 1.0, 1.5})
        for (double part : {0.0, 1.0}) {
            State t = p.state;
            t.speed *= speed;
            for (auto& c : inputs)
                if (c.control != "throttle") t.controls[c.control] += part * c.amount;
            expect.push_back(t);
        }
    prog.stage("section polars");
    m.prepare(expect, prog);
    prog.stage("flight");
    return fly(m, p.state, trim.mass, inputs, duration, 0.05, prog);
}

std::string Flight::csv() const {
    std::string s = "t,north,east,height,speed,alpha,beta,p,q,r,pitch,bank,heading,load_factor,throttle";
    if (path.empty()) return s + "\n";
    std::vector<std::string> names;
    for (auto& m : path)
        for (auto& [c, v] : m.state.controls)
            if (std::find(names.begin(), names.end(), c) == names.end()) names.push_back(c);
    for (auto& c : names) s += "," + c;
    s += ",stalled\n";
    for (auto& m : path) {
        s += fmt("%.3f,%.3f,%.3f,%.3f,%.4f,%.4f,%.4f,%.3f,%.3f,%.3f,%.3f,%.3f,%.3f,%.4f,%.4f", m.t, m.position.x, m.position.y, -m.position.z, m.state.speed, m.state.alpha, m.state.beta, m.state.p / rad, m.state.q / rad,
                 m.state.r / rad, m.pitch, m.bank, m.heading, m.load_factor, m.state.throttle);
        for (auto& c : names) s += fmt(",%.4f", m.state.controls.contains(c) ? m.state.controls.at(c) : 0.0);
        s += fmt(",%d\n", m.stalled);
    }
    return s;
}

std::string StudyResult::csv() const {
    std::vector<std::string> controls;
    for (auto& p : points)
        for (auto& [c, v] : p.state.controls)
            if (std::find(controls.begin(), controls.end(), c) == controls.end()) controls.push_back(c);
    std::string s = "alpha,beta,speed";
    for (auto& c : controls) s += "," + c;
    // the hinge moments of every control surface, by side where there are two
    std::vector<std::pair<std::string, Point::Hinge>> hinges;
    if (!points.empty())
        for (auto& h : points[0].hinges) {
            const auto same = [&](auto& o) { return o.control == h.control; };
            std::string name = h.control;
            if (std::ranges::count_if(points[0].hinges, same) > 1) name += h.port ? "_port" : "_starboard";
            while (std::ranges::any_of(hinges, [&](auto& o) { return o.first == name; })) name += "_2";
            hinges.emplace_back(name, h);
        }
    s += ",CL,CD,CDi,CDv,CDbody,CY,Cl,Cm,Cn,L/D,lift_N,drag_N,sink_m/s,x_cp,e,stalled,converged,CDwave,thrust_N,shaft_power_W,throttle";
    for (auto& h : hinges) s += ",hinge_Nm_" + h.first;
    s += "\n";
    for (auto& p : points) {
        s += fmt("%.4f,%.4f,%.4f", p.state.alpha, p.state.beta, p.state.speed);
        for (auto& c : controls) s += fmt(",%.4f", p.state.controls.contains(c) ? p.state.controls.at(c) : 0.0);
        s += fmt(",%.5f,%.6f,%.6f,%.6f,%.6f,%.5f,%.6f,%.5f,%.6f,%.3f,%.4f,%.5f,%.4f,%.5f,%.4f,%d,%d", p.cl, p.cd, p.cdi, p.cdv, p.cdp, p.cy, p.cr, p.cm, p.cn,
                 p.cd > 0 ? p.cl / p.cd : 0.0, p.lift, p.drag, p.sink(), p.x_cp, p.efficiency, p.stalled, p.converged);
        s += fmt(",%.6f,%.4f,%.3f,%.4f", p.cdw, p.thrust.norm(), p.shaft_power, p.state.throttle);
        for (size_t k = 0; k < hinges.size(); k++) s += fmt(",%.5g", k < p.hinges.size() ? p.hinges[k].moment : 0.0);
        s += "\n";
    }
    return s;
}

std::string StudyResult::summary() const {
    if (points.empty()) return "no point could be solved\n";
    const StudyPoint *ld = &points[0], *top = ld, *sink = nullptr;
    for (auto& p : points) {
        if (p.cd > 0 && p.cl / p.cd > ld->cl / ld->cd) ld = &p;
        if (p.cl > top->cl) top = &p;
        if (study.level && p.cl > 0 && (!sink || p.sink() < sink->sink())) sink = &p;
    }
    std::string s = fmt("mass %.3f kg, CoG x %.4f m, area %.4f m2, span %.3f m, mean chord %.4f m\n", mass, cog.x, area, span, mac);
    s += fmt("best L/D %.2f at alpha %.2f, %.2f m/s, CL %.3f\n", ld->cl / ld->cd, ld->state.alpha, ld->state.speed, ld->cl);
    if (study.vary == Vary::Alpha) {
        s += fmt("%s CL %.3f at alpha %.2f", top != &points.back() ? "maximum" : "largest computed", top->cl, top->state.alpha);
        if (mass > 0) s += fmt(" (level flight at %.2f m/s)", std::sqrt(2 * mass * g0 / (atmosphere(study.altitude).rho * area * std::max(top->cl, 1e-6))));
        s += "\n";
    }
    // the largest moment about each hinge
    std::vector<std::pair<Point::Hinge, const StudyPoint*>> hinges;
    for (auto& p : points)
        for (auto& h : p.hinges) {
            auto at = std::ranges::find_if(hinges, [&](auto& o) { return o.first.control == h.control; });
            if (at == hinges.end()) hinges.push_back({h, &p});
            else if (std::abs(h.moment) > std::abs(at->first.moment)) *at = {h, &p};
        }
    for (auto& [h, p] : hinges) s += fmt("largest hinge moment of the %s %.4g N m at alpha %.2f, %.2f m/s\n", h.control.c_str(), h.moment, p->state.alpha, p->state.speed);
    const StudyPoint* bent = nullptr;
    double far = 0;
    for (auto& p : points)
        if (p.bent)
            for (auto& w : p.bent->wings)
                for (auto& b : w.bend)
                    if (!b.move.empty() && b.move.back().norm() >= far) far = b.move.back().norm(), bent = &p;
    if (bent) {
        double turn = 0;
        for (auto& w : bent->bent->wings)
            for (auto& b : w.bend)
                if (!b.turn.empty() && std::abs(b.turn.back().y) > std::abs(turn)) turn = b.turn.back().y;
        s += fmt("a wing tip moves by up to %.4g m and twists by %.3g deg, at %.2f m/s", far, turn / rad, bent->state.speed);
        double least = 1e30;
        for (auto& p : points)
            if (p.divergence > 0) least = std::min(least, p.divergence);
        s += least < 1e30 ? fmt("; the wings would diverge near %.4g m/s\n", least) : "; no divergence\n";
    }
    if (sink) s += fmt("lowest sink rate %.3f m/s at %.2f m/s\n", sink->sink(), sink->state.speed);
    if (!failed.empty()) {
        s += "no solution at";
        for (double v : failed) s += fmt(" %g", v);
        s += "\n";
    }
    return s;
}

// ---- project file --------------------------------------------------------------------------------------------------

static const char* varies[] = {"alpha", "beta", "speed", "control"};

Json to_json(const Study& s) {
    Json::Object controls;
    for (auto& [c, v] : s.state.controls) controls.emplace_back(c, v);
    Json j = Json::Object{{"name", s.name}, {"plane", s.plane}, {"vary", varies[int(s.vary)]}, {"values", s.values}, {"speed", s.state.speed}, {"alpha", s.state.alpha},
                          {"beta", s.state.beta}, {"p", s.state.p}, {"q", s.state.q}, {"r", s.state.r}, {"controls", controls}, {"level", s.level}, {"trim", s.trim},
                          {"power", s.power}, {"stability", s.stability}, {"throttle", s.state.throttle}, {"technology", s.aero.technology}, {"surface", s.aero.surface}, {"viscous", s.aero.viscous}, {"ncrit", s.aero.ncrit}, {"xtr_top", s.aero.xtr_top}, {"xtr_bot", s.aero.xtr_bot},
                          {"height", s.aero.height}, {"extra_cda", s.aero.extra_cda}, {"seal", s.aero.seal}, {"strips", s.aero.strips}, {"chordwise", s.aero.chordwise},
                          {"altitude", s.altitude}, {"mass", s.mass}};
    if (s.vary == Vary::Control) j.set("control", s.control);
    if (s.cog) j.set("cog", *s.cog);
    return j;
}

Study study_from_json(const Json& j) {
    Study s;
    static const std::vector<std::string> keys{"name", "plane", "vary", "values", "range", "speed", "alpha", "beta", "p", "q", "r", "controls", "level", "trim", "power", "throttle", "technology", "stability", "surface", "viscous", "ncrit",
                                               "xtr_top", "xtr_bot", "height", "extra_cda", "seal", "strips", "chordwise", "altitude", "mass", "control", "cog"};
    for (auto& [k, v] : j.members())
        if (std::find(keys.begin(), keys.end(), k) == keys.end()) throw Error("study: unknown setting '" + k + "'");
    s.name = j["name"].string(s.name), s.plane = j["plane"].string();
    const std::string v = j["vary"].string("alpha");
    auto k = std::find(std::begin(varies), std::end(varies), v);
    if (k == std::end(varies)) throw Error("study: vary must be alpha, beta, speed or control");
    s.vary = Vary(k - std::begin(varies)), s.control = j["control"].string();
    if (!j["values"].is_null()) s.values = j["values"].numbers();
    if (Vec r = j["range"].numbers(); r.size() == 3) s.values = range(r[0], r[1], r[2]);
    s.state.speed = j["speed"].number(15), s.state.alpha = j["alpha"].number(0), s.state.beta = j["beta"].number(0);
    s.state.p = j["p"].number(0), s.state.q = j["q"].number(0), s.state.r = j["r"].number(0);
    for (auto& [c, x] : j["controls"].members()) s.state.controls[c] = x.number(0);
    s.level = j["level"].boolean(false), s.trim = j["trim"].string(), s.power = j["power"].boolean(false), s.state.throttle = j["throttle"].number(1), s.aero.technology = j["technology"].number(0.90), s.stability = j["stability"].boolean(false);
    s.aero.surface = j["surface"].boolean(false), s.aero.viscous = j["viscous"].boolean(true), s.aero.ncrit = j["ncrit"].number(9), s.aero.xtr_top = j["xtr_top"].number(1), s.aero.xtr_bot = j["xtr_bot"].number(1);
    s.aero.height = j["height"].number(0), s.aero.extra_cda = j["extra_cda"].number(0), s.aero.seal = std::clamp(j["seal"].number(s.aero.seal), 0.0, 0.3);
    s.aero.strips = std::clamp(j["strips"].integer(s.aero.strips), 3, 200), s.aero.chordwise = std::clamp(j["chordwise"].integer(s.aero.chordwise), 1, 40);
    s.altitude = j["altitude"].number(0), s.mass = j["mass"].number(0);
    if (!j["cog"].is_null()) s.cog = j["cog"].point();
    return s;
}

const Plane& Project::plane(const std::string& n) const {
    for (auto& p : planes)
        if (p.name == n || n.empty()) return p;
    throw Error(planes.empty() ? "the project has no plane" : "the project has no plane '" + n + "'");
}

Json Project::json() const {
    Json::Array f, p, s;
    for (auto& [n, x] : foils) {
        Json o = Json::Object{{"name", n}, {"x", x.x}, {"y", x.y}};
        if (x.hinge) o.set("hinge", Vec{x.hinge->first, x.hinge->second});
        f.push_back(o);
    }
    for (auto& x : planes) p.push_back(x.json());
    for (auto& x : studies) s.push_back(to_json(x));
    return Json::Object{{"format", 5}, {"name", name}, {"foils", f}, {"planes", p}, {"studies", s}};
}

Project Project::from_json(const Json& j) {
    if (!j["format"].number(0)) throw Error("this is not a Foiley project");
    if (j["format"].number(0) > 5) throw Error("this project was written by a newer version of Foiley");
    Project p;
    p.name = j["name"].string("Project");
    for (const Json& q : j["foils"].items()) {
        Foil f;
        f.name = q["name"].string(), f.x = q["x"].numbers(), f.y = q["y"].numbers();
        if (Vec h = q["hinge"].numbers(); h.size() == 2) f.hinge = {{h[0], h[1]}};
        f.check();
        p.foils[f.name] = f;
    }
    for (const Json& q : j["planes"].items()) p.planes.push_back(Plane::from_json(q));
    for (const Json& q : j["studies"].items()) p.studies.push_back(study_from_json(q));
    if (j["format"].number(0) < 5) p.controls_from_hinges();
    return p;
}

void Project::controls_from_hinges() {
    for (Plane& a : planes)
        for (Wing& w : a.wings) {
            const std::string control = w.kind == WingKind::Main ? "aileron" : w.kind == WingKind::Elevator ? "elevator" : w.kind == WingKind::Fin ? "rudder" : "flap";
            for (size_t i = 0; i + 1 < w.sections.size(); i++) {
                auto x = foils.find(w.foil(i, false)), y = foils.find(w.foil(i + 1, false));
                if (x != foils.end() && y != foils.end() && x->second.hinge && y->second.hinge)
                    w.flaps.push_back({control, w.sections[i].y, w.sections[i + 1].y, x->second.hinge->first, 1, w.kind == WingKind::Main});
            }
        }
}

Project Project::load(const std::string& path) {
    std::string t = read_file(path);
    if (lower(path).ends_with(".xfl")) return read_xfl(t);
    if (lower(path).ends_with(".fl5")) return read_fl5(t);
    if (lower(path).ends_with(".xml")) {
        Project p;
        p.planes.push_back(Plane::from_xml(t));
        p.name = p.planes[0].name;
        for (const Wing& w : p.planes[0].wings)
            for (size_t i = 0; i < w.sections.size(); i++)
                for (bool port : {false, true}) {
                    const std::string& n = w.foil(i, port);
                    if (p.foils.contains(n)) continue;
                    Foil f = Foil::find(n);
                    f.name = n, p.foils[n] = f;
                }
        return p;
    }
    return from_json(Json::parse(t));
}

Project Project::starter() {
    Project p;
    for (auto n : {"NACA 2412", "NACA 0009"}) p.foils[n] = Foil::naca(n);
    p.planes.push_back(Plane::glider("NACA 2412", "NACA 0009"));
    Study a, b;
    a.name = "Lift and drag at 15 m/s", a.plane = b.plane = "Plane", a.values = range(-4, 18, 1);
    b.name = "Trimmed glide", b.vary = Vary::Speed, b.values = range(8, 24, 1), b.level = true, b.trim = "elevator", b.stability = true;
    p.studies = {a, b};
    return p;
}

}  // namespace foiley
