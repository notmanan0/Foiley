#include "aero/influence.hpp"

namespace foiley {

// ---- geometry ------------------------------------------------------------------------------------------------------

AeroModel::AeroModel(const Plane& plane, const FoilMap& foils, const AeroSettings& s, std::shared_ptr<SectionTables> t)
    : pl(plane), foil(foils), cfg(s), in(plane.inertia(foils)), tab(t ? std::move(t) : std::make_shared<SectionTables>()), names(plane.controls()) {
    pl.check(foils);
    const Wing& m = pl.main_wing();
    area = m.area(true), span = m.span(true), mac = m.mac();
    if (area <= 0) area = m.area(), span = m.span();
    const int nc = std::clamp(cfg.chordwise, 1, 40);
    cfg.chordwise = nc;
    for (const Propeller& p : pl.propellers) rotors.push_back(p.rotor ? rotor_curve(*p.rotor, foil, cfg.air, p.rpm, cfg.ncrit) : nullptr);
    std::map<std::string, double> thick;
    auto thickness = [&](const std::string& n) {
        auto [t, added] = thick.emplace(n, 0);
        return added ? t->second = foils.at(n).props().thickness : t->second;
    };

    // chordwise: vortices at 1/4 and control points at 3/4 of each panel; solved once in 2D to know the lattice's own lift slope
    grid = distribution(nc > 3 ? Spacing::Cosine : Spacing::Uniform, nc);
    Vec vx;
    for (int i = 0; i < nc; i++) vx.push_back(grid[i] + 0.25 * (grid[i + 1] - grid[i])), xc.push_back(grid[i] + 0.75 * (grid[i + 1] - grid[i]));
    Vec a(size_t(nc) * 2 * nc);
    for (int j = 0; j < nc; j++) {
        for (int i = 0; i < nc; i++) a[size_t(j) * nc + i] = 1 / (2 * pi * (xc[i] - vx[j]));
        a[size_t(nc + j) * nc + j] = 1;
    }
    Lu lu(a, nc);
    gcl.assign(nc, 0), gcm.assign(nc, 0);
    for (int i = 0; i < nc; i++) {
        for (int j = 0; j < nc; j++) gcl[i] += 2 * lu.extra(i)[j], gcm[i] -= 2 * lu.extra(i)[j] * (vx[j] - 0.25);
        slope2d += gcl[i];
    }

    std::map<std::string, Vec> camber;  // slope of the camber line at the control points
    auto slopes = [&](const std::string& name) -> const Vec& {
        Vec& v = camber[name];
        if (v.empty())
            for (double x : xc) v.push_back(foils.at(name).camber_slope(x));
        return v;
    };
    for (size_t w = 0; w < pl.wings.size(); w++) {
        const Wing& W = pl.wings[w];
        const double y0 = W.sections.front().y, L = W.sections.back().y - y0;
        // spanwise stations: sine spacing towards the tip, exact at sections and flap ends. The flow is sampled halfway in
        // the sine's angle, not in y, which makes the induced drag converge quickly (it is exact for an elliptic load)
        Vec cuts;
        for (auto& c : W.sections) cuts.push_back(c.y);
        for (auto& f : W.flaps)
            for (double y : {f.from, f.to})
                if (y > y0 && y < y0 + L) cuts.push_back(y);
        if (cfg.surface)
            for (bool port : W.sides())
                for (double y : wing_crossings(pl, w, port)) cuts.push_back(y);
        std::sort(cuts.begin(), cuts.end());
        const double full = m.span() / 2, share = std::clamp(std::sqrt(L / full), 0.4, 1.0);
        const int want = std::max(3, int(std::lround(cfg.strips * share)));
        Vec ys, ym;
        for (size_t i = 0; i + 1 < cuts.size(); i++) {
            if (cuts[i + 1] - cuts[i] < 1e-6 * L) continue;
            double t0 = std::asin(std::clamp((cuts[i] - y0) / L, 0.0, 1.0)), t1 = std::asin(std::clamp((cuts[i + 1] - y0) / L, 0.0, 1.0));
            int n = std::max(1, int(std::lround(want * (t1 - t0) / (pi / 2))));
            for (int k = ys.empty() ? 0 : 1; k <= n; k++) ys.push_back(k == 0 ? cuts[i] : k == n ? cuts[i + 1] : y0 + L * std::sin(t0 + (t1 - t0) * k / n));
            for (int k = 0; k < n; k++) ym.push_back(y0 + L * std::sin(t0 + (t1 - t0) * (k + 0.5) / n));
        }
        for (bool port : W.sides()) {
            std::vector<Frame> fr;
            for (double y : ys) fr.push_back(W.frame(y, port));
            for (size_t k = 0; k + 1 < ys.size(); k++) {
                const Frame &A = port ? fr[k + 1] : fr[k], &B = port ? fr[k] : fr[k + 1];
                Strip S;
                S.wing = int(w), S.port = port, S.y = ym[k], S.a = A, S.b = B;
                S.centre = (ym[k] - ys[k]) / (ys[k + 1] - ys[k]);
                if (port) S.centre = 1 - S.centre;
                Vec3 le = lerp(A.le, B.le, S.centre), ch = lerp(A.chord, B.chord, S.centre);
                S.chord = ch.norm(), S.back = ch / S.chord, S.quarter = le + ch * 0.25;
                for (int i = 0; i <= nc; i++) {
                    double v = i < nc ? vx[i] : 1;
                    S.bound_a.push_back(A.le + A.chord * v), S.bound_b.push_back(B.le + B.chord * v);
                    if (i < nc) S.mid.push_back(lerp(S.bound_a[i], S.bound_b[i], S.centre)), S.control.push_back(le + ch * xc[i]);
                }
                Vec3 q = (B.le + B.chord * 0.25) - (A.le + A.chord * 0.25);
                S.up = S.back.cross(q).unit(), S.span = S.up.cross(S.back), S.width = q.dot(S.span);
                size_t i = 0;
                while (i + 2 < W.sections.size() && S.y > W.sections[i + 1].y) i++;
                S.mix = (S.y - W.sections[i].y) / (W.sections[i + 1].y - W.sections[i].y);
                S.inner = W.foil(i, port), S.outer = W.foil(i + 1, port);
                auto mix = [&](double y) { return std::clamp((y - W.sections[i].y) / (W.sections[i + 1].y - W.sections[i].y), 0.0, 1.0); };
                S.mix_a = mix(A.y), S.mix_b = mix(B.y);
                const Vec &fa = slopes(S.inner), &fb = slopes(S.outer);
                for (int j = 0; j < nc; j++) S.slope.push_back(fa[j] + S.mix * (fb[j] - fa[j]));
                S.thickness = thickness(S.inner) + S.mix * (thickness(S.outer) - thickness(S.inner));
                S.flap_part.assign(nc, 0);
                for (auto& f : W.flaps) {
                    if (S.y < f.from || S.y > f.to) continue;
                    if (!S.flap.empty() && (S.all_moving != (f.hinge <= 0) || (f.hinge > 0 && (S.hinge != f.hinge || S.kind != f.kind))))
                        throw Error("wing '" + W.name + "': control surfaces with different hinges or of different kinds overlap");
                    int c = int(std::find(names.begin(), names.end(), f.control) - names.begin());
                    S.flap.emplace_back(c, port && f.differential ? -f.gain : f.gain);
                    S.all_moving = f.hinge <= 0;
                    if (!S.all_moving) S.hinge = f.hinge, S.kind = f.kind;
                    for (int j = 0; j < nc; j++) S.flap_part[j] = std::clamp((grid[j + 1] - f.hinge) / (grid[j + 1] - grid[j]), 0.0, 1.0);
                }
                strips.push_back(std::move(S));
            }
        }
    }
    for (size_t b = 0; b < pl.bodies.size(); b++) {
        const Body& B = pl.bodies[b];
        Vec x = distribution(Spacing::Cosine, 30);
        for (int i = 0; i < 30; i++) {
            double x0 = B.frames[0].x + x[i] * B.length(), x1 = B.frames[0].x + x[i + 1] * B.length();
            BodyFrame f = B.at(0.5 * (x0 + x1));
            auto [per, ar] = B.section(f);
            BodyFrame f0 = B.at(x0), f1 = B.at(x1);
            double dr = 0.5 * (f1.half_width + f1.half_height - f0.half_width - f0.half_height);
            stations.push_back({int(b), B.position + Vec3{f.x, 0, f.z}, x1 - x0, std::sqrt(ar / pi), ar, per * std::hypot(x1 - x0, dr)});
        }
    }
    for (size_t k = 0; k < strips.size(); k++) wakes.push_back({strips[k].bound_a.back(), strips[k].bound_b.back(), strips[k].centre, k, k, false, {}});
    if (cfg.surface) {
        add_skin();
        return;
    }
    // what the bodies answer to a unit cross-flow at each of their stations
    const size_t n = strips.size() * size_t(nc), nb = stations.size();
    body_normal.resize(2 * n * nb);
    for (auto& v : body_velocity) v.resize(2 * n * nb);
    parallel_for(nb ? strips.size() : 0, [&](size_t k) {
        const Strip& S = strips[k];
        for (size_t i = 0; i < size_t(nc); i++) {
            const Vec3 nn = (S.up - S.back * S.slope[i]).unit();
            for (size_t b = 0; b < 2 * nb; b++) {
                const Vec3 unit = b < nb ? Vec3{0, 1, 0} : Vec3{0, 0, 1}, v = body_wash(b % nb, S.mid[i], unit, 0);
                const size_t at = k * size_t(nc) + i + b * n;
                body_normal[at] = body_wash(b % nb, S.control[i], unit, 0).dot(nn);
                for (int d = 0; d < 3; d++) body_velocity[d][at] = float(v[d]);
            }
        }
    });
}

std::array<Vec3, 4> AeroModel::panel(size_t k, int i) const {
    const Strip& s = strips[k];
    auto at = [&](const std::vector<Vec3>& e, double x) {  // the edge is a straight chord line through its first and last points
        double x0 = grid[0] + 0.25 * (grid[1] - grid[0]);
        return e.front() + (e.back() - e.front()) * ((x - x0) / (1 - x0));
    };
    return {at(s.bound_a, grid[i]), at(s.bound_b, grid[i]), at(s.bound_b, grid[i + 1]), at(s.bound_a, grid[i + 1])};
}

double AeroModel::deflection(const Strip& s, const State& st) const {
    double d = 0;
    for (auto [c, g] : s.flap)
        if (auto i = st.controls.find(names[size_t(c)]); i != st.controls.end()) d += g * i->second;
    return d;
}

std::pair<double, double> AeroModel::propeller(size_t i, const State& s) const {
    const Propeller& p = pl.propellers[i];
    const double V = std::max(wind(s).dot(-p.forward()), 0.0) * s.speed;
    if (rotors[i]) return {rotors[i]->thrust(cfg.air.rho, V, p.rpm * s.throttle, p.rotor->diameter), rotors[i]->torque(cfg.air.rho, V, p.rpm * s.throttle, p.rotor->diameter)};
    const double T = p.thrust * s.throttle, U = std::max(V, 0.1), R = 0.5 * p.diameter;
    if (T == 0 || p.rpm <= 0) return {T, 0};
    const double w = 0.5 * (std::sqrt(std::max(U * U + 2 * T / (cfg.air.rho * pi * R * R), 0.01 * U * U)) - U);
    return {T, T * (U + w) / std::max(p.efficiency, 0.1) / (p.rpm * 2 * pi / 60)};
}

SectionTables::Need AeroModel::need(const Strip& k, bool outer, Vec3 wash, double flap, double speed) const {
    return {outer ? k.outer : k.inner, k.hinge, wash.norm() * k.chord / cfg.air.nu, k.all_moving ? 0 : flap, speed / cfg.air.a * straight(k, wash), k.kind};
}

Vec3 AeroModel::wind(const State& s) {
    double a = s.alpha * rad, b = s.beta * rad;
    return {std::cos(a) * std::cos(b), -std::sin(b), std::sin(a) * std::cos(b)};
}

/// Velocity at a point due to one slice of a body: a doublet for the cross-flow it meets and a source for its change of area.
Vec3 AeroModel::body_wash(size_t i, Vec3 at, Vec3 cross, double source) const {
    const BodyStation& b = stations[i];
    Vec3 v;
    // the part of a wing inside a body stands for the lift that the body carries over; it feels no body
    const double across = std::hypot(at.y - b.position.y, at.z - b.position.z);
    if (across < b.radius && std::abs(at.x - b.position.x) < 3 * b.radius + b.length) return v;
    const int n = 1 + int(b.length / (0.5 * b.radius + 0.002 * mac));
    const Vec3 D = cross * (2 * b.area * b.length / n);
    for (int k = 0; k < n; k++) {
        const Vec3 r = at - (b.position + Vec3{b.length * ((k + 0.5) / n - 0.5), 0, 0});
        const double d2 = r.dot(r), f = 1 / (4 * pi * d2 * std::sqrt(d2));
        v += (r * (source / n) + D - r * (3 * D.dot(r) / d2)) * f;
    }
    return v;
}

/// Air velocity at a point of the turning aircraft, with (for the lattice) the flow about the bodies and the propeller slipstreams.
Vec3 AeroModel::onset(const State& s, Vec3 at) const {
    const Vec3 omega{-s.p, s.q, -s.r};
    auto stream = [&](Vec3 p) { return wind(s) * s.speed - omega.cross(p - in.cog); };
    Vec3 v = stream(at);
    for (size_t i = 0; i < stations.size() && !cfg.surface; i++) {
        const BodyStation& b = stations[i];
        const bool first = i == 0 || stations[i - 1].body != b.body, last = i + 1 == stations.size() || stations[i + 1].body != b.body;
        const double s0 = first ? 0 : 0.5 * (stations[i - 1].area + b.area), s1 = last ? 0 : 0.5 * (stations[i + 1].area + b.area);
        const Vec3 u = stream(b.position);
        v += body_wash(i, at, {0, u.y, u.z}, u.x * (s1 - s0));
    }
    // propellers: actuator discs with a contracting, rotating slipstream
    for (size_t i = 0; i < pl.propellers.size(); i++) {
        const Propeller& p = pl.propellers[i];
        const auto [thrust, torque] = propeller(i, s);
        if (thrust == 0) continue;
        const Vec3 aft = -p.forward();
        const double R = 0.5 * (p.rotor ? p.rotor->diameter : p.diameter), V = std::max(s.speed, 0.1), disc = V * V + 2 * thrust / (cfg.air.rho * pi * R * R);
        const double w = 0.5 * (std::sqrt(std::max(disc, 0.01 * V * V)) - V);
        const Vec3 r = at - p.position;
        const double x = r.dot(aft), grow = 1 + x / std::hypot(x, R), rs = R * std::sqrt((V + w) / (V + w * grow));
        const Vec3 out = r - aft * x;
        const double inside = 1 / (1 + std::pow(out.norm() / rs, 12));
        v += aft * (w * grow * inside);
        if (torque != 0 && x > 0) {
            const double spin = 2 * torque / (cfg.air.rho * (V + w) * pi * R * R * rs * rs) * inside;
            v += (aft * (p.clockwise ? -spin : spin)).cross(out);
        }
    }
    return v;
}

void AeroModel::prepare(const std::vector<State>& states, const Progress& prog) {
    if (!cfg.viscous || states.empty()) return;
    std::vector<SectionTables::Need> needs;
    FlowConditions flow;
    flow.ncrit = cfg.ncrit, flow.xtr_top = cfg.xtr_top, flow.xtr_bot = cfg.xtr_bot;
    for (const State& s : states) {
        for (const Strip& k : strips)
            for (bool outer : {false, true}) needs.push_back(need(k, outer, onset(s, k.quarter), deflection(k, s), s.speed));
    }
    tab->prepare(foil, needs, flow, prog);
}

// ---- influence coefficients ----------------------------------------------------------------------------------------

Factor::Factor(Vec rows, size_t n, const Mirror& m, const std::vector<std::vector<std::pair<size_t, double>>>& outputs) : mirror(m) {
    if (mirror.partner.empty())
        for (size_t i = 0; i < n; i++) mirror.partner.push_back(int(i)), mirror.sign.push_back(1);
    for (int i = 0; i < int(n); i++) {
        const int j = mirror.partner[size_t(i)];
        for (int s = 0; s < 2; s++)
            if (j > i || (j == i && (mirror.sign[size_t(i)] > 0) == (s == 0))) part[s].index.push_back(i);
    }
    const size_t no = outputs.size();
    out.assign(no * n, 0);
    Vec both[2];
    for (int s = 0; s < 2; s++) {
        const auto& index = part[s].index;
        const size_t k = index.size();
        const double side = s ? -1 : 1;
        auto value = [&](const double* x, int j) { return mirror.partner[size_t(j)] == j ? x[j] : x[j] + side * mirror.sign[size_t(j)] * x[mirror.partner[size_t(j)]]; };
        both[s].resize(k * (k + no));
        parallel_for(k, [&](size_t i) {
            for (size_t j = 0; j < k; j++) both[s][j + i * k] = value(&rows[size_t(index[i]) * n], index[j]);
        }, 16);
        Vec one(n);
        for (size_t o = 0; o < no; o++) {
            for (auto [j, w] : outputs[o]) one[j] += w;
            for (size_t j = 0; j < k; j++) both[s][j + (k + o) * k] = value(one.data(), index[j]);
            for (auto [j, w] : outputs[o]) one[j] = 0;
        }
    }
    rows = {};
    for (int s = 0; s < 2; s++) {
        const auto& index = part[s].index;
        if (index.empty()) continue;
        part[s].lu = Lu(std::move(both[s]), index.size());
        for (size_t i = 0; i < index.size(); i++) {
            const size_t a = size_t(index[i]), b = size_t(mirror.partner[a]);
            for (size_t o = 0; o < no; o++) {
                const double z = part[s].lu.extra(o)[i];
                if (a == b) out[o + a * no] += z;
                else out[o + a * no] += 0.5 * z, out[o + b * no] += (s ? -0.5 : 0.5) * mirror.sign[a] * z;
            }
        }
    }
}

void Factor::solve(Vec& b) const {
    Vec x(b.size());
    for (int s = 0; s < 2; s++) {
        const auto& index = part[s].index;
        const double side = s ? -1 : 1;
        Vec r(index.size());
        for (size_t i = 0; i < r.size(); i++) {
            const size_t j = size_t(index[i]), k = size_t(mirror.partner[j]);
            r[i] = j == k ? b[j] : 0.5 * (b[j] + side * mirror.sign[j] * b[k]);
        }
        if (!r.empty()) part[s].lu.solve_transposed(r.data());
        for (size_t i = 0; i < r.size(); i++) {
            const size_t j = size_t(index[i]), k = size_t(mirror.partner[j]);
            x[j] += r[i];
            if (j != k) x[k] += side * mirror.sign[j] * r[i];
        }
    }
    b = std::move(x);
}

Vec AeroModel::Influence::load(const Vec& normal) const {
    if (base->source.empty()) return normal;
    const size_t n = normal.size();
    Vec r(n);
    parallel_for(n, [&](size_t i) { r[i] = dot(&base->source[i * n], normal.data(), n); }, 64);
    return r;
}

Vec AeroModel::Influence::circulation(const Vec& normal) const {
    const Vec& R = base->sense.empty() ? base->matrix.response() : base->sense;
    const size_t n = normal.size(), ns = R.size() / std::max<size_t>(n, 1);
    Vec g(ns);
    for (size_t j = 0; j < n; j++)
        for (size_t k = 0; k < ns; k++) g[k] += R[k + j * ns] * normal[j];
    lu.solve(g.data());
    return g;
}

Vec AeroModel::Influence::strengths(const Vec& normal, const Vec& g) const {
    const size_t n = normal.size();
    Vec b = load(normal);
    for (size_t k = 0; k < g.size(); k++)
        for (size_t i = 0; i < n; i++) b[i] -= wake[i + k * n] * g[k];
    base->matrix.solve(b);
    return b;
}

std::shared_ptr<const AeroModel::Influence> AeroModel::influence(const State& st, const Influence* last, double tolerance) const {
    const double mach = st.speed / cfg.air.a;
    if (mach > 0.95) throw Error("the solver covers subsonic flow only");
    const double stretch = 1 / std::sqrt(1 - mach * mach), alpha = cfg.height > 0 ? st.alpha : 0;
    auto out = std::make_shared<Influence>();
    out->wind = wind(st);
    if (last && last->base->alpha == alpha && std::abs(last->base->stretch - stretch) < tolerance) out->base = last->base;
    if (!out->base) {
        std::lock_guard g(lock);
        if (recent && recent->alpha == alpha && recent->stretch == stretch) out->base = recent;
    }
    if (!out->base) {
        out->base = cfg.surface ? skin_base(stretch, alpha) : lattice_base(stretch, alpha);
        std::lock_guard g(lock);
        recent = out->base;
    }
    cfg.surface ? skin_wake(*out, st.alpha) : lattice_wake(*out, st.alpha);
    const size_t ns = strips.size(), n = ns ? out->wake.size() / ns : 0;
    Vec m(ns * ns);
    for (size_t k = 0; k < ns; k++) m[k + k * ns] = 1;
    for (size_t i = 0; i < out->wake.size(); i++) out->wake[i] = out->base->wake[i] - out->wake[i];
    subtract_product(m.data(), out->base->matrix.response().data(), out->wake.data(), ns, ns, n, ns, ns, n);
    for (double& x : out->wake) x = -x;
    out->lu = Lu(std::move(m), ns);

    // far wake: every trailing pair as two infinite lines; the ground is a mirror parallel to the wind
    const Vec3 s = out->wind, up{-std::sin(st.alpha * rad), 0, std::cos(st.alpha * rad)};
    out->trefftz.assign(ns * ns, 0);
    auto flatten = [&](Vec3 p) { return p - s * s.dot(p); };
    for (const WakeStrip& J : wakes) {
        const Vec3 A = flatten(J.a), B = flatten(J.b);
        const double width = (B - A).norm();
        for (const WakeStrip& I : wakes) {
            const Vec3 l = flatten(I.b) - flatten(I.a), nl = s.cross(l), m = lerp(I.a, I.b, I.centre);
            const double core = strips[I.strip].wing == strips[J.strip].wing ? 0 : sq2(0.3 * width);
            auto wash = [&](Vec3 p, Vec3 nn) {
                Vec3 ra = p - A, rb = p - B;
                return (s.cross(rb) / (rb.dot(rb) + core + 1e-14) - s.cross(ra) / (ra.dot(ra) + core + 1e-14)).dot(nn) / (2 * pi);
            };
            double w = wash(flatten(m), nl);
            if (cfg.height > 0) w += wash(flatten(m - up * (2 * (up.dot(m - in.cog) + cfg.height))), nl - up * (2 * up.dot(nl)));
            for (size_t i : {I.strip, I.twin})
                for (size_t j : {J.strip, J.twin}) out->trefftz[i + j * ns] += 0.25 * w;
        }
    }
    return out;
}

// ---- one flight condition ------------------------------------------------------------------------------------------

Point AeroModel::solve(const State& st, const Influence* shared) const {
    std::shared_ptr<const Influence> own;
    if (!shared) own = influence(st), shared = own.get();
    const Influence& I = *shared;
    const size_t ns = strips.size(), nc = size_t(cfg.chordwise), per = cfg.surface ? around : nc, n = cfg.surface ? panels.size() : ns * nc;
    const Vec3 s = wind(st);
    const double rho = cfg.air.rho, q0 = 0.5 * rho * st.speed * st.speed;

    // onset flow, and the angle of zero lift of each strip as the panels see it
    std::vector<Vec3> wash(ns);
    Vec normal(n), tilt(ns * per);  // -V.n, and its change when a strip is turned nose up by a radian
    Vec speed(ns), a0(ns), slope(ns), stretch(ns), cm0(ns), cosine(ns), flap(ns), lift0(ns);
    parallel_for(ns, [&](size_t k) {
        const Strip& S = strips[k];
        flap[k] = deflection(S, st);
        const Vec3 v = wash[k] = onset(st, S.quarter);
        speed[k] = std::max(v.norm(), 1e-6), cosine[k] = straight(S, v);
        stretch[k] = 1 / std::sqrt(1 - sq2(st.speed / cfg.air.a * cosine[k]));  // compressible flow raises a section's lift slope
        slope[k] = (cfg.surface ? flat[k].slope : slope2d) * stretch[k];
        if (cfg.surface) {
            const Vec3 turned = S.up * v.dot(S.back) - S.back * v.dot(S.up);
            for (size_t i = k * per; i < (k + 1) * per; i++) {
                if (panels[i].hidden) continue;
                const Vec3 nn = panels[i].normal.rotated(S.span, flap[k] * rad * skin_flap[i]);
                normal[i] = -onset(st, panels[i].centre).dot(nn), tilt[i] = -turned.dot(nn);
            }
            a0[k] = -(flat[k].lift0 + flat[k].flap * flap[k] * rad) / flat[k].slope;
            return;
        }
        for (size_t i = 0; i < nc; i++) {
            double sl = std::atan(S.slope[i]) - flap[k] * rad * S.flap_part[i];
            Vec3 nn = S.up * std::cos(sl) - S.back * std::sin(sl);
            normal[k * nc + i] = -onset(st, S.control[i]).dot(nn), tilt[k * nc + i] = -v.dot(S.back);
            a0[k] += gcl[i] * std::sin(sl) / slope2d, cm0[k] -= gcm[i] * std::sin(sl) * stretch[k];
        }
    }, 8);
    parallel_for(n - ns * per, [&](size_t i) {
        const SkinPanel& p = panels[ns * per + i];
        if (!p.hidden) normal[ns * per + i] = -onset(st, p.centre).dot(p.normal);
    }, 64);
    Vec circulation = I.circulation(normal);
    for (size_t k = 0; k < ns; k++) lift0[k] = 2 * circulation[k] / (speed[k] * strips[k].chord * cosine[k]);

    Point out;
    out.state = st, out.strips.resize(ns);
    std::vector<std::array<SectionTables::View, 2>> sections(cfg.viscous ? ns : 0);
    for (size_t k = 0; k < sections.size(); k++) {
        const Strip& S = strips[k];
        sections[k] = {tab->view(need(S, false, wash[k], flap[k], st.speed)), tab->view(need(S, true, wash[k], flap[k], st.speed))};
    }
    // section polar of a strip at an effective angle in radians
    auto polar = [&](size_t k, double angle) {
        const Strip& S = strips[k];
        const double deg = angle / rad + (S.all_moving ? flap[k] : 0);
        auto p = sections[k][0].at(deg);
        if (S.mix > 0 && S.inner != S.outer) {
            auto r = sections[k][1].at(deg);
            auto mix = [&](double& u, double v) { u += S.mix * (v - u); };
            mix(p.cl, r.cl), mix(p.cd, r.cd), mix(p.cm, r.cm), mix(p.xtr_top, r.xtr_top), mix(p.xtr_bot, r.xtr_bot);
            p.extrapolated |= r.extrapolated;
        }
        return p;
    };
    Vec cl = lift0, d(ns);
    if (cfg.viscous) {
        // Turn each strip by an angle d until its circulation equals the lift that its viscous section polar gives at the
        // effective angle.  The circulation is linear in d, so Newton works on one unknown per strip.
        const Vec& R = I.base->sense.empty() ? I.base->matrix.response() : I.base->sense;
        Vec C(ns * ns);
        for (size_t j = 0; j < ns; j++) {
            for (size_t i = j * per; i < (j + 1) * per; i++)
                for (size_t k = 0; k < ns; k++) C[k + j * ns] += R[k + i * ns] * tilt[i];
            I.lu.solve(&C[j * ns]);
            for (size_t k = 0; k < ns; k++) C[k + j * ns] *= 2 / (speed[k] * strips[k].chord * cosine[k]);
        }
        Vec falls(ns), res(ns), trial(ns), ctrial(ns);
        auto neighbour = [&](size_t k, int step) -> long {
            long j = long(k) + step;
            return j >= 0 && j < long(ns) && strips[size_t(j)].wing == strips[k].wing && strips[size_t(j)].port == strips[k].port ? j : -1;
        };
        // where lift falls with angle, neighbours are tied together over a third of a chord; without it the span breaks up
        // into arbitrary stalled cells
        auto stiffness = [&](size_t k) { return std::max(0.0, -falls[k]) * sq2(0.33 * strips[k].chord / strips[k].width); };
        auto residual = [&](const Vec& dd, Vec& c, Vec& r, bool slopes) {
            c = lift0;
            for (size_t j = 0; j < ns; j++)
                for (size_t k = 0; k < ns; k++) c[k] += C[k + j * ns] * dd[j];
            double e = 0;
            for (size_t k = 0; k < ns; k++) {
                double a = a0[k] + c[k] / slope[k] - dd[k];
                if (slopes) falls[k] = (polar(k, a + 0.004).cl - polar(k, a - 0.004).cl) / 0.008;
                r[k] = c[k] - polar(k, a).cl;
            }
            for (size_t k = 0; k < ns; k++) {
                for (int step : {-1, 1})
                    if (long j = neighbour(k, step); j >= 0) r[k] += stiffness(k) * (dd[k] - dd[size_t(j)]);
                e += r[k] * r[k];
            }
            return std::sqrt(e / double(ns));
        };
        double err = residual(d, cl, res, true);
        out.converged = err < 1e-4;
        for (int it = 0; it < 60 && !out.converged; it++) {
            Vec J(ns * (ns + 1));
            for (size_t j = 0; j < ns; j++) {
                for (size_t k = 0; k < ns; k++) J[k + j * ns] = C[k + j * ns] * (1 - falls[k] / slope[k]);
                J[j + j * ns] += falls[j];
                for (int step : {-1, 1})
                    if (long k = neighbour(j, step); k >= 0) J[j + j * ns] += stiffness(j), J[j + size_t(k) * ns] -= stiffness(j);
                J[j + ns * ns] = -res[j];
            }
            Lu lu(std::move(J), ns);
            const double* step = lu.extra(0);
            double big = 0;
            for (size_t k = 0; k < ns; k++) big = std::max(big, std::abs(step[k]));
            double rlx = big > 0.1 ? 0.1 / big : 1, best = 1e30, at = rlx;
            for (int half = 0; half < 6; half++, rlx *= 0.5) {
                for (size_t k = 0; k < ns; k++) trial[k] = d[k] + rlx * step[k];
                double e = residual(trial, ctrial, res, false);
                if (e < best) best = e, at = rlx;
                if (e < (1 - 0.1 * rlx) * err) break;
            }
            for (size_t k = 0; k < ns; k++) d[k] += at * step[k];
            err = residual(d, cl, res, true);
            out.converged = err < 1e-4;
        }
        out.converged |= err < 5e-3;  // between two straight pieces of a table the residual may stop slightly above zero
        for (size_t i = 0; i < ns * per; i++) normal[i] += tilt[i] * d[i / per];
        circulation = I.circulation(normal);
    }
    double di = 0;
    for (size_t j = 0; j < ns; j++)
        for (size_t i = 0; i < ns; i++) di -= 0.5 * rho * circulation[i] * circulation[j] * I.trefftz[i + j * ns];

    const Vec strength = I.strengths(normal, circulation);
    Loads loads = cfg.surface ? skin_loads(st, I, strength, circulation, out) : lattice_loads(st, I, strength, circulation, out);
    out.wing_force.resize(pl.wings.size()), out.wing_moment.resize(pl.wings.size());
    Vec3 F = loads.body_force, M = loads.body_moment, viscous;
    double shocks = 0;
    for (size_t k = 0; k < ns; k++) {
        const Strip& S = strips[k];
        Vec3 f = loads.force[k], m = loads.moment[k];
        StripResult& r = out.strips[k];
        const double q = 0.5 * rho * speed[k] * speed[k], inviscid = a0[k] + cl[k] / slope[k], angle = inviscid - d[k];
        r.wing = S.wing, r.port = S.port, r.y = S.y, r.chord = S.chord, r.quarter = S.quarter, r.re = speed[k] * S.chord / cfg.air.nu;
        r.cl = cl[k] * cosine[k], r.alpha = angle / rad;
        if (cfg.surface) {
            r.downwash = (std::atan2(wash[k].dot(S.up), wash[k].dot(S.back)) - angle) / rad;
            // the same section in two dimensions: its moment about the quarter chord, and what the sum of its pressures lacks to
            // the lift of its circulation without drag. The strip has that error too, so it is taken off
            Vec3 sum;
            const double c = std::cos(inviscid), z = std::sin(inviscid);
            for (size_t i = 0; i < per; i++) {
                const auto& v = flat[k].speed[i];
                const Vec3 arm = flat[k].arm[i];
                const double stream = (c * arm.z - z * arm.x) / std::hypot(arm.x, arm.z), u = v[0] * c + v[1] * z + v[2] * flap[k] * rad;
                sum -= arm * pressure(1 - sq2(stream + stretch[k] * (u - stream)), st.speed / cfg.air.a * cosine[k]);
            }
            cm0[k] = -sum.y;
            const Vec3 error = (S.back * (-z * cl[k] - sum.x) + S.up * (c * cl[k] - sum.z)) * (q * S.chord * S.width * sq2(cosine[k]));
            f += error, m += (S.quarter - in.cog).cross(error), loads.force[k] = f;
        }
        if (cfg.viscous) {
            auto p = polar(k, angle);
            r.cd = p.cd, r.cm = p.cm, r.xtr_top = p.xtr_top, r.xtr_bot = p.xtr_bot, r.extrapolated = p.extrapolated;
            r.cl_max = (1 - S.mix) * sections[k][0].cl_max() + S.mix * sections[k][1].cl_max();
            // past the angle of maximum lift the section's lift falls
            r.stalled = angle > a0[k] && polar(k, angle + 0.009).cl < p.cl - 1e-4 && p.cl > 0.6 * r.cl_max;
            out.stalled |= r.stalled;
            const double A = S.chord * S.width;
            Vec3 dv = wash[k] * (0.5 * rho * speed[k] * A * p.cd);
            f += dv, m += (S.quarter - in.cog).cross(dv), viscous += dv;
            m += S.span * (q * A * S.chord * (p.cm - cm0[k]) * cosine[k]);
        } else {
            r.cm = cm0[k];
        }
        if (const double mach = st.speed / cfg.air.a, c = cosine[k]; cfg.technology > 0 && mach > 0.3) {
            // Korn's relation for the drag-divergence Mach number, extended to swept wings by Mason, and Lock's drag rise
            const double divergence = cfg.technology / c - S.thickness / (c * c) - std::abs(r.cl) / (10 * c * c * c), critical = divergence - std::cbrt(0.1 / 80);
            r.past_divergence = mach > divergence, out.past_divergence |= r.past_divergence;
            if (mach > critical) {
                r.cdw = 20 * std::pow(mach - critical, 4);
                const Vec3 dv = wash[k] * (0.5 * rho * speed[k] * S.chord * S.width * r.cdw);
                f += dv, m += (S.quarter - in.cog).cross(dv), viscous += dv, shocks += dv.dot(s);
            }
        }
        if (!S.flap.empty()) {
            double h = 0;  // over q c^2
            if (S.all_moving) h = r.cm;  // about the quarter chord
            else if (cfg.viscous) h = (1 - S.mix) * sections[k][0].hinge_moment(angle / rad, S.hinge) + S.mix * sections[k][1].hinge_moment(angle / rad, S.hinge);
            if (S.all_moving || cfg.viscous) r.hinge = h * q * S.chord * S.chord * S.width * cosine[k];
            else if (cfg.surface) {
                const Vec3 axis = S.quarter + S.back * ((S.hinge - 0.25) * S.chord);
                for (size_t i = k * per; i < (k + 1) * per; i++) r.hinge -= skin_flap[i] * q0 * panels[i].area * double(out.cp[i]) * (panels[i].centre - axis).cross(panels[i].normal).dot(S.span);
            } else
                for (size_t i = 0; i < nc; i++) {
                    const double x0 = std::max(grid[i], S.hinge), x1 = grid[i + 1];
                    if (x1 > x0) r.hinge -= q0 * double(out.dcp[k * nc + i]) * (x1 - x0) * (0.5 * (x0 + x1) - S.hinge) * S.chord * S.chord * S.width;
                }
            for (auto [c, g] : S.flap) {
                const std::string& name = names[size_t(c)];
                auto at = std::ranges::find_if(out.hinges, [&](auto& e) { return e.control == name && e.wing == S.wing && e.port == S.port; });
                if (at == out.hinges.end()) at = out.hinges.insert(at, {name, S.wing, S.port, 0});
                at->moment += r.hinge;
            }
        }
        if (cfg.surface && cfg.viscous) {  // the boundary layer changes the pressures; the forces have it already, from the polars
            const double local = sq2(speed[k] / st.speed * cosine[k]), deg = angle / rad + (S.all_moving ? flap[k] : 0);
            for (size_t i = 0; i < per; i++) {
                const size_t half = per / 2, j = i < half ? half - 1 - i : i - half;
                const double x = 0.25 * (2 - std::cos(pi * double(j) / double(half)) - std::cos(pi * double(j + 1) / double(half)));
                if (!panels[k * per + i].hidden)
                    out.cp[k * per + i] += float(local * ((1 - S.mix) * sections[k][0].layer(deg, i >= half, x) + S.mix * sections[k][1].layer(deg, i >= half, x)));
            }
        }
        r.force = f, r.moment = m - (S.quarter - in.cog).cross(f);
        r.y_in = std::min(S.a.y, S.b.y), r.y_out = std::max(S.a.y, S.b.y);
        out.wing_force[size_t(S.wing)] += f, out.wing_moment[size_t(S.wing)] += m;
        F += f, M += m;
    }

    if (std::ranges::any_of(wakes, [](auto& w) { return w.inside; })) {
        // The pressures on a body are rough beside the wing root. The wake knows the lift of the whole aircraft, so the bodies
        // are made to carry what the wings do not, where the wings enter them.
        Vec3 lift, point;
        double share = 0;
        for (const WakeStrip& w : wakes) {
            const Vec3 df = wash[w.strip].cross(w.b - w.a) * (0.5 * rho * (circulation[w.strip] + circulation[w.twin]));
            lift += df;
            if (w.inside) share += df.norm(), point += strips[w.strip].quarter * df.norm();
        }
        for (const Vec3& f : loads.force) lift -= f;
        lift = lift - loads.body_force;
        lift = lift - s * lift.dot(s);
        if (share > 0) F += lift, M += (point / share - in.cog).cross(lift);
    }

    // skin friction and separated cross-flow of the bodies; the lattice has the force of the latter in its loads already
    Vec3 friction = s * (q0 * cfg.extra_cda + loads.cross_drag);
    for (const BodyStation& B : stations) {
        if (cfg.surface) {
            const Vec3 omega{-st.p, st.q, -st.r}, v = s * st.speed - omega.cross(B.position - in.cog), df = cross_flow_force(B, {0, v.y, v.z});
            friction += s * df.dot(s), F += df, M += (B.position - in.cog).cross(df);
        }
        const Body& body = pl.bodies[size_t(B.body)];
        const double re = std::max(st.speed * body.length() / cfg.air.nu, 1e3), lam = 1.328 / std::sqrt(re);
        const double cf = re < 5e5 ? lam : std::max(lam, 0.455 / std::pow(std::log10(re), 2.58) - 1700 / re);
        double widest = 0;
        for (auto& fr : body.frames) widest = std::max(widest, std::sqrt(fr.half_width * fr.half_height));
        const double fine = std::max(body.length() / std::max(2 * widest, 1e-6), 1.0), form = 1 + 1.5 / std::pow(fine, 1.5) + 7 / (fine * fine * fine);
        const Vec3 df = s * (q0 * cf * form * B.wetted);
        friction += df, F += df, M += (B.position - in.cog).cross(df);
    }
    F += s * (q0 * cfg.extra_cda);

    // the far wake gives the induced drag more accurately than the pressures
    const Vec3 lift_dir{-std::sin(st.alpha * rad), 0, std::cos(st.alpha * rad)}, side = lift_dir.cross(s);
    double body_drag = friction.dot(s), wing_visc = viscous.dot(s);
    F += s * (di + body_drag + wing_visc - F.dot(s));
    const double qs = q0 * area;
    const double nz = F.z;
    out.x_cp = std::abs(nz) > 1e-9 * q0 * area ? in.cog.x - M.y / nz : 0;
    const Vec3 air = F;
    for (size_t i = 0; i < pl.propellers.size(); i++) {
        const Propeller& p = pl.propellers[i];
        const auto [T, Q] = propeller(i, st);
        const Vec3 ahead = p.forward();
        out.thrust += ahead * T, F += ahead * T;
        M += (p.position - in.cog).cross(ahead * T) + ahead * (p.clockwise ? -Q : Q);
        out.shaft_power += p.rpm > 0 && Q != 0 ? Q * p.rpm * st.throttle * 2 * pi / 60 : T * st.speed / std::max(p.efficiency, 0.1);
    }
    out.force = F, out.moment = M;
    out.lift = air.dot(lift_dir), out.drag = air.dot(s);
    out.cl = out.lift / qs, out.cdw = shocks / qs, out.cy = air.dot(side) / qs, out.cd = out.drag / qs;
    out.cdi = di / qs, out.cdv = wing_visc / qs, out.cdp = body_drag / qs;
    const Vec3 fwd = Vec3{-std::cos(st.alpha * rad), 0, -std::sin(st.alpha * rad)};
    out.cr = M.dot(fwd) / (qs * span), out.cm = M.y / (qs * mac), out.cn = -M.dot(lift_dir) / (qs * span);
    out.efficiency = di > 0 ? sq2(out.lift) / (pi * q0 * span * span * di) : 0;
    return out;
}

}  // namespace foiley
