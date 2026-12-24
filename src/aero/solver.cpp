#include "aero/solver.hpp"

namespace foiley {

// ---- lattice -------------------------------------------------------------------------------------------------------

AeroModel::AeroModel(const Plane& plane, const FoilMap& foils, const AeroSettings& s, std::shared_ptr<SectionTables> t)
    : pl(plane), foil(foils), cfg(s), in(plane.inertia(foils)), tab(t ? std::move(t) : std::make_shared<SectionTables>()), names(plane.controls()) {
    pl.check(foils);
    const Wing& m = pl.main_wing();
    area = m.area(true), span = m.span(true), mac = m.mac();
    if (area <= 0) area = m.area(), span = m.span();
    const int nc = std::clamp(cfg.chordwise, 1, 40);
    cfg.chordwise = nc;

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
                S.wing = int(w), S.port = port, S.y = ym[k];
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
                const Vec &fa = slopes(S.inner), &fb = slopes(S.outer);
                for (int j = 0; j < nc; j++) S.slope.push_back(fa[j] + S.mix * (fb[j] - fa[j]));
                S.flap_part.assign(nc, 0);
                for (auto& f : W.flaps) {
                    if (S.y < f.from || S.y > f.to) continue;
                    if (!S.flap.empty() && (S.all_moving != (f.hinge <= 0) || (f.hinge > 0 && S.hinge != f.hinge)))
                        throw Error("wing '" + W.name + "': control surfaces with different hinges overlap");
                    int c = int(std::find(names.begin(), names.end(), f.control) - names.begin());
                    S.flap.emplace_back(c, port && f.differential ? -f.gain : f.gain);
                    S.all_moving = f.hinge <= 0;
                    if (!S.all_moving) S.hinge = f.hinge;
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

/// Air velocity at a point of the turning aircraft, with the flow about the bodies and the propeller slipstreams.
Vec3 AeroModel::onset(const State& s, Vec3 at) const {
    const Vec3 omega{-s.p, s.q, -s.r};
    auto stream = [&](Vec3 p) { return wind(s) * s.speed - omega.cross(p - in.cog); };
    Vec3 v = stream(at);
    for (size_t i = 0; i < stations.size(); i++) {
        const BodyStation& b = stations[i];
        const bool first = i == 0 || stations[i - 1].body != b.body, last = i + 1 == stations.size() || stations[i + 1].body != b.body;
        const double s0 = first ? 0 : 0.5 * (stations[i - 1].area + b.area), s1 = last ? 0 : 0.5 * (stations[i + 1].area + b.area);
        const Vec3 u = stream(b.position);
        v += body_wash(i, at, {0, u.y, u.z}, u.x * (s1 - s0));
    }
    // propellers: actuator discs with a contracting, rotating slipstream
    for (const Propeller& p : pl.propellers) {
        if (p.thrust == 0) continue;
        const double R = 0.5 * p.diameter, V = std::max(s.speed, 0.1), disc = V * V + 2 * p.thrust / (cfg.air.rho * pi * R * R);
        const double w = 0.5 * (std::sqrt(std::max(disc, 0.01 * V * V)) - V);
        const Vec3 r = at - p.position;
        const double grow = 1 + r.x / std::hypot(r.x, R), rs = R * std::sqrt((V + w) / (V + w * grow)), h = std::hypot(r.y, r.z);
        const double inside = 1 / (1 + std::pow(h / rs, 12));
        v.x += w * grow * inside;
        if (p.rpm > 0 && r.x > 0) {
            const double torque = p.thrust * (V + w) / std::max(p.efficiency, 0.1) / (p.rpm * 2 * pi / 60);
            const double spin = 2 * torque / (cfg.air.rho * (V + w) * pi * R * R * rs * rs) * inside;
            v += Vec3{p.clockwise ? -spin : spin, 0, 0}.cross({0, r.y, r.z});
        }
    }
    return v;
}

void AeroModel::prepare(const std::vector<State>& states, const Progress& prog) {
    if (!cfg.viscous || states.empty()) return;
    std::vector<SectionTables::Need> need;
    FlowConditions flow;
    flow.ncrit = cfg.ncrit, flow.xtr_top = cfg.xtr_top, flow.xtr_bot = cfg.xtr_bot;
    for (const State& s : states) {
        flow.mach = std::max(flow.mach, s.speed / cfg.air.a);
        for (const Strip& k : strips)
            for (auto* f : {&k.inner, &k.outer}) need.push_back({*f, k.hinge, onset(s, k.quarter).norm() * k.chord / cfg.air.nu, k.all_moving ? 0 : deflection(k, s)});
    }
    tab->prepare(foil, need, flow, prog);
}

// ---- influence coefficients ----------------------------------------------------------------------------------------

struct AeroModel::Influence {
    Lu lu;                      // normal velocity at the control points; extra columns: the response to turning each strip
    std::vector<float> w[3];    // velocity at the bound vortices and body stations, column-major
    size_t rows = 0;
    Vec trefftz;                // [i + j ns]: normal wash times width at strip i in the far wake of strip j
    Vec3 wind;
};

namespace {
/// Points where velocities are wanted, with their mirror images.
struct Targets {
    Vec x, y, z, core, wing;
    size_t size() const { return x.size(); }
    void add(Vec3 p, double c, double w) { x.push_back(p.x), y.push_back(p.y), z.push_back(p.z), core.push_back(c), wing.push_back(w); }
};
constexpr size_t block = 128;

/// Adds the velocity of a straight vortex of strength `g` from a to b.
void vortex(Vec3 a, Vec3 b, double g, double wing, double core, const Targets& t, size_t lo, size_t n, double* __restrict u, double* __restrict v, double* __restrict w) {
    const Vec3 l = b - a;
    const double l2 = l.dot(l), k = g / (4 * pi), tiny = 1e-14 * l2;
    const double *X = &t.x[lo], *Y = &t.y[lo], *Z = &t.z[lo], *C = &t.core[lo], *W = &t.wing[lo];
    for (size_t i = 0; i < n; i++) {
        const double ax = X[i] - a.x, ay = Y[i] - a.y, az = Z[i] - a.z, bx = X[i] - b.x, by = Y[i] - b.y, bz = Z[i] - b.z;
        const double cx = ay * bz - az * by, cy = az * bx - ax * bz, cz = ax * by - ay * bx;
        const double ra = std::sqrt(ax * ax + ay * ay + az * az + 1e-300), rb = std::sqrt(bx * bx + by * by + bz * bz + 1e-300);
        const double along = (l.x * ax + l.y * ay + l.z * az) / ra - (l.x * bx + l.y * by + l.z * bz) / rb;
        const double f = k * along / (cx * cx + cy * cy + cz * cz + (tiny + C[i] + (W[i] == wing ? 0 : core)) * l2);
        u[i] += f * cx, v[i] += f * cy, w[i] += f * cz;
    }
}
/// The same for a vortex that starts at a and runs downstream along the unit vector s for ever.
void trailing(Vec3 a, Vec3 s, double g, double wing, double core, const Targets& t, size_t lo, size_t n, double* __restrict u, double* __restrict v, double* __restrict w) {
    const double k = g / (4 * pi);
    const double *X = &t.x[lo], *Y = &t.y[lo], *Z = &t.z[lo], *C = &t.core[lo], *W = &t.wing[lo];
    for (size_t i = 0; i < n; i++) {
        const double rx = X[i] - a.x, ry = Y[i] - a.y, rz = Z[i] - a.z;
        const double cx = s.y * rz - s.z * ry, cy = s.z * rx - s.x * rz, cz = s.x * ry - s.y * rx;
        const double r = std::sqrt(rx * rx + ry * ry + rz * rz + 1e-300), along = 1 + (s.x * rx + s.y * ry + s.z * rz) / r;
        const double f = k * along / (cx * cx + cy * cy + cz * cz + C[i] + 1e-14 + (W[i] == wing ? 0 : core));
        u[i] += f * cx, v[i] += f * cy, w[i] += f * cz;
    }
}
}  // namespace

std::shared_ptr<const AeroModel::Influence> AeroModel::influence(const State& st) const {
    auto out = std::make_shared<Influence>();
    const size_t ns = strips.size(), nc = size_t(cfg.chordwise), n = ns * nc, nb = stations.size();
    const Vec3 s = out->wind = wind(st);
    const double mach = st.speed / cfg.air.a;
    if (mach > 0.95) throw Error("the solver covers subsonic flow only");
    const double stretch = 1 / std::sqrt(1 - mach * mach);  // Prandtl-Glauert, along the wind
    auto pg = [&](Vec3 v) { return v + s * (s.dot(v) * (stretch - 1)); };
    // the ground is a mirror parallel to the wind
    const bool ground = cfg.height > 0;
    const Vec3 up{-std::sin(st.alpha * rad), 0, std::cos(st.alpha * rad)};
    auto mirror = [&](Vec3 p) { return p - up * (2 * (up.dot(p - in.cog) + cfg.height)); };

    Targets real, image;
    std::vector<Vec3> normal(n);
    for (size_t k = 0; k < ns; k++)
        for (size_t i = 0; i < nc; i++) {
            normal[k * nc + i] = pg((strips[k].up - strips[k].back * strips[k].slope[i]).unit());
            real.add(strips[k].control[i], 0, strips[k].wing);
        }
    for (const Strip& k : strips)
        for (size_t i = 0; i < nc; i++) real.add(k.mid[i], 0, k.wing);
    for (const BodyStation& b : stations) real.add(b.position, b.radius * b.radius + 1e-12, -1);
    const size_t nt = real.size();
    for (size_t i = 0; i < nt; i++) {
        Vec3 p{real.x[i], real.y[i], real.z[i]}, q = pg(p);
        if (ground) {
            Vec3 m = pg(mirror(p));
            image.add(m, real.core[i], -2);
        }
        real.x[i] = q.x, real.y[i] = q.y, real.z[i] = q.z;
    }

    const size_t extra = cfg.viscous ? ns : 0;  // only the coupling to section polars turns strips
    Vec a(n * (n + extra));
    out->rows = n + nb;
    for (auto& w : out->w) w.assign(out->rows * n, 0);
    parallel_for((nt + block - 1) / block, [&](size_t chunk) {
        const size_t lo = chunk * block, m = std::min(block, nt - lo);
        alignas(32) double q[3][block], r[3][block];
        auto add = [&](size_t panel, double sign) {  // into the column of one ring
            const size_t split = std::clamp(n, lo, lo + m) - lo;
            double* c = &a[panel * n];
            for (size_t i = 0; i < split; i++) {
                const Vec3& nn = normal[lo + i];
                c[lo + i] += sign * (q[0][i] * nn.x + q[1][i] * nn.y + q[2][i] * nn.z);
            }
            for (int d = 0; d < 3; d++) {
                float* f = &out->w[d][panel * out->rows];
                for (size_t i = split; i < m; i++) f[lo + i - n] += float(sign * q[d][i]);
            }
        };
        auto evaluate = [&](auto element) {
            for (auto& x : q) std::fill_n(x, m, 0.0);
            element(real, q);
            if (ground) {
                for (auto& x : r) std::fill_n(x, m, 0.0);
                element(image, r);
                for (size_t i = 0; i < m; i++) {
                    double f = 2 * (up.x * r[0][i] + up.y * r[1][i] + up.z * r[2][i]);
                    q[0][i] += r[0][i] - f * up.x, q[1][i] += r[1][i] - f * up.y, q[2][i] += r[2][i] - f * up.z;
                }
            }
            if (stretch > 1)
                for (size_t i = 0; i < m; i++) {
                    double f = (s.x * q[0][i] + s.y * q[1][i] + s.z * q[2][i]) * (stretch - 1);
                    q[0][i] += f * s.x, q[1][i] += f * s.y, q[2][i] += f * s.z;
                }
        };
        for (size_t k = 0; k < ns; k++) {
            const Strip& S = strips[k];
            const double core = sq2(0.3 * S.width);
            for (size_t i = 0; i < nc; i++) {
                evaluate([&](const Targets& t, double (*o)[block]) { vortex(pg(S.bound_a[i]), pg(S.bound_b[i]), 1, S.wing, core, t, lo, m, o[0], o[1], o[2]); });
                add(k * nc + i, 1);
                if (i) add(k * nc + i - 1, -1);
            }
            // chordwise legs, shared by neighbouring strips
            auto legs = [&](const std::vector<Vec3>& e, long left, long right) {
                for (size_t i = 0; i < nc; i++) {
                    evaluate([&](const Targets& t, double (*o)[block]) {
                        vortex(pg(e[i]), pg(e[i + 1]), 1, S.wing, core, t, lo, m, o[0], o[1], o[2]);
                        if (i + 1 == nc) trailing(pg(e[nc]), s, 1, S.wing, core, t, lo, m, o[0], o[1], o[2]);
                    });
                    if (left >= 0) add(size_t(left) * nc + i, 1);
                    if (right >= 0) add(size_t(right) * nc + i, -1);
                }
            };
            auto touches = [&](size_t j) { return j < ns && strips[j].wing == S.wing && strips[j].port == S.port; };
            // starboard strips run outwards (a inside), port strips are stored outwards too but with a outside
            const long self = long(k);
            if (!S.port) {
                if (!(k > 0 && touches(k - 1))) legs(S.bound_a, -1, self);
                legs(S.bound_b, self, touches(k + 1) ? self + 1 : -1);
            } else {
                if (!(k > 0 && touches(k - 1))) legs(S.bound_b, self, -1);
                legs(S.bound_a, touches(k + 1) ? self + 1 : -1, self);
            }
        }
    });
    if (nb) {
        // the wings bend the cross-flow that the bodies meet, and the bodies answer with their doublets
        std::vector<float> wash[2][3];
        Vec normal_wash[2];
        for (int c = 0; c < 2; c++) {
            normal_wash[c].resize(n * nb);
            for (auto& w : wash[c]) w.resize(n * nb);
            const Vec3 unit = c ? Vec3{0, 0, 1} : Vec3{0, 1, 0};
            parallel_for(ns, [&](size_t k) {
                for (size_t i = k * nc; i < (k + 1) * nc; i++)
                    for (size_t b = 0; b < nb; b++) {
                        const Vec3 nn = (strips[k].up - strips[k].back * strips[k].slope[i % nc]).unit(), v = body_wash(b, strips[k].mid[i % nc], unit, 0);
                        normal_wash[c][i + b * n] = body_wash(b, strips[k].control[i % nc], unit, 0).dot(nn);
                        for (int d = 0; d < 3; d++) wash[c][d][i + b * n] = float(v[d]);
                    }
            });
        }
        parallel_for(n, [&](size_t j) {
            double* col = &a[j * n];
            for (size_t b = 0; b < nb; b++)
                for (int c = 0; c < 2; c++) {
                    const float f = out->w[c + 1][j * out->rows + n + b];
                    for (size_t i = 0; i < n; i++) col[i] += f * normal_wash[c][i + b * n];
                    for (int d = 0; d < 3; d++) {
                        float* w = &out->w[d][j * out->rows];
                        const float* q = &wash[c][d][b * n];
                        for (size_t i = 0; i < n; i++) w[i] += f * q[i];
                    }
                }
        }, 16);
    }
    for (size_t k = 0; k < extra; k++)
        for (size_t i = 0; i < nc; i++) a[(n + k) * n + k * nc + i] = -1;
    out->lu = Lu(std::move(a), n);

    // far wake: every trailing pair as two infinite lines
    out->trefftz.assign(ns * ns, 0);
    auto flat = [&](Vec3 p) { return p - s * s.dot(p); };
    parallel_for(ns, [&](size_t j) {
        const Strip& J = strips[j];
        const Vec3 A = flat(J.bound_a.back()), B = flat(J.bound_b.back());
        for (size_t i = 0; i < ns; i++) {
            const Strip& I = strips[i];
            const Vec3 l = flat(I.bound_b.back()) - flat(I.bound_a.back()), nl = s.cross(l), m = flat(lerp(I.bound_a.back(), I.bound_b.back(), I.centre));
            const double core = I.wing == J.wing ? 0 : sq2(0.3 * J.width);
            auto wash = [&](Vec3 p, Vec3 nn) {
                Vec3 ra = p - A, rb = p - B;
                return (s.cross(rb) / (rb.dot(rb) + core + 1e-14) - s.cross(ra) / (ra.dot(ra) + core + 1e-14)).dot(nn) / (2 * pi);
            };
            double w = wash(m, nl);
            if (ground) w += wash(flat(mirror(m)), nl - up * (2 * up.dot(nl)));
            out->trefftz[i + j * ns] = w;
        }
    });
    return out;
}

// ---- one flight condition ------------------------------------------------------------------------------------------

Point AeroModel::solve(const State& st, const Influence* shared) const {
    std::shared_ptr<const Influence> own;
    if (!shared) own = influence(st), shared = own.get();
    const Influence& I = *shared;
    const size_t ns = strips.size(), nc = size_t(cfg.chordwise), n = ns * nc, nb = stations.size();
    const Vec3 s = wind(st);
    const double rho = cfg.air.rho, q0 = 0.5 * rho * st.speed * st.speed;

    // onset flow, and the angle of zero lift of each strip as the lattice sees it
    std::vector<Vec3> mid(n), wash(ns);
    Vec b(n), speed(ns), turn(ns), a0(ns), cosine(ns), flap(ns), lift0(ns), cm0(ns);
    parallel_for(ns, [&](size_t k) {
        const Strip& S = strips[k];
        flap[k] = deflection(S, st);
        const Vec3 v = wash[k] = onset(st, S.quarter);
        speed[k] = std::max(v.norm(), 1e-6), cosine[k] = std::max((v / speed[k]).cross((S.bound_b[0] - S.bound_a[0]).unit()).norm(), 0.2);
        turn[k] = v.dot(S.back);
        for (size_t i = 0; i < nc; i++) {
            double sl = std::atan(S.slope[i]) - flap[k] * rad * S.flap_part[i];
            Vec3 nn = S.up * std::cos(sl) - S.back * std::sin(sl);
            b[k * nc + i] = -onset(st, S.control[i]).dot(nn);
            mid[k * nc + i] = onset(st, S.mid[i]);
            a0[k] += gcl[i] * std::sin(sl) / slope2d, cm0[k] -= gcm[i] * std::sin(sl);
        }
    }, 8);
    I.lu.solve(b.data());
    for (size_t k = 0; k < ns; k++) lift0[k] = 2 * b[k * nc + nc - 1] / (speed[k] * strips[k].chord * cosine[k]);

    Point out;
    out.state = st, out.strips.resize(ns);
    std::vector<std::array<SectionTables::View, 2>> sections(cfg.viscous ? ns : 0);
    for (size_t k = 0; k < sections.size(); k++) {
        const Strip& S = strips[k];
        const double re = speed[k] * S.chord / cfg.air.nu, f = S.all_moving ? 0 : flap[k];
        sections[k] = {tab->view({S.inner, S.hinge, re, f}), tab->view({S.outer, S.hinge, re, f})};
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
        // effective angle.  The lattice is linear in d, so Newton works on one unknown per strip.
        std::vector<double> C(ns * ns);
        for (size_t j = 0; j < ns; j++)
            for (size_t k = 0; k < ns; k++) C[k + j * ns] = 2 * I.lu.extra(j)[k * nc + nc - 1] * turn[j] / (speed[k] * strips[k].chord * cosine[k]);
        Vec slope(ns), res(ns), trial(ns), ctrial(ns);
        auto neighbour = [&](size_t k, int step) -> long {
            long j = long(k) + step;
            return j >= 0 && j < long(ns) && strips[size_t(j)].wing == strips[k].wing && strips[size_t(j)].port == strips[k].port ? j : -1;
        };
        // where lift falls with angle, neighbours are tied together over a third of a chord; without it the span breaks up
        // into arbitrary stalled cells
        auto stiffness = [&](size_t k) { return std::max(0.0, -slope[k]) * sq2(0.33 * strips[k].chord / strips[k].width); };
        auto residual = [&](const Vec& dd, Vec& c, Vec& r, bool slopes) {
            c = lift0;
            for (size_t j = 0; j < ns; j++)
                for (size_t k = 0; k < ns; k++) c[k] += C[k + j * ns] * dd[j];
            double e = 0;
            for (size_t k = 0; k < ns; k++) {
                double a = a0[k] + c[k] / slope2d - dd[k];
                if (slopes) slope[k] = (polar(k, a + 0.004).cl - polar(k, a - 0.004).cl) / 0.008;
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
                for (size_t k = 0; k < ns; k++) J[k + j * ns] = C[k + j * ns] * (1 - slope[k] / slope2d);
                J[j + j * ns] += slope[j];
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
        for (size_t j = 0; j < ns; j++)
            for (size_t i = 0; i < n; i++) b[i] += I.lu.extra(j)[i] * turn[j] * d[j];
    }

    // velocities at the bound vortices and along the bodies
    std::vector<Vec3> induced(I.rows);
    for (size_t j = 0; j < n; j++) {
        const float *u = &I.w[0][j * I.rows], *v = &I.w[1][j * I.rows], *w = &I.w[2][j * I.rows];
        for (size_t i = 0; i < I.rows; i++) induced[i].x += u[i] * b[j], induced[i].y += v[i] * b[j], induced[i].z += w[i] * b[j];
    }
    double di = 0;
    for (size_t j = 0; j < ns; j++)
        for (size_t i = 0; i < ns; i++) di -= 0.5 * rho * b[i * nc + nc - 1] * b[j * nc + nc - 1] * I.trefftz[i + j * ns];

    out.wing_force.resize(pl.wings.size()), out.wing_moment.resize(pl.wings.size()), out.dcp.resize(n);
    Vec3 F, M, viscous;
    for (size_t k = 0; k < ns; k++) {
        const Strip& S = strips[k];
        Vec3 f, m;
        double w = 0;
        auto put = [&](Vec3 df, Vec3 at) { f += df, m += (at - in.cog).cross(df); };
        for (size_t i = 0; i < nc; i++) {
            const double ring = b[k * nc + i], g = ring - (i ? b[k * nc + i - 1] : 0);
            const Vec3 u = induced[k * nc + i], v = mid[k * nc + i];
            put((v + u).cross(S.bound_b[i] - S.bound_a[i]) * (rho * g), lerp(S.bound_a[i], S.bound_b[i], 0.5));
            put(v.cross(S.bound_b[i + 1] - S.bound_b[i]) * (rho * ring), lerp(S.bound_b[i], S.bound_b[i + 1], 0.5));
            put(v.cross(S.bound_a[i] - S.bound_a[i + 1]) * (rho * ring), lerp(S.bound_a[i], S.bound_a[i + 1], 0.5));
            w += u.dot(S.up) * g;
            out.dcp[k * nc + i] = float(2 * g * speed[k] / (sq2(st.speed) * S.chord * (grid[i + 1] - grid[i])));
        }
        StripResult& r = out.strips[k];
        const double total = b[k * nc + nc - 1], q = 0.5 * rho * speed[k] * speed[k], angle = a0[k] + cl[k] / slope2d - d[k];
        r.wing = S.wing, r.port = S.port, r.y = S.y, r.chord = S.chord, r.quarter = S.quarter, r.re = speed[k] * S.chord / cfg.air.nu;
        r.cl = cl[k] * cosine[k], r.alpha = angle / rad, r.downwash = total != 0 ? -w / total / speed[k] / rad : 0;
        if (cfg.viscous) {
            auto p = polar(k, angle);
            r.cd = p.cd, r.cm = p.cm, r.xtr_top = p.xtr_top, r.xtr_bot = p.xtr_bot, r.extrapolated = p.extrapolated;
            r.cl_max = (1 - S.mix) * sections[k][0].cl_max() + S.mix * sections[k][1].cl_max();
            // past the angle of maximum lift the section's lift falls
            r.stalled = angle > a0[k] && polar(k, angle + 0.009).cl < p.cl - 1e-4 && p.cl > 0.6 * r.cl_max;
            out.stalled |= r.stalled;
            const double A = S.chord * S.width;
            Vec3 dv = wash[k] * (0.5 * rho * speed[k] * A * p.cd);
            put(dv, S.quarter), viscous += dv;
            m += S.span * (q * A * S.chord * (p.cm - cm0[k]) * cosine[k]);
        } else {
            r.cm = cm0[k];
        }
        r.force = f;
        out.wing_force[size_t(S.wing)] += f, out.wing_moment[size_t(S.wing)] += m;
        F += f, M += m;
    }

    // bodies: slender-body lift in the flow bent by the wings, separated cross-flow, skin friction
    Vec3 friction = s * (q0 * cfg.extra_cda);
    std::vector<Vec3> cross(nb);
    for (size_t i = 0; i < nb; i++) {
        const Vec3 omega{-st.p, st.q, -st.r}, v = s * st.speed - omega.cross(stations[i].position - in.cog) + induced[n + i];
        cross[i] = {0, v.y, v.z};
    }
    for (size_t i = 0; i < nb; i++) {
        const BodyStation& B = stations[i];
        const Body& body = pl.bodies[size_t(B.body)];
        auto flux = [&](size_t a, size_t c) { return (cross[a] * stations[a].area + cross[c] * stations[c].area) * 0.5; };
        const bool first = i == 0 || stations[i - 1].body != B.body, last = i + 1 == nb || stations[i + 1].body != B.body;
        const Vec3 f0 = first ? Vec3{} : flux(i - 1, i), f1 = last ? cross[i] * (body.frames.back().half_width > 0.02 * B.radius ? B.area : 0) : flux(i, i + 1);
        Vec3 f = (f1 - f0) * (rho * st.speed * wind(st).x) + cross[i] * (cross[i].norm() * 0.5 * rho * 0.7 * 1.2 * 2 * B.radius * B.length);
        F += f, M += (B.position - in.cog).cross(f);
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
    out.force = F, out.moment = M;
    out.lift = F.dot(lift_dir), out.drag = F.dot(s);
    out.cl = out.lift / qs, out.cy = F.dot(side) / qs, out.cd = out.drag / qs;
    out.cdi = di / qs, out.cdv = wing_visc / qs, out.cdp = body_drag / qs;
    const Vec3 fwd = Vec3{-std::cos(st.alpha * rad), 0, -std::sin(st.alpha * rad)};
    out.cr = M.dot(fwd) / (qs * span), out.cm = M.y / (qs * mac), out.cn = -M.dot(lift_dir) / (qs * span);
    const double nz = F.z;
    out.x_cp = std::abs(nz) > 1e-9 * qs ? in.cog.x - M.y / nz : 0;
    out.efficiency = di > 0 ? sq2(out.lift) / (pi * q0 * span * span * di) : 0;
    return out;
}

}  // namespace foiley
