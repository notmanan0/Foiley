// Surface panel method: constant doublets and sources on the real surface of wings and bodies (Morino). The potential
// vanishes inside, so the doublet strength is the potential of the disturbance outside and its gradient the velocity.
#include "aero/influence.hpp"

namespace foiley {

// ---- panels --------------------------------------------------------------------------------------------------------

/// Upper and lower ordinates at x/c of a foil whose trailing edge is closed.
static std::pair<Vec, Vec> closed_surfaces(const Foil& f, const Vec& x) { return f.with_te_gap(0).surfaces(x); }

static bool inside(const Body& b, Vec3 p) {
    p = p - b.position;
    if (p.x <= b.frames.front().x || p.x >= b.frames.back().x) return false;
    const BodyFrame f = b.at(p.x);
    if (std::abs(p.y) >= f.half_width || std::abs(p.z - f.z) >= f.half_height) return false;
    return std::pow(std::abs(p.y) / f.half_width, b.exponent) + std::pow(std::abs(p.z - f.z) / f.half_height, b.exponent) < 1;
}

void AeroModel::add_skin() {
    const size_t half = size_t(2 * cfg.chordwise), m = around = 2 * half;
    const Vec xs = distribution(Spacing::Cosine, int(half));
    std::map<std::string, std::pair<Vec, Vec>> shapes;
    auto shape = [&](const std::string& n) -> const std::pair<Vec, Vec>& {
        auto i = shapes.find(n);
        return i != shapes.end() ? i->second : shapes.emplace(n, closed_surfaces(foil.at(n), xs)).first->second;
    };
    // a section at unit chord from the lower trailing edge around the nose to the upper trailing edge
    auto section = [&](const Strip& s, double mix, Vec& x, Vec& z) {
        const auto &a = shape(s.inner), &b = shape(s.outer);
        x.resize(m + 1), z.resize(m + 1);
        for (size_t i = 0; i <= m; i++) {
            const size_t k = i < half ? half - i : i - half;
            const Vec &u = i < half ? a.second : a.first, &v = i < half ? b.second : b.first;
            x[i] = xs[k], z[i] = u[k] + mix * (v[k] - u[k]);
        }
        z[half] = 0.5 * (z[half] + a.second[0] + mix * (b.second[0] - a.second[0]));
    };
    struct Outline {
        std::vector<Vec3> a, b;
        Vec x, z;  // the section halfway
        size_t strip;
        bool cut = false, meets = false;  // a body; the other half of the wing
        std::vector<char> sunk;           // points of the inner edge that were inside a body
        Vec3 root;  // middle of the inner section before the cut
    };
    std::vector<Outline> all;
    for (size_t k = 0; k < strips.size(); k++) {
        const Strip& S = strips[k];
        Outline o;
        o.strip = k;
        Vec x, z;
        for (bool second : {false, true}) {
            const Frame& f = second ? S.b : S.a;
            section(S, second ? S.mix_b : S.mix_a, x, z);
            for (size_t i = 0; i <= m; i++) (second ? o.b : o.a).push_back(f.le + f.chord * x[i] + f.up * (f.chord.norm() * z[i]));
        }
        section(S, S.mix, o.x, o.z), o.sunk.assign(m + 1, 0), all.push_back(std::move(o));
    }
    const std::vector<Outline> whole = all;
    const std::vector<Strip> before = strips;

    // a wing that starts inside a body is cut along the body's surface. The wake of one that goes through still starts
    // inside, so that the lift carries over; that of a fin starts at the surface, and the flow evens out around the body
    wakes.clear(), joints.clear();
    std::vector<Strip> kept;
    std::vector<Outline> outlines;
    for (size_t k = 0; k < all.size();) {
        size_t e = k;
        while (e < all.size() && strips[e].wing == strips[k].wing && strips[e].port == strips[k].port) e++;
        auto in_body = [&](Vec3 p) { return std::ranges::any_of(pl.bodies, [&](const Body& b) { return inside(b, p); }); };
        const std::vector<Vec3> root = strips[k].port ? all[k].b : all[k].a;
        std::vector<Vec3> middle;  // between the two halves of a wing
        for (size_t q = 0; q < all.size(); q++)
            if (strips[q].wing == strips[k].wing && strips[q].port != strips[k].port && (q == 0 || strips[q - 1].wing != strips[q].wing || strips[q - 1].port != strips[q].port))
                for (size_t i = 0; i <= m; i++) middle.push_back(lerp(root[i], (before[q].port ? whole[q].b : whole[q].a)[i], 0.5));
        double open = 0;
        for (size_t i = 0; i < middle.size(); i++) open = std::max(open, (middle[i] - root[i]).norm());
        const bool gap = open > 1e-6 * strips[k].chord;
        if (gap && !(in_body(lerp(root[0], root[half], 0.5)) && in_body(lerp(middle[0], middle[half], 0.5)))) middle.clear();
        for (size_t b = 0; b < pl.bodies.size(); b++)
            if (std::ranges::any_of(root, [&](Vec3 p) { return inside(pl.bodies[b], p); })) joints.push_back({strips[k].wing, int(b)});
        size_t first = k;
        while (first < e && std::ranges::all_of(all[first].a, in_body) && std::ranges::all_of(all[first].b, in_body)) first++;
        if (first == e) first = k;
        const size_t carrier = kept.size();  // what lies inside the body carries on the lift of the first strip outside
        auto through = [&](const std::vector<Vec3>& a, const std::vector<Vec3>& b, double centre, size_t strip) {
            if (middle.empty()) return;
            WakeStrip w{a[0], b[0], centre, strip, strip, true, {}};
            // along the upper side: the wing is open at the body, and there it must meet one inner potential only
            for (size_t j = half; j <= m; j++) w.chord.push_back({a[j], b[j]});
            wakes.push_back(std::move(w));
        };
        if (gap) strips[k].port ? through(root, middle, 0.5, carrier) : through(middle, root, 0.5, carrier);
        for (size_t q = k; q < first; q++) through(all[q].a, all[q].b, strips[q].centre, carrier);
        for (size_t q = first; q < e; q++) {
            Outline& o = all[q];
            o.meets = !middle.empty() && !gap;
            Strip& S = strips[q];
            auto &in = S.port ? o.b : o.a, &out = S.port ? o.a : o.b;
            const bool merged = o.cut;  // its inner edge is already that of the strip before, mostly on the body
            if (!merged) o.root = lerp(in[0], in[half], 0.5);
            const std::vector<Vec3> start = in;
            double left = 0;
            for (size_t i = 0; i <= m; i++) {
                double lo = 0, hi = 0;
                if (in_body(in[i])) {
                    hi = 1, o.cut = true, o.sunk[i] = 1;
                    for (int it = 0; it < 40 && !in_body(out[i]); it++) (in_body(lerp(in[i], out[i], 0.5 * (lo + hi))) ? lo : hi) = 0.5 * (lo + hi);
                    in[i] = lerp(in[i], out[i], hi);
                }
                left += (1 - hi) / double(m + 1);
            }
            double moved = 0;
            for (size_t i = 0; i <= m; i++) moved = std::max(moved, (in[i] - start[i]).norm());
            if (moved > 1e-6 * S.chord) S.port ? through(in, start, 0.5, kept.size()) : through(start, in, 0.5, kept.size());
            if (moved > 1e-6 * S.chord && left < 0.5 && q + 1 < e) {  // too narrow to stand alone: the next strip starts at the body instead
                (S.port ? all[q + 1].b : all[q + 1].a) = in;
                strips[q + 1].width += left * S.width, strips[q + 1].centre = 0.5;
                all[q + 1].cut = true, all[q + 1].root = o.root, all[q + 1].sunk = o.sunk;
                continue;
            }
            wakes.push_back({o.a[0], o.b[0], o.cut ? 0.5 : S.centre, kept.size(), kept.size(), false, {}});
            for (size_t j = half; j <= m; j++) wakes.back().chord.push_back({o.a[j], o.b[j]});
            S.width *= left, o.strip = kept.size();
            kept.push_back(S), outlines.push_back(std::move(o));
        }
        k = e;
    }
    strips = std::move(kept);
    for (WakeStrip& w : wakes)  // the same strip of the other half
        for (size_t q = 0; q < strips.size() && w.inside; q++)
            if (strips[q].wing == strips[w.strip].wing && strips[q].port != strips[w.strip].port && std::abs(strips[q].y - strips[w.strip].y) < 1e-6 * mac) w.twin = q;
    const size_t ns = strips.size();

    auto put = [&](Vec3 a, Vec3 b, Vec3 c, Vec3 d, int strip, int body) {
        SkinPanel p;
        p.corner = {a, b, c, d}, p.centre = (a + b + c + d) * 0.25;
        const Vec3 n = (c - a).cross(d - b) * 0.5;
        p.area = n.norm(), p.normal = n.unit(), p.strip = strip, p.body = body, p.hidden = p.area < 1e-10 * mac * mac;
        panels.push_back(p);
        Link l;
        l.along = ((b + c) - (a + d)).unit(), l.across = ((c + d) - (a + b)).unit();
        links.push_back(l);
        return int(panels.size()) - 1;
    };
    auto connect = [&](int p, int q, int side) {  // q follows p along (0) or across (2)
        const auto &c = panels[size_t(p)].corner, &d = panels[size_t(q)].corner;
        const Vec3 e = side ? (c[2] + c[3] + d[0] + d[1]) * 0.25 : (c[1] + c[2] + d[0] + d[3]) * 0.25;
        // control points sit to one side of the middle of their strip, which must not count along the chord
        auto from = [&](int k) { return side ? panels[size_t(k)].centre : (panels[size_t(k)].corner[0] + panels[size_t(k)].corner[1] + panels[size_t(k)].corner[2] + panels[size_t(k)].corner[3]) * 0.25; };
        const double h = (from(p) - e).norm() + (from(q) - e).norm();
        auto set = [&](int from, int to, size_t at) { links[size_t(from)].to[at] = to, links[size_t(from)].distance[at] = h; };
        set(p, q, size_t(side) + 1), set(q, p, size_t(side));
    };

    flat.resize(ns), skin_flap.resize(ns * m);
    for (size_t k = 0; k < ns; k++) {
        const Outline& o = outlines[k];
        for (size_t i = 0; i < m; i++) {
            const int p = put(o.a[i], o.a[i + 1], o.b[i + 1], o.b[i], int(k), -1);
            if (!o.cut) panels[size_t(p)].centre = lerp(lerp(o.a[i], o.a[i + 1], 0.5), lerp(o.b[i], o.b[i + 1], 0.5), strips[k].centre);
            if (i) connect(p - 1, p, 0);
            const size_t j = i < half ? half - 1 - i : i - half;
            if (!strips[k].flap.empty()) skin_flap[k * m + i] = strips[k].all_moving ? 1 : std::clamp((xs[j + 1] - strips[k].hinge) / (xs[j + 1] - xs[j]), 0.0, 1.0);
        }
    }
    parallel_for(ns, [&](size_t k) { flat[k] = flat_section(outlines[k].x, outlines[k].z, &skin_flap[k * m]); });
    // neighbours across the span, and flat caps on open ends
    auto cap = [&](size_t k, const std::vector<Vec3>& e, bool other, const std::vector<char>& open) {
        int last = -1;
        for (size_t i = 0; i < half; i++) {
            if (!open.empty() && open[i] && open[i + 1] && open[m - i] && open[m - i - 1]) {
                last = -1;
                continue;
            }
            const int p = other ? put(e[m - i], e[m - i - 1], e[i + 1], e[i], int(k), -1) : put(e[i], e[i + 1], e[m - i - 1], e[m - i], int(k), -1);
            if (last >= 0) connect(last, p, 0);
            last = p;
        }
    };
    auto join = [&](size_t a, size_t b) {
        for (size_t i = 0; i < m; i++) connect(int(a * m + i), int(b * m + i), 2);
    };
    for (size_t k = 0; k < ns; k++) {
        const Strip& S = strips[k];
        const bool last = k + 1 == ns || strips[k + 1].wing != S.wing || strips[k + 1].port != S.port;
        const bool first = k == 0 || strips[k - 1].wing != S.wing || strips[k - 1].port != S.port;
        if (!last) S.port ? join(k + 1, k) : join(k, k + 1);
        if (last) cap(k, S.port ? outlines[k].a : outlines[k].b, S.port, {});
        const auto& root = S.port ? outlines[k].b : outlines[k].a;
        if (outlines[k].cut && !outlines[k].meets) cap(k, root, !S.port, outlines[k].sunk);  // where the root is not in the body
        if (!first || outlines[k].cut) continue;
        // the two halves of a wing meet in the middle
        bool closed = false;
        for (size_t q = 0; q < ns; q++) {
            if (q == k || strips[q].wing != S.wing || strips[q].port == S.port) continue;
            const auto& other = strips[q].port ? outlines[q].b : outlines[q].a;
            double gap = 0;
            for (size_t i = 0; i <= m; i++) gap = std::max(gap, (root[i] - other[i]).norm());
            if (gap > 1e-3 * S.chord) continue;
            closed = true;
            if (S.port) join(k, q);
        }
        if (!closed) cap(k, root, !S.port, {});
    }

    // bodies: rings of panels, closer together at the wings
    constexpr int sectors = 24;
    for (size_t b = 0; b < pl.bodies.size(); b++) {
        const Body& B = pl.bodies[b];
        const double x0 = B.frames.front().x, L = B.length();
        if (!(L > 0)) continue;
        Vec x;
        for (double t : distribution(Spacing::Cosine, 28)) x.push_back(x0 + t * L);
        for (const Outline& o : outlines) {
            if (!o.cut) continue;
            const auto& e = strips[o.strip].port ? o.b : o.a;
            const double le = e[half].x - B.position.x, te = e[0].x - B.position.x;
            if (!inside(B, o.root)) continue;
            std::erase_if(x, [&](double v) { return v > le && v < te; });
            for (int i = 0; i <= 14; i++) x.push_back(le + (te - le) * i / 14);
        }
        std::sort(x.begin(), x.end());
        Vec y;
        for (double v : x)
            if (v >= x0 && v <= x0 + L && (y.empty() || v - y.back() > 0.004 * L)) y.push_back(v);
        y.back() = x0 + L;
        std::vector<std::vector<Vec3>> ring;
        auto point = [&](double at) {
            const BodyFrame f = B.at(at);
            ring.emplace_back(sectors + 1, B.position + Vec3{at, 0, f.z});
        };
        const double tiny = 1e-6 * L;
        if (B.at(y.front()).half_width > tiny) point(y.front());
        for (double v : y) {
            ring.emplace_back();
            for (int k = 0; k <= sectors; k++) ring.back().push_back(B.surface(v, 2 * pi * (k % sectors) / sectors));
        }
        if (B.at(y.back()).half_width > tiny) point(y.back());
        const int start = int(panels.size());
        for (size_t i = 0; i + 1 < ring.size(); i++)
            for (int k = 0; k < sectors; k++) {
                const size_t q = size_t(k);
                const int p = put(ring[i][q], ring[i + 1][q], ring[i + 1][q + 1], ring[i][q + 1], -1, int(b));
                if (i) connect(p - sectors, p, 0);
                if (k) connect(p - 1, p, 2);
                if (k == sectors - 1) connect(p, start + int(i) * sectors, 2);
            }
    }

    // panels inside another part carry nothing
    parallel_for(panels.size(), [&](size_t i) {
        SkinPanel& p = panels[i];
        const int wing = p.strip < 0 ? -1 : strips[size_t(p.strip)].wing;
        for (size_t b = 0; b < pl.bodies.size() && !p.hidden; b++) p.hidden = int(b) != p.body && (p.strip < 0 || !outlines[size_t(p.strip)].cut) && inside(pl.bodies[b], p.centre + p.normal * (1e-4 * mac));
        for (size_t k = 0; k < whole.size() && !p.hidden; k++) {
            const Strip& S = before[k];
            if (S.wing == wing) continue;
            const Vec3 r = p.centre - S.a.le, across = S.b.le - S.a.le;
            const double t = r.dot(S.span) / across.dot(S.span);
            if (!(t >= 0 && t <= 1)) continue;
            const Vec3 d = p.centre - lerp(S.a.le, S.b.le, t);
            const double c = lerp(S.a.chord, S.b.chord, t).norm(), u = d.dot(S.back) / c, h = d.dot(S.up) / c;
            if (u <= 0 || u >= 1) continue;
            const Vec lx(whole[k].x.begin() + long(half), whole[k].x.end()), hi(whole[k].z.begin() + long(half), whole[k].z.end());
            const Vec lo(whole[k].z.rend() - long(half) - 1, whole[k].z.rend());
            p.hidden = h < interp(lx, hi, u) && h > interp(lx, lo, u);
        }
    }, 16);
    for (Link& l : links)
        for (int& q : l.to)
            if (q >= 0 && panels[size_t(q)].hidden) q = -1;
}

// ---- a section in two dimensions -----------------------------------------------------------------------------------

/// Weights that give the slope of a function at a point: from its neighbours before and after, or from two on the same side.
static std::array<double, 3> slope_between(double h0, double h1) {  // of the points before, at and after
    const double k = h0 * h1 * (h0 + h1);
    return {-h1 * h1 / k, (h1 * h1 - h0 * h0) / k, h0 * h0 / k};
}
static std::array<double, 3> slope_beside(double h1, double h2) {  // of the point and the next two
    const double a = h1, b = h1 + h2, k = a * b * (b - a);
    return {-(b * b - a * a) / k, b * b / k, -a * a / k};
}

/// The slope at panel i along (side 0) or across (side 2) its strip; indices of -1 are not used.
/// Without `smooth` a one-sided slope takes one neighbour only.
AeroModel::Stencil AeroModel::stencil(const std::vector<Link>& links, size_t i, size_t side, bool smooth) {
    const Link& l = links[i];
    const int a = l.to[side], b = l.to[side + 1], self = int(i);
    if (a >= 0 && b >= 0) return {{a, self, b}, slope_between(l.distance[side], l.distance[side + 1])};
    if (a < 0 && b < 0) return {};
    const size_t way = side + (a < 0), near = size_t(a < 0 ? b : a);
    const double sign = a < 0 ? 1 : -1, h = l.distance[way];
    const int next = links[near].to[way];
    if (next < 0 || !smooth) return {{self, int(near), -1}, {-sign / h, sign / h, 0}};
    auto w = slope_beside(h, links[near].distance[way]);
    return {{self, int(near), next}, {sign * w[0], sign * w[1], sign * w[2]}};
}

AeroModel::FlatSection AeroModel::flat_section(const Vec& x, const Vec& z, const double* flap) const {
    const size_t m = x.size() - 1;
    struct Panel {
        double cx, cz, tx, tz, l;
    };
    std::vector<Panel> p;
    for (size_t i = 0; i < m; i++) {
        const double dx = x[i + 1] - x[i], dz = z[i + 1] - z[i], l = std::hypot(dx, dz);
        p.push_back({0.5 * (x[i] + x[i + 1]), 0.5 * (z[i] + z[i + 1]), dx / l, dz / l, l});
    }
    auto slope = [&](size_t i) -> std::pair<size_t, std::array<double, 3>> {  // the first of three panels, and their weights
        auto h = [&](size_t k) { return 0.5 * (p[k].l + p[k + 1].l); };
        if (i > 0 && i + 1 < m) return {i - 1, slope_between(h(i - 1), h(i))};
        if (i == 0) return {0, slope_beside(h(0), h(1))};
        auto w = slope_beside(h(m - 2), h(m - 3));
        return {m - 3, {-w[2], -w[1], -w[0]}};
    };
    Vec a(m * (m + 3));
    for (size_t i = 0; i < m; i++) {
        for (size_t j = 0; j < m; j++) {
            const Panel& q = p[j];
            const double rx = p[i].cx - x[j], rz = p[i].cz - z[j], s = rx * q.tx + rz * q.tz, h = i == j ? 0 : -rx * q.tz + rz * q.tx;
            const double r0 = s * s + h * h, r1 = sq2(q.l - s) + h * h, angle = i == j ? -pi : std::atan2(h * q.l, h * h + s * (s - q.l));
            a[i + j * m] += angle / (2 * pi);
            const auto [first, w] = slope(j);  // the doublets vary linearly over the panel
            for (size_t k = 0; k < 3; k++) a[i + (first + k) * m] += w[k] * ((s - 0.5 * q.l) * angle + (i == j ? 0 : 0.5 * h * std::log(r1 / r0))) / (2 * pi);
            const double source = (0.5 * (s * std::log(r0) + (q.l - s) * std::log(r1)) - q.l + (i == j ? 0 : h * angle)) / (2 * pi);
            // onset along x, along z, and the turning of the flap's normals; sources are -V.n with n = (-tz, tx)
            a[i + m * m] -= source * q.tz, a[i + (m + 1) * m] += source * q.tx, a[i + (m + 2) * m] += source * flap[j] * q.tx;
        }
        const double jump = std::atan2(p[i].cz - z[0], 1 - p[i].cx) / (2 * pi);
        a[i] -= jump, a[i + (m - 1) * m] += jump;
    }
    Lu lu(std::move(a), m);
    FlatSection f;
    double* lift[3] = {&f.lift0, &f.slope, &f.flap};
    f.speed.resize(m), f.arm.resize(m);
    for (size_t c = 0; c < 3; c++) {
        const double* mu = lu.extra(c);
        *lift[c] = 2 * (mu[m - 1] - mu[0]);
        for (size_t i = 0; i < m; i++) {
            const auto [first, w] = slope(i);
            const double d = w[0] * mu[first] + w[1] * mu[first + 1] + w[2] * mu[first + 2];
            f.speed[i][c] = d + (c == 0 ? p[i].tx : c == 1 ? p[i].tz : 0);
        }
    }
    // pressure force -cp n ds; the constant part of cp gives no moment, and cp's other part is -speed^2
    for (size_t i = 0; i < m; i++) f.arm[i] = {-p[i].tz * p[i].l, (p[i].cz * p[i].tz + (p[i].cx - 0.25) * p[i].tx) * p[i].l, p[i].tx * p[i].l};
    return f;
}

// ---- influence coefficients ----------------------------------------------------------------------------------------

/// Solid angle of the spherical triangle between three unit vectors, positive when they turn clockwise seen from the point.
static double solid_angle(Vec3 a, Vec3 b, Vec3 c) { return -2 * std::atan2(a.dot(b.cross(c)), 1 + a.dot(b) + b.dot(c) + c.dot(a)); }

/// Integrals over a panel seen from p: of doublets, n.r / r^3; of doublets that grow linearly from the centre, as a vector;
/// and of sources, 1 / r.
struct PanelIntegrals {
    double doublet, source;
    Vec3 linear;
};
static PanelIntegrals panel_integrals(const std::array<Vec3, 4>& c, Vec3 centre, Vec3 n, Vec3 p, bool self) {
    Vec3 e[4];
    double r[4];
    for (int k = 0; k < 4; k++) e[k] = c[size_t(k)] - p, r[k] = std::max(e[k].norm(), 1e-300), e[k] = e[k] / r[k];
    const double angle = self ? -2 * pi : solid_angle(e[0], e[1], e[2]) + solid_angle(e[0], e[2], e[3]), h = self ? 0 : (p - centre).dot(n);
    PanelIntegrals out{angle, -h * angle, (p - centre - n * (p - centre).dot(n)) * angle};
    for (int k = 0; k < 4; k++) {
        const int q = (k + 1) % 4;
        const Vec3 d = c[size_t(q)] - c[size_t(k)];
        const double l = d.norm();
        if (l < 1e-12 * (r[k] + r[q])) continue;
        const Vec3 m = (d / l).cross(n);
        const double L = std::log((r[k] + r[q] + l) / std::max(r[k] + r[q] - l, 1e-14 * l));
        out.source += (e[k] * r[k]).dot(m) * L, out.linear -= m * (h * L);
    }
    return out;
}

std::shared_ptr<const AeroModel::Base> AeroModel::skin_base(double stretch, double alpha) const {
    auto out = std::make_shared<Base>();
    out->stretch = stretch, out->alpha = alpha;
    const size_t n = panels.size(), ns = strips.size(), m = around;
    const Vec3 up{-std::sin(alpha * rad), 0, std::cos(alpha * rad)};
    auto pg = [&](Vec3 v) { return Vec3{v.x * stretch, v.y, v.z}; };
    struct Shape {
        std::array<Vec3, 4> c;
        Vec3 centre, normal;
        double scale;                          // of the sources
        std::array<Stencil, 2> slope;          // of the doublets along and across the strip
        Vec3 along, across;                    // and the vectors that turn the linear integral into theirs
    };
    std::vector<Shape> q(n);
    Vec cx(n), cy(n), cz(n), ax(n), ay(n), az(n), area(n), far(n);
    for (size_t j = 0; j < n; j++) {
        const SkinPanel& p = panels[j];
        for (size_t k = 0; k < 4; k++) q[j].c[k] = pg(p.corner[k]);
        const Vec3 u = q[j].c[2] - q[j].c[0], v = q[j].c[3] - q[j].c[1], N = u.cross(v) * 0.5;
        q[j].centre = pg(p.centre), q[j].normal = N.unit();
        q[j].scale = p.hidden ? 0 : 1 / (4 * pi * Vec3{p.normal.x / stretch, p.normal.y, p.normal.z}.norm());
        cx[j] = q[j].centre.x, cy[j] = q[j].centre.y, cz[j] = q[j].centre.z, ax[j] = N.x, ay[j] = N.y, az[j] = N.z, area[j] = N.norm();
        if (p.strip >= 0 && j < ns * m) {
            // on a body the potential jumps where a wake leaves the wing, so its doublets stay constant over a panel
            const Vec3 e = pg(links[j].along), f = pg(links[j].across);
            const double ee = e.dot(e), ef = e.dot(f), ff = f.dot(f), det = ee * ff - ef * ef;
            q[j].slope = {stencil(links, j, 0, true), stencil(links, j, 2, true)};
            q[j].along = (e * ff - f * ef) / (det * 4 * pi), q[j].across = (f * ee - e * ef) / (det * 4 * pi);
        }
        far[j] = 36 * std::max(u.dot(u), v.dot(v));
    }
    Influence x;
    x.wind = {1, 0, 0}, x.base = out;
    skin_wake(x, alpha);
    out->wake = std::move(x.wake);
    Vec a(n * n);  // by rows
    out->source.assign(n * n, 0);
    parallel_for(n, [&](size_t i) {
        double* row = &a[i * n];
        if (panels[i].hidden) return void(row[i] = 1);
        float* source = &out->source[i * n];
        Vec angle(n), pot(n), dist(n);
        for (int image = 0; image <= int(cfg.height > 0); image++) {
            const Vec3 c = panels[i].centre, p = pg(image ? c - up * (2 * (up.dot(c - in.cog) + cfg.height)) : c);
            for (size_t j = 0; j < n; j++) {  // seen from far away a panel is a point
                const double rx = p.x - cx[j], ry = p.y - cy[j], rz = p.z - cz[j], r2 = rx * rx + ry * ry + rz * rz + 1e-300, k = 1 / std::sqrt(r2);
                dist[j] = r2, pot[j] = area[j] * k, angle[j] = (rx * ax[j] + ry * ay[j] + rz * az[j]) * k * k * k;
            }
            for (size_t j = 0; j < n; j++)
                if (dist[j] < far[j] && !panels[j].hidden) {
                    const auto I = panel_integrals(q[j].c, q[j].centre, q[j].normal, p, !image && i == j);
                    angle[j] = I.doublet, pot[j] = I.source;
                    for (int side = 0; side < 2; side++) {
                        const Stencil& t = q[j].slope[size_t(side)];
                        const double f = I.linear.dot(side ? q[j].across : q[j].along);
                        for (size_t k = 0; k < 3; k++)
                            if (t.at[k] >= 0) row[t.at[k]] += f * t.weight[k];
                    }
                }
            for (size_t j = 0; j < n; j++) {
                if (panels[j].hidden) continue;
                row[j] += angle[j] / (4 * pi), source[j] += float(pot[j] * q[j].scale);
            }
        }
        for (size_t k = 0; k < ns; k++) row[k * m + m - 1] += out->wake[i + k * n], row[k * m] -= out->wake[i + k * n];
    }, 8);
    // panels that mirror each other
    const double tiny = 1e-8 * mac;
    std::vector<int> order(n);
    for (size_t i = 0; i < n; i++) order[i] = int(i);
    std::ranges::sort(order, {}, [&](int i) { return panels[size_t(i)].centre.x; });
    Factor::Mirror mirror{std::vector<int>(n, -1), Vec(n, 1.0)};
    bool symmetric = true;
    for (size_t i = 0; i < n && symmetric; i++) {
        const SkinPanel& p = panels[i];
        auto at = std::ranges::lower_bound(order, p.centre.x - tiny, {}, [&](int k) { return panels[size_t(k)].centre.x; });
        for (; at != order.end() && panels[size_t(*at)].centre.x < p.centre.x + tiny; ++at) {
            const SkinPanel& o = panels[size_t(*at)];
            const bool same = std::abs(p.centre.y + o.centre.y) + std::abs(p.centre.z - o.centre.z) + mac * (p.normal - Vec3{o.normal.x, -o.normal.y, o.normal.z}).norm() < 4 * tiny;
            if (same && p.hidden == o.hidden && (p.body < 0) == (o.body < 0) && (mirror.partner[size_t(*at)] < 0 || size_t(mirror.partner[size_t(*at)]) == i)) {
                mirror.partner[i] = *at;
                break;
            }
        }
        symmetric = mirror.partner[i] >= 0;
    }
    std::vector<std::vector<std::pair<size_t, double>>> edge;  // the jump of the potential at the trailing edge
    for (size_t k = 0; k < ns; k++) edge.push_back({{k * m + m - 1, 1}, {k * m, -1}});
    out->matrix = Factor(std::move(a), n, symmetric ? mirror : Factor::Mirror{}, edge);
    // circulation for a unit source at each panel
    const Vec& r = out->matrix.response();
    Vec sense(n * ns), z(n * ns);
    for (size_t j = 0; j < n; j++)
        for (size_t k = 0; k < ns; k++) z[j + k * n] = r[k + j * ns];
    subtract_product(sense.data(), out->source.data(), z.data(), n, ns, n, n, n, n);
    out->sense.resize(ns * n);
    for (size_t j = 0; j < n; j++)
        for (size_t k = 0; k < ns; k++) out->sense[k + j * ns] = -sense[j + k * n];
    return out;
}

/// Whether the line from p to q passes through the sheet that leaves the edge a-b along s.
static bool crosses(Vec3 p, Vec3 q, Vec3 a, Vec3 b, Vec3 s) {
    const Vec3 n = s.cross(b - a);
    const double u = (p - a).dot(n), v = (q - a).dot(n);
    if ((u > 0) == (v > 0)) return false;
    const Vec3 c = lerp(p, q, u / (u - v)) - a, side = n.cross(s);
    const double t = c.dot(side) / (b - a).dot(side);
    return t > 0 && t < 1 && (c - (b - a) * t).dot(s) > 0;
}

void AeroModel::skin_wake(Influence& out, double alpha) const {
    const size_t n = panels.size(), ns = strips.size();
    const double stretch = out.base->stretch;
    const Vec3 up{-std::sin(alpha * rad), 0, std::cos(alpha * rad)}, w = out.wind;
    auto pg = [&](Vec3 v) { return Vec3{v.x * stretch, v.y, v.z}; };
    const Vec3 s = pg(w).unit();

    const Vec inner = distribution(Spacing::Cosine, 2 * cfg.chordwise);  // stations of WakeStrip::chord

    // wings and bodies that a wake passes through. Inside a body the wing goes on as a sheet whose circulation grows evenly
    // along the chord
    out.sheets.clear();
    std::vector<std::vector<char>> sides;  // of each sheet
    // wings are open where they enter a body, so both share one inside
    auto part_of = [&](const SkinPanel& p) { return p.body >= 0 ? int(pl.wings.size()) + p.body : strips[size_t(p.strip)].wing; };
    std::vector<int> joined_parts(pl.wings.size() + pl.bodies.size());
    for (size_t g = 0; g < joined_parts.size(); g++) joined_parts[g] = int(g);
    for (auto [wing, body] : joints) {
        const int from = joined_parts[size_t(wing)], to = joined_parts[pl.wings.size() + size_t(body)];
        for (int& g : joined_parts)
            if (g == from) g = to;
    }
    for (size_t source = 0; source < pl.wings.size(); source++) {
        const bool carried = std::ranges::any_of(wakes, [&](const WakeStrip& k) { return k.inside && size_t(strips[k.strip].wing) == source; });
        const bool fin = !carried && std::ranges::any_of(joints, [&](auto& j) { return size_t(j[0]) == source; });
        std::vector<int> group = joined_parts;
        if (fin)  // its wake does not divide the inside of the body
            for (size_t g = 0; g < group.size(); g++) group[g] = g >= pl.wings.size() && joined_parts[g] == joined_parts[source] ? -1 : int(g);
        Influence::Sheet sheet;
        sheet.value.assign(n, {{{-1, 0}, {-1, 0}}}), sheet.above.assign(n, 0), sheet.shared.assign(n, 0);
        std::vector<char> found(n, 0);  // 1 below the sheet, 2 above it
        parallel_for(n, [&](size_t i) {
            const SkinPanel& p = panels[i];
            if (p.hidden || (p.body < 0 && size_t(strips[size_t(p.strip)].wing) == source)) return;
            // the strip of the sheet nearest to the panel: they do not lie in one plane, so there are gaps between them
            double miss = std::numeric_limits<double>::max(), t = 0, share = 1, height = 0;
            size_t k = wakes.size();
            for (size_t q = 0; q < wakes.size(); q++) {
                const WakeStrip& W = wakes[q];
                const Strip& S = strips[W.strip];
                if (size_t(S.wing) != source) continue;
                const Vec3 across = S.b.le - S.a.le;
                const Vec3 back = (lerp(W.a, W.b, 0.5) - lerp(W.chord[0][0], W.chord[0][1], 0.5)).unit();
                struct Edge { double at, off, down, height; };  // where the panel lies from the edge a-b, for a sheet along s
                auto from = [&](Vec3 a, Vec3 b, Vec3 s) {
                    const Vec3 side = (across - s * s.dot(across)).unit(), l = b - a, r = p.centre - a;
                    const double wide = l.dot(side), x = r.dot(side), y = std::clamp(x, 0.0, std::max(wide, 0.0)), at = wide > 1e-9 * mac ? y / wide : 0.5;
                    return Edge{at, std::abs(x - y), (r - l * at).dot(s), (r - l * at).dot(s.cross(side))};
                };
                auto take = [&](Edge e, double f) {
                    if (e.off < std::min(miss, 0.5 * across.norm())) miss = e.off, t = e.at, k = q, share = f, height = e.height;
                };
                if (from(W.a, W.b, back).down > 0) {
                    take(from(W.a, W.b, w), 1);
                    continue;
                }
                // the inside of a wing or fin that joins the body goes on from the body's
                if (p.body >= 0 ? !W.inside : !(carried && group[size_t(part_of(p))] == group[source])) continue;
                Edge e = from(W.chord[0][0], W.chord[0][1], back);
                for (size_t j = 0; j + 1 < W.chord.size(); j++) {
                    const Edge o = from(W.chord[j + 1][0], W.chord[j + 1][1], back);
                    if (e.down > 0 && o.down <= 0) {
                        const double f = e.down / (e.down - o.down);
                        take({e.at + f * (o.at - e.at), e.off + f * (o.off - e.off), 0, e.height + f * (o.height - e.height)}, inner[j] + f * (inner[j + 1] - inner[j]));
                    }
                    e = o;
                }
            }
            if (k == wakes.size()) return;
            const WakeStrip& W = wakes[k];
            const Strip& S = strips[W.strip];
            const Vec3 l = W.b - W.a;
            found[i] = height > 0 ? 2 : 1, sheet.above[i] = height > 0 ? float(share) : 0;
            // between the middles of two strips; at the tip the circulation ends
            const bool outward = (t > 0.5) != S.port;
            const size_t q = outward ? k + 1 : k - 1;
            const bool next = q < wakes.size() && strips[wakes[q].strip].wing == S.wing && strips[wakes[q].strip].port == S.port;
            const double here = l.norm(), there = next ? (wakes[q].b - wakes[q].a).norm() : 0;
            const double mix = next || outward ? std::abs(t - 0.5) * here / std::max(0.5 * (here + there), 1e-12) : 0;
            if (W.twin != W.strip) sheet.value[i] = {{{int(W.strip), 0.5}, {int(W.twin), 0.5}}}, sheet.shared[i] = 1;
            else sheet.value[i] = {{{int(W.strip), 1 - mix}, {next ? int(wakes[q].strip) : -1, mix}}};
        }, 64);
        bool any = false;
        for (size_t i = 0; i < n; i++)
            if (group[size_t(part_of(panels[i]))] < 0) sheet.value[i] = {{{-1, 0}, {-1, 0}}}, sheet.above[i] = 0, found[i] = 0;
        for (int g = 0; g < int(group.size()); g++) {
            auto belongs = [&](size_t i) { return group[size_t(part_of(panels[i]))] == g; };
            bool over = false, under = false, joined = false;
            for (size_t i = 0; i < n; i++)
                if (found[i] && belongs(i)) (sheet.above[i] > 0 ? over : under) = true;
            double level = 0;
            for (size_t b = 0; b < pl.bodies.size(); b++) {
                if (group[pl.wings.size() + b] != g) continue;
                const Body& B = pl.bodies[b];
                joined |= carried && group[source] == g;
                for (const WakeStrip& k : wakes) {
                    const double x = k.a.x - B.position.x;
                    if (size_t(strips[k.strip].wing) == source && x > B.frames.front().x && x < B.frames.back().x) level = B.position.z + B.at(x).z - k.a.z;
                }
            }
            const bool cut = joined || (over && under);
            any |= cut;
            for (size_t i = 0; i < n; i++) {
                if (!belongs(i)) continue;
                if (!cut) sheet.value[i] = {{{-1, 0}, {-1, 0}}}, sheet.above[i] = 0, found[i] = 0;
                // a body that reaches ahead of the sheet on its upper side: there the zero belongs above
                else if (!joined && level > 0 && found[i]) sheet.above[i] -= 1;
            }
        }
        if (any) out.sheets.push_back(std::move(sheet)), sides.push_back(std::move(found));
    }

    out.wake.assign(n * ns, 0), out.links = links;
    parallel_for(n, [&](size_t i) {
        if (panels[i].hidden) return;
        const Vec3 c = panels[i].centre;
        for (int image = 0; image <= int(cfg.height > 0); image++) {
            const Vec3 p = pg(image ? c - up * (2 * (up.dot(c - in.cog) + cfg.height)) : c);
            auto seen = [&](Vec3 e) { return (pg(e) - p).unit(); };
            for (const WakeStrip& k : wakes) {  // an endless sheet spans a triangle on the sphere: its far end is one direction
                double angle = solid_angle(seen(k.a), s, seen(k.b));
                for (size_t j = 0; k.inside && j + 1 < k.chord.size(); j++) {
                    const Vec3 a = seen(k.chord[j][0]), b = seen(k.chord[j + 1][0]), c = seen(k.chord[j + 1][1]), d = seen(k.chord[j][1]);
                    angle += 0.5 * (inner[j] + inner[j + 1]) * (solid_angle(a, b, c) + solid_angle(a, c, d));
                }
                for (size_t e : {k.strip, k.twin}) out.wake[i + e * n] += angle / (8 * pi);
            }
        }
        for (const auto& sheet : out.sheets)
            if (sheet.above[i] != 0)
                for (int e : {0, sheet.shared[i] ? 1 : 0}) out.wake[i + size_t(sheet.value[i][size_t(e)].first) * n] -= 0.5 * sheet.above[i];
        // the potential jumps where a wing or its wake meets a body, so neighbours on the other side say nothing about the velocity
        if (panels[i].body >= 0)
            for (int& to : out.links[i].to) {
                for (const auto& side : sides)
                    if (to >= 0 && side[i] && side[size_t(to)] && side[i] != side[size_t(to)]) to = -1;
                for (const WakeStrip& k : wakes)
                    if (to >= 0 && crosses(c, panels[size_t(to)].centre, k.a, k.b, w)) to = -1;
            }
    }, 16);
}

// ---- velocities and loads ------------------------------------------------------------------------------------------

AeroModel::Loads AeroModel::skin_loads(const State& st, const Influence& I, const Vec& potential, const Vec& circulation, Point& out) const {
    const size_t n = panels.size(), ns = strips.size();
    const double mach = st.speed / cfg.air.a, v2 = sq2(st.speed), q = 0.5 * cfg.air.rho * v2;
    out.cp.assign(n, 0);
    parallel_for(n, [&](size_t i) {
        const SkinPanel& p = panels[i];
        if (p.hidden) return;
        const Link& l = I.links[i];
        // the potential outside, continued across a wake that passes through this wing
        auto mu = [&](size_t q) {
            double f = potential[q];
            for (const auto& sheet : I.sheets)
                if (const double part = sheet.above[p.body < 0 ? i : q]; part != 0)
                    for (auto [k, share] : sheet.value[q])
                        if (k >= 0) f += part * share * circulation[size_t(k)];
            return f;
        };
        auto slope = [&](size_t side) -> std::optional<double> {
            const Stencil t = stencil(I.links, i, side, p.body < 0);
            double d = 0;
            for (size_t k = 0; k < 3; k++)
                if (t.at[k] >= 0) d += t.weight[k] * mu(size_t(t.at[k]));
            return t.at[0] < 0 ? std::nullopt : std::optional(d);
        };
        const auto along = slope(0), across = slope(2);
        Vec3 g;
        if (along && across) {
            const double c = l.along.dot(l.across), d = std::max(1 - c * c, 1e-3);
            g = l.along * ((*along - c * *across) / d) + l.across * ((*across - c * *along) / d);
        } else if (along) g = l.along * *along;
        else if (across) g = l.across * *across;
        const Vec3 v0 = onset(st, p.centre);
        Vec3 v = v0 + g;
        v = v - p.normal * v.dot(p.normal);
        double gain = (v0.dot(v0) - v.dot(v)) / v2;  // Bernoulli in the turning aircraft's frame
        if (p.body >= 0) gain = std::max(gain, -3.0);  // twice the speed is the most around a body; more is a gap finer than the panels
        out.cp[i] = float(pressure(gain, mach));
    }, 32);
    Loads r;
    r.force.resize(ns), r.moment.resize(ns);
    for (size_t i = 0; i < n; i++) {
        const SkinPanel& p = panels[i];
        const Vec3 f = p.normal * (-q * p.area * out.cp[i]), m = (p.centre - in.cog).cross(f);
        (p.strip >= 0 ? r.force[size_t(p.strip)] : r.body_force) += f, (p.strip >= 0 ? r.moment[size_t(p.strip)] : r.body_moment) += m;
    }
    return r;
}

}  // namespace foiley
