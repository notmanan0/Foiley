// Vortex lattice: rings on the camber surfaces and slender bodies.
#include "aero/influence.hpp"

namespace foiley {

namespace {
/// Points where velocities are wanted, with their mirror images.
struct Targets {
    Vec x, y, z, core, wing;
    size_t size() const { return x.size(); }
    void add(Vec3 p, double c, double w) { x.push_back(p.x), y.push_back(p.y), z.push_back(p.z), core.push_back(c), wing.push_back(w); }
};
constexpr size_t block = 48;

/// Adds the velocity of a straight vortex of strength `g` from a to b.
void vortex(Vec3 a, Vec3 b, double g, double wing, double core, const Targets& t, size_t lo, size_t n, double* __restrict u, double* __restrict v, double* __restrict w) {
    const Vec3 l = b - a;
    const double l2 = l.dot(l), k = g / (4 * pi);
    const double *X = &t.x[lo], *Y = &t.y[lo], *Z = &t.z[lo], *C = &t.core[lo], *W = &t.wing[lo];
    for (size_t i = 0; i < n; i++) {
        const double ax = X[i] - a.x, ay = Y[i] - a.y, az = Z[i] - a.z, bx = X[i] - b.x, by = Y[i] - b.y, bz = Z[i] - b.z;
        const double cx = ay * bz - az * by, cy = az * bx - ax * bz, cz = ax * by - ay * bx;
        const double ra = std::sqrt(ax * ax + ay * ay + az * az + 1e-300), rb = std::sqrt(bx * bx + by * by + bz * bz + 1e-300);
        const double along = (l.x * ax + l.y * ay + l.z * az) / ra - (l.x * bx + l.y * by + l.z * bz) / rb;
        // on the vortex's own line only rounding is left of the product: no velocity
        const double c2 = cx * cx + cy * cy + cz * cz, on = c2 > 1e-20 * ra * ra * rb * rb ? 1 : 0;
        const double f = on * k * along / (c2 + 1e-300 + (C[i] + (W[i] == wing ? 0 : core)) * l2);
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
        const double c2 = cx * cx + cy * cy + cz * cz, on = c2 > 1e-20 * r * r ? 1 : 0;
        const double f = on * k * along / (c2 + 1e-300 + C[i] + (W[i] == wing ? 0 : core));
        u[i] += f * cx, v[i] += f * cy, w[i] += f * cz;
    }
}


}  // namespace

/// Points where the lattice's velocities are wanted: control points, bound vortices, body stations.
struct AeroModel::Field {
    Targets real, image;
    std::vector<Vec3> normal;
    double stretch;
    bool ground;
    Vec3 up;
    Vec3 pg(Vec3 v) const { return {v.x * stretch, v.y, v.z}; }  // Prandtl-Glauert

    /// Velocity q at m targets of what element(targets, velocities) adds up, with its mirror image.
    template <class F>
    void evaluate(F element, size_t m, double (*q)[block]) const {
        for (int d = 0; d < 3; d++) std::fill_n(q[d], m, 0.0);
        element(real, q);
        if (ground) {
            double r[3][block] = {};
            element(image, r);
            for (size_t i = 0; i < m; i++) {
                double f = 2 * (up.x * r[0][i] + up.y * r[1][i] + up.z * r[2][i]);
                q[0][i] += r[0][i] - f * up.x, q[1][i] += r[1][i] - f * up.y, q[2][i] += r[2][i] - f * up.z;
            }
        }
        for (size_t i = 0; i < m; i++) q[0][i] *= stretch;
    }
};

AeroModel::Field AeroModel::field(double stretch, double alpha) const {
    Field f;
    f.stretch = stretch, f.ground = cfg.height > 0, f.up = {-std::sin(alpha * rad), 0, std::cos(alpha * rad)};
    auto add = [&](Vec3 p, double core, double wing) {
        const Vec3 q = f.pg(p), m = f.pg(p - f.up * (2 * (f.up.dot(p - in.cog) + cfg.height)));
        f.real.add(q, core, wing);
        if (f.ground) f.image.add(m, core, -2);
    };
    for (const Strip& k : strips)
        for (size_t i = 0; i < k.control.size(); i++) f.normal.push_back(f.pg((k.up - k.back * k.slope[i]).unit())), add(k.control[i], 0, k.wing);
    for (const Strip& k : strips)
        for (Vec3 p : k.mid) add(p, 0, k.wing);
    for (const BodyStation& b : stations) add(b.position, b.radius * b.radius + 1e-12, -1);
    return f;
}

/// The trailing vortices of all strips along the unit vector s: their part of the matrix and their velocities.
static void trailing_columns(size_t ns, size_t n, size_t rows, const Vec& body_normal, Vec& matrix, Vec (&velocity)[3], const std::function<void(size_t strip, size_t lo, size_t m, double (*q)[block])>& wash,
                             const std::vector<Vec3>& normal) {
    matrix.assign(n * ns, 0);
    for (auto& v : velocity) v.assign(rows * ns, 0);
    parallel_for(ns, [&](size_t k) {
        double q[3][block];
        for (size_t lo = 0; lo < n + rows; lo += block) {
            const size_t m = std::min(block, n + rows - lo);
            wash(k, lo, m, q);
            for (size_t i = 0; i < m; i++) {
                if (lo + i < n) matrix[lo + i + k * n] = q[0][i] * normal[lo + i].x + q[1][i] * normal[lo + i].y + q[2][i] * normal[lo + i].z;
                else
                    for (int d = 0; d < 3; d++) velocity[d][lo + i - n + k * rows] = q[d][i];
            }
        }
        // the bodies answer the cross-flow of the wake
        const size_t nb = rows - n;
        for (size_t b = 0; b < 2 * nb; b++) {
            const double c = velocity[b < nb ? 1 : 2][n + b % nb + k * rows];
            for (size_t i = 0; i < n; i++) matrix[i + k * n] += c * body_normal[i + b * n];
        }
    });
}

std::shared_ptr<const AeroModel::Base> AeroModel::lattice_base(double stretch, double alpha) const {
    auto out = std::make_shared<Base>();
    out->stretch = stretch, out->alpha = alpha;
    const size_t ns = strips.size(), nc = size_t(cfg.chordwise), n = ns * nc, nb = stations.size(), rows = n + nb, nt = n + rows;
    const Field F = field(stretch, alpha);
    Vec a(n * n);
    for (auto& w : out->velocity) w.assign(rows * n, 0);
    parallel_for((nt + block - 1) / block, [&](size_t chunk) {
        const size_t lo = chunk * block, m = std::min(block, nt - lo), split = std::clamp(n, lo, lo + m) - lo;
        double q[3][block];
        auto add = [&](size_t panel, double sign) {  // into the column of one ring
            double* c = &a[panel * n];
            for (size_t i = 0; i < split; i++) {
                const Vec3& nn = F.normal[lo + i];
                c[lo + i] += sign * (q[0][i] * nn.x + q[1][i] * nn.y + q[2][i] * nn.z);
            }
            for (int d = 0; d < 3; d++)
                for (size_t i = split; i < m; i++) out->velocity[d][lo + i - n + panel * rows] += float(sign * q[d][i]);
        };
        for (size_t k = 0; k < ns; k++) {
            const Strip& S = strips[k];
            const double core = sq2(0.3 * S.width);
            auto segment = [&](Vec3 u, Vec3 v) {
                F.evaluate([&](const Targets& t, double (*o)[block]) { vortex(F.pg(u), F.pg(v), 1, S.wing, core, t, lo, m, o[0], o[1], o[2]); }, m, q);
            };
            for (size_t i = 0; i < nc; i++) {
                segment(S.bound_a[i], S.bound_b[i]), add(k * nc + i, 1);
                if (i) add(k * nc + i - 1, -1);
            }
            // chordwise legs, shared by neighbouring strips
            auto legs = [&](const std::vector<Vec3>& e, long left, long right) {
                for (size_t i = 0; i < nc; i++) {
                    segment(e[i], e[i + 1]);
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
    if (nb) {  // the wings bend the cross-flow that the bodies meet, and the bodies answer with their doublets
        Vec cross(2 * nb * n);
        for (size_t j = 0; j < n; j++)
            for (size_t b = 0; b < 2 * nb; b++) cross[b + j * 2 * nb] = -out->velocity[b < nb ? 1 : 2][n + b % nb + j * rows];
        subtract_product(a.data(), body_normal.data(), cross.data(), n, n, 2 * nb, n, n, 2 * nb);
    }
    Influence x;
    x.wind = {1, 0, 0}, x.base = out;
    lattice_wake(x, alpha);
    out->wake = std::move(x.wake);
    Vec t(n * n);  // by rows
    parallel_for((n + 63) / 64, [&](size_t c) {
        for (size_t i = c * 64; i < std::min(n, (c + 1) * 64); i++) {
            for (size_t j = 0; j < n; j++) t[j + i * n] = a[i + j * n];
            for (size_t k = 0; k < ns; k++) t[k * nc + nc - 1 + i * n] += out->wake[i + k * n];
        }
    });
    a = {};
    // the strip on the other side of the plane of symmetry; one in that plane mirrors itself and turns the other way around
    const double tiny = 1e-9 * mac;
    auto same = [&](Vec3 p, Vec3 q) { return (p - Vec3{q.x, -q.y, q.z}).norm() < tiny; };
    Factor::Mirror mirror;
    for (size_t k = 0; k < ns; k++) {
        const Strip& S = strips[k];
        for (size_t q = 0; q < ns; q++) {
            const Strip& T = strips[q];
            const bool turned = same(S.bound_a[0], T.bound_a[0]) && same(S.bound_b[0], T.bound_b[0]) && same(S.bound_a[nc], T.bound_a[nc]) && same(S.bound_b[nc], T.bound_b[nc]);
            const bool plain = same(S.bound_a[0], T.bound_b[0]) && same(S.bound_b[0], T.bound_a[0]) && same(S.bound_a[nc], T.bound_b[nc]) && same(S.bound_b[nc], T.bound_a[nc]);
            const double sign = plain ? 1 : -1;
            bool match = (plain || turned) && same(S.control[0], T.control[0]);
            for (size_t i = 0; i < nc && match; i++) match = std::abs(S.slope[i] - sign * T.slope[i]) < 1e-9;
            if (!match) continue;
            for (size_t i = 0; i < nc; i++) mirror.partner.push_back(int(q * nc + i)), mirror.sign.push_back(sign);
            break;
        }
    }
    bool symmetric = mirror.partner.size() == n && std::ranges::all_of(stations, [&](auto& b) { return std::abs(b.position.y) < tiny; });
    for (size_t i = 0; i < n && symmetric; i++) symmetric = size_t(mirror.partner[size_t(mirror.partner[i])]) == i;
    std::vector<std::vector<std::pair<size_t, double>>> last;  // the ring at the trailing edge carries a strip's circulation
    for (size_t k = 0; k < ns; k++) last.push_back({{k * nc + nc - 1, 1}});
    out->matrix = Factor(std::move(t), n, symmetric ? mirror : Factor::Mirror{}, last);
    return out;
}

void AeroModel::lattice_wake(Influence& out, double alpha) const {
    const size_t ns = strips.size(), n = ns * size_t(cfg.chordwise);
    const Field F = field(out.base->stretch, alpha);
    const Vec3 s = F.pg(out.wind).unit();
    trailing_columns(ns, n, n + stations.size(), body_normal, out.wake, out.wake_velocity, [&](size_t k, size_t lo, size_t m, double (*q)[block]) {
        const Strip& S = strips[k];
        const bool touches = k > 0 && strips[k - 1].wing == S.wing && strips[k - 1].port == S.port;
        const double outer = sq2(0.3 * S.width), inner = touches ? sq2(0.3 * strips[k - 1].width) : outer;  // the same on both sides of an edge
        F.evaluate([&](const Targets& t, double (*o)[block]) {
            trailing(F.pg(S.bound_b.back()), s, 1, S.wing, S.port ? inner : outer, t, lo, m, o[0], o[1], o[2]);
            trailing(F.pg(S.bound_a.back()), s, -1, S.wing, S.port ? outer : inner, t, lo, m, o[0], o[1], o[2]);
        }, m, q);
    }, F.normal);
}

AeroModel::Loads AeroModel::lattice_loads(const State& st, const Influence& I, const Vec& b, const Vec& g, Point& out) const {
    const size_t ns = strips.size(), nc = size_t(cfg.chordwise), n = ns * nc, nb = stations.size(), rows = n + nb;
    const double rho = cfg.air.rho;
    // velocities at the bound vortices and along the bodies
    std::vector<Vec3> induced(rows);
    auto add = [&](const auto (&w)[3], const Vec& x) {
        for (size_t j = 0; j < x.size(); j++) {
            const auto *u = &w[0][j * rows], *v = &w[1][j * rows], *k = &w[2][j * rows];
            for (size_t i = 0; i < rows; i++) induced[i].x += u[i] * x[j], induced[i].y += v[i] * x[j], induced[i].z += k[i] * x[j];
        }
    };
    add(I.base->velocity, b), add(I.wake_velocity, g);
    for (size_t j = 0; j < 2 * nb; j++) {
        const double c = induced[n + j % nb][j < nb ? 1 : 2];
        for (size_t i = 0; i < n; i++) induced[i] += Vec3{body_velocity[0][i + j * n], body_velocity[1][i + j * n], body_velocity[2][i + j * n]} * c;
    }

    Loads r;
    r.force.resize(ns), r.moment.resize(ns), out.dcp.resize(n);
    parallel_for(ns, [&](size_t k) {
        const Strip& S = strips[k];
        Vec3 f, m;
        double w = 0;
        auto put = [&](Vec3 df, Vec3 at) { f += df, m += (at - in.cog).cross(df); };
        const double speed = std::max(onset(st, S.quarter).norm(), 1e-6), total = b[k * nc + nc - 1];
        for (size_t i = 0; i < nc; i++) {
            const double ring = b[k * nc + i], s = ring - (i ? b[k * nc + i - 1] : 0);
            const Vec3 u = induced[k * nc + i], v = onset(st, S.mid[i]);
            put((v + u).cross(S.bound_b[i] - S.bound_a[i]) * (rho * s), lerp(S.bound_a[i], S.bound_b[i], 0.5));
            put(v.cross(S.bound_b[i + 1] - S.bound_b[i]) * (rho * ring), lerp(S.bound_b[i], S.bound_b[i + 1], 0.5));
            put(v.cross(S.bound_a[i] - S.bound_a[i + 1]) * (rho * ring), lerp(S.bound_a[i], S.bound_a[i + 1], 0.5));
            w += u.dot(S.up) * s;
            out.dcp[k * nc + i] = float(2 * s * speed / (sq2(st.speed) * S.chord * (grid[i + 1] - grid[i])));
        }
        out.strips[k].downwash = total != 0 ? -w / total / speed / rad : 0;
        r.force[k] = f, r.moment[k] = m;
    }, 8);

    // bodies: slender-body lift in the flow bent by the wings, and separated cross-flow
    std::vector<Vec3> cross(nb);
    for (size_t i = 0; i < nb; i++) {
        const Vec3 omega{-st.p, st.q, -st.r}, v = wind(st) * st.speed - omega.cross(stations[i].position - in.cog) + induced[n + i];
        cross[i] = {0, v.y, v.z};
    }
    for (size_t i = 0; i < nb; i++) {
        const BodyStation& B = stations[i];
        auto flux = [&](size_t a, size_t c) { return (cross[a] * stations[a].area + cross[c] * stations[c].area) * 0.5; };
        const bool first = i == 0 || stations[i - 1].body != B.body, last = i + 1 == nb || stations[i + 1].body != B.body;
        const Vec3 f0 = first ? Vec3{} : flux(i - 1, i), f1 = last ? cross[i] * (pl.bodies[size_t(B.body)].frames.back().half_width > 0.02 * B.radius ? B.area : 0) : flux(i, i + 1);
        const Vec3 separated = cross_flow_force(B, cross[i]);
        const Vec3 f = (f1 - f0) * (rho * st.speed * wind(st).x) + separated;
        r.cross_drag += separated.dot(wind(st)), r.body_force += f, r.body_moment += (B.position - in.cog).cross(f);
    }
    return r;
}

}  // namespace foiley
