// Flexible wings: every wing half is a beam along its elastic axis, clamped at its innermost section, that bends up and down
// and twists. Its curvature is integrated from section to section with finite rotations, so large bends keep their length.
#include "aero/study.hpp"

namespace foiley {

namespace {
struct Quaternion {
    double w = 1;
    Vec3 v;
    static Quaternion of(Vec3 turn) {
        const double a = turn.norm();
        return a > 0 ? Quaternion{std::cos(a / 2), turn * (std::sin(a / 2) / a)} : Quaternion{};
    }
    Quaternion operator*(const Quaternion& o) const { return {w * o.w - v.dot(o.v), o.v * w + v * o.w + v.cross(o.v)}; }
    Vec3 turned(Vec3 p) const {
        const Vec3 t = v.cross(p) * 2;
        return p + t * w + v.cross(t);
    }
    Vec3 turn() const {
        const double s = v.norm();
        return s > 0 ? v * (2 * std::atan2(s, w) / s) : Vec3{};
    }
};
}  // namespace

Bend bend(const Wing& wing, bool port, const std::vector<Load>& loads) {
    constexpr int cells = 48;
    Wing rigid = wing;
    rigid.bend[0] = rigid.bend[1] = {};
    const Bend& now = wing.bend[port];
    const double y0 = wing.sections.front().y, L = wing.sections.back().y - y0;
    std::vector<Vec3> axis0, axis, chord0;
    Bend out;
    for (int i = 0; i <= cells; i++) {
        const double y = y0 + L * i / cells;
        const Frame a = rigid.frame(y, port), b = wing.frame(y, port);
        out.y.push_back(y), axis0.push_back(a.le + a.chord * wing.elastic_axis), axis.push_back(b.le + b.chord * wing.elastic_axis), chord0.push_back(a.chord.unit());
    }
    auto turn_now = [&](double y) {
        if (now.y.empty()) return Vec3{};
        const double u = std::clamp((y - y0) / L * cells, 0.0, double(cells));
        const size_t k = std::min(size_t(u), size_t(cells - 1));
        return lerp(now.turn[k], now.turn[k + 1], u - double(k));
    };
    Quaternion q;
    Vec3 place = axis0[0];
    out.move.push_back({}), out.turn.push_back({});
    for (int i = 0; i < cells; i++) {
        const double ya = out.y[size_t(i)], yb = out.y[size_t(i) + 1], y = 0.5 * (ya + yb);
        const Vec3 at = lerp(axis[size_t(i)], axis[size_t(i) + 1], 0.5), step = axis0[size_t(i) + 1] - axis0[size_t(i)];
        // moment that everything further out exerts on the middle of this cell; a load that is spread over it counts in part
        Vec3 M;
        for (const Load& l : loads) {
            const double width = l.to - l.from, share = width > 0 ? std::clamp((l.to - y) / width, 0.0, 1.0) : l.to > y ? 1.0 : 0.0;
            if (share <= 0) continue;
            const Vec3 along = step.unit() * (0.5 * (1 - share) * width);  // middle of the part that lies further out
            M += ((l.at + along - at).cross(l.force) + l.moment) * share;
        }
        const Quaternion mean = Quaternion::of(turn_now(y));
        const Vec3 span = mean.turned(step.unit()), across = mean.turned(lerp(chord0[size_t(i)], chord0[size_t(i) + 1], 0.5)), chord = (across - span * across.dot(span)).unit();
        size_t k = 0;
        while (k + 2 < wing.sections.size() && y > wing.sections[k + 1].y) k++;
        const Section &a = wing.sections[k], &b = wing.sections[k + 1];
        const double u = std::clamp((y - a.y) / std::max(b.y - a.y, 1e-12), 0.0, 1.0), ei = a.ei + u * (b.ei - a.ei), gj = a.gj + u * (b.gj - a.gj);
        const Vec3 rate = span * (gj > 0 ? M.dot(span) / gj : 0) + chord * (ei > 0 ? M.dot(chord) / ei : 0);
        const Quaternion half = Quaternion::of(rate * (0.5 * step.norm()));
        place += (half * q).turned(step);
        q = Quaternion::of(rate * step.norm()) * q;
        out.move.push_back(place - axis0[size_t(i) + 1]), out.turn.push_back(q.turn());
    }
    return out;
}

std::vector<Load> wing_loads(const Plane& plane, size_t wing, bool port, const Point& p, double load_factor) {
    const Wing& w = plane.wings[wing];
    std::vector<Load> out;
    for (const StripResult& s : p.strips)
        if (size_t(s.wing) == wing && s.port == port) out.push_back({s.y_in, s.y_out, s.quarter, s.force, s.moment});
    // the wing's own weight relieves it
    const double a = p.state.alpha * rad, sides = w.two_sided ? 2 : 1;
    const Vec3 g = Vec3{std::sin(a), 0, -std::cos(a)} * (9.80665 * load_factor);
    const double y0 = w.sections.front().y, L = w.sections.back().y - y0;
    constexpr int parts = 20;
    double total = 0;
    std::vector<Load> mass;
    for (int i = 0; i < parts && w.mass > 0; i++) {
        const Frame f = w.frame(y0 + L * (i + 0.5) / parts, port);
        const double m = f.chord.dot(f.chord);
        total += m, mass.push_back({y0 + L * i / parts, y0 + L * (i + 1.0) / parts, f.le + f.chord * 0.42, g * m, {}});
    }
    for (Load& l : mass) l.force = l.force * (w.mass / sides / total), out.push_back(l);
    for (const PointMass& m : w.point_masses) {
        const bool here = !w.two_sided || (port ? m.position.y < 0 : m.position.y > 0);
        const double y = w.kind == WingKind::Fin || std::abs(w.rx) > 45 ? std::hypot(m.position.y, m.position.z) : std::abs(m.position.y);
        if (here) out.push_back({y, y, w.position + m.position, g * m.mass, {}});
    }
    return out;
}

std::optional<Aeroelastic> aeroelastic(const Plane& plane, const std::function<std::optional<Point>(const Plane&, const Point* last, bool hold)>& solve, double weight) {
    Aeroelastic r{plane, {}, 0, 0};
    for (Wing& w : r.plane.wings) w.bend[0] = w.bend[1] = {};
    std::vector<std::pair<size_t, bool>> halves;
    for (size_t w = 0; w < plane.wings.size(); w++)
        if (plane.wings[w].flexible())
            for (bool port : plane.wings[w].sides()) halves.emplace_back(w, port);
    const double span = plane.main_wing().span();
    auto pack = [&](const std::vector<Bend>& b) {
        Vec v;
        for (const Bend& q : b)
            for (size_t i = 0; i < q.y.size(); i++)
                for (int d = 0; d < 3; d++) v.push_back(q.move[i][d] / span), v.push_back(q.turn[i][d]);
        return v;
    };
    auto unpack = [&](const Vec& x, Plane& to) {
        size_t at = 0;
        for (auto [w, port] : halves) {
            Bend& b = to.wings[w].bend[port];
            for (size_t i = 0; i < b.y.size(); i++)
                for (int d = 0; d < 3; d++) b.move[i][d] = x[at++] * span, b.turn[i][d] = x[at++];
        }
    };
    auto bends = [&](const Plane& now, const Point& p, double n) {
        std::vector<Bend> next;
        for (auto [w, port] : halves) next.push_back(bend(now.wings[w], port, wing_loads(now, w, port, p, n)));
        return next;
    };
    std::vector<Vec> xs, gs;  // the last few shapes, and what each of them bends to
    std::optional<Point> last;
    for (int it = 0; it < 40; it++) {
        auto p = solve(r.plane, last ? &*last : nullptr, false);
        if (!p) return {};
        last = std::move(p);
        const double n = weight > 0 ? last->lift / weight : 1;
        const std::vector<Bend> next = bends(r.plane, *last, n);
        std::vector<Bend> have;
        for (size_t k = 0; k < halves.size(); k++) {
            Bend b = r.plane.wings[halves[k].first].bend[halves[k].second];
            if (b.y.empty()) b = next[k], std::ranges::fill(b.move, Vec3{}), std::ranges::fill(b.turn, Vec3{});
            have.push_back(std::move(b));
        }
        xs.push_back(pack(have)), gs.push_back(pack(next));
        double change = 0, largest = 0;
        for (size_t i = 0; i < xs.back().size(); i++) change = std::max(change, std::abs(gs.back()[i] - xs.back()[i])), largest = std::max(largest, std::abs(xs.back()[i]));
        r.iterations = it + 1;
        if (change < 2e-6) {
            // A shape in balance can still be one that runs away. Twist the wings a little, and see how much of that twist the
            // change of the loads brings back: all of it at the speed of divergence. The largest share comes out of repeating this.
            r.point = *last;
            Vec shape = gs.back(), mode(shape.size());
            for (size_t at = 0; auto [w, port] : halves)
                for (size_t i = 0; i < r.plane.wings[w].bend[port].y.size(); i++, at += 6) mode[at + 3] = double(i);  // turns about y that grow outwards
            double share = 0;
            for (int turn = 0; turn < 4; turn++) {
                double big = 0;
                for (double v : mode) big = std::max(big, std::abs(v));
                if (!(big > 1e-12)) break;
                for (double& v : mode) v *= 2e-3 / big;
                Vec moved[2];
                bool fine = true;
                for (int side = 0; side < 2 && fine; side++) {
                    Plane q = r.plane;
                    Vec x = shape;
                    for (size_t i = 0; i < x.size(); i++) x[i] += side ? mode[i] : -mode[i];
                    unpack(x, q);
                    auto o = solve(q, &r.point, true);
                    fine = o.has_value();
                    if (fine) moved[side] = pack(bends(q, *o, n));
                }
                if (!fine) break;
                double up = 0, down = 0;
                for (size_t i = 0; i < mode.size(); i++) {
                    const double back = 0.5 * (moved[1][i] - moved[0][i]);
                    up += back * mode[i], down += mode[i] * mode[i], mode[i] = back;
                }
                share = up / down;
            }
            if (share >= 1) return {};
            if (share > 0.01) r.divergence = last->state.speed / std::sqrt(share);
            return r;
        }
        if (!std::isfinite(change) || largest > 1.2) return {};  // the twist runs away: divergence
        // Anderson's method: the mix of the last shapes that would leave the least change
        if (xs.size() > 6) xs.erase(xs.begin()), gs.erase(gs.begin());
        const size_t m = xs.size() - 1, size = xs.back().size();
        Vec x = gs.back();
        if (m > 0) {
            auto rest = [&](size_t k, size_t i) { return gs[k][i] - xs[k][i]; };
            std::vector<Vec> A(m, Vec(m));
            Vec b(m);
            double trace = 0;
            for (size_t j = 0; j < m; j++) {
                for (size_t k = 0; k < m; k++)
                    for (size_t i = 0; i < size; i++) A[j][k] += (rest(m, i) - rest(j, i)) * (rest(m, i) - rest(k, i));
                for (size_t i = 0; i < size; i++) b[j] += (rest(m, i) - rest(j, i)) * rest(m, i);
                trace += A[j][j];
            }
            for (size_t j = 0; j < m; j++) A[j][j] += 1e-12 * trace;
            if (trace > 0) {
                solve_dense(A, b);
                for (size_t j = 0; j < m; j++)
                    for (size_t i = 0; i < size; i++) x[i] -= b[j] * (gs[m][i] - gs[j][i]);
            }
        }
        for (size_t k = 0; k < halves.size(); k++) r.plane.wings[halves[k].first].bend[halves[k].second] = next[k];
        unpack(x, r.plane);
    }
    return {};
}

}  // namespace foiley
