// Flight simulation: the rigid aircraft with six degrees of freedom and no small angles. The loads come from the aircraft solver
// at every step; the flow is taken as steady but for the delay of the downwash at the tail.
#include "aero/study.hpp"

namespace foiley {

Flight fly(const AeroModel& m, const State& trim, double mass, const std::vector<ControlInput>& inputs, double duration, double output_step, const Progress& prog) {
    const Stability linear = stability(m, trim, mass);
    if (linear.longitudinal.empty()) throw Error("the aircraft's inertia is missing");
    const auto names = m.plane().controls();
    for (auto& c : inputs)
        if (c.control != "throttle" && std::find(names.begin(), names.end(), c.control) == names.end()) throw Error("no control '" + c.control + "'");
    constexpr double g0 = 9.80665;
    const Inertia& in = m.inertia();
    // axes of the body: forward, starboard, down. x and z of the geometry point the other way, y the same
    const std::vector<Vec> I{{in.ixx, in.ixy, -in.ixz}, {in.ixy, in.iyy, in.iyz}, {-in.ixz, in.iyz, in.izz}};
    auto times = [&](Vec3 w) { return Vec3{I[0][0] * w.x + I[0][1] * w.y + I[0][2] * w.z, I[1][0] * w.x + I[1][1] * w.y + I[1][2] * w.z, I[2][0] * w.x + I[2][1] * w.y + I[2][2] * w.z}; };
    auto turn = [](Vec3 v) { return Vec3{-v.x, v.y, -v.z}; };

    struct Now {
        Vec3 v, w, at;                    // velocity and rates in body axes; place: north, east, down
        double q0 = 1, q1 = 0, q2 = 0, q3 = 0;  // from body to earth
        Now plus(const Now& d, double h) const {
            Now r{v + d.v * h, w + d.w * h, at + d.at * h, q0 + d.q0 * h, q1 + d.q1 * h, q2 + d.q2 * h, q3 + d.q3 * h};
            const double n = std::sqrt(r.q0 * r.q0 + r.q1 * r.q1 + r.q2 * r.q2 + r.q3 * r.q3);
            r.q0 /= n, r.q1 /= n, r.q2 /= n, r.q3 /= n;
            return r;
        }
        Vec3 earth(Vec3 p) const {
            const Vec3 u{q1, q2, q3}, t = u.cross(p) * 2;
            return p + t * q0 + u.cross(t);
        }
        Vec3 body(Vec3 p) const {
            const Vec3 u{-q1, -q2, -q3}, t = u.cross(p) * 2;
            return p + t * q0 + u.cross(t);
        }
    };
    auto state = [&](const Now& n, double t) {
        State s = trim;
        s.speed = n.v.norm(), s.alpha = std::atan2(n.v.z, n.v.x) / rad, s.beta = std::asin(std::clamp(n.v.y / s.speed, -1.0, 1.0)) / rad;
        s.p = n.w.x, s.q = n.w.y, s.r = n.w.z;
        for (auto& c : inputs)
            if (t >= c.start && (c.hold <= 0 || t < c.start + c.hold)) (c.control == "throttle" ? s.throttle : s.controls[c.control]) += c.amount;
        return s;
    };
    Now x;
    const Point start = m.solve(trim);
    {
        const double a = trim.alpha * rad, b = trim.beta * rad;
        x.v = Vec3{std::cos(a) * std::cos(b), std::sin(b), std::sin(a) * std::cos(b)} * trim.speed;
        x.w = {trim.p, trim.q, trim.r};
        const Vec3 f = turn(start.force);
        const double pitch = std::atan2(f.x, -f.z);  // the attitude at which gravity balances the forces along the body
        if (std::abs(pitch) > 1.4) throw Error("the start of the flight is not near steady flight: trim it first");
        x.q0 = std::cos(pitch / 2), x.q2 = std::sin(pitch / 2);
    }
    // the delay of the downwash: loads that follow dw/dt, about the trimmed state
    const double zw = linear.z_wdot, mw = linear.m_wdot;
    std::shared_ptr<const AeroModel::Influence> last;
    std::array<double, 3> seen{};
    Flight out;
    Point p;
    State s;
    auto rate = [&](const Now& n, double t) {
        s = state(n, t);
        // the wake's direction matters little: it follows in steps of a twentieth of a degree
        const std::array<double, 3> now{s.alpha, s.beta, 200 * std::log(s.speed)};
        if (!last || std::max({std::abs(now[0] - seen[0]), std::abs(now[1] - seen[1]), std::abs(now[2] - seen[2])}) > 0.05) last = m.influence(s, last.get(), 2e-3), seen = now;
        p = m.solve(s, last.get());
        const Vec3 F = turn(p.force), G = n.body({0, 0, mass * g0});
        Vec3 M = turn(p.moment);
        Now d;
        d.v = (F + G) / mass - n.w.cross(n.v);
        d.v.z = (F.z + G.z + mass * (n.w.y * n.v.x - n.w.x * n.v.y)) / (mass - zw);
        M.y += mw * d.v.z;
        std::vector<Vec> A = I;
        const Vec3 r = M - n.w.cross(times(n.w));
        Vec b{r.x, r.y, r.z};
        solve_dense(A, b);
        d.w = {b[0], b[1], b[2]}, d.at = n.earth(n.v);
        d.q0 = -0.5 * (n.q1 * n.w.x + n.q2 * n.w.y + n.q3 * n.w.z), d.q1 = 0.5 * (n.q0 * n.w.x + n.q2 * n.w.z - n.q3 * n.w.y);
        d.q2 = 0.5 * (n.q0 * n.w.y + n.q3 * n.w.x - n.q1 * n.w.z), d.q3 = 0.5 * (n.q0 * n.w.z + n.q1 * n.w.y - n.q2 * n.w.x);
        return d;
    };
    double fastest = 1;
    for (auto& k : linear.modes) fastest = std::max(fastest, std::abs(k.value));
    const int sub = std::max(1, int(std::ceil(output_step * fastest / 0.8))), steps = int(std::lround(duration / output_step));
    const double h = output_step / sub;
    for (int k = 0; k <= steps; k++) {
        prog.check();
        prog.set(double(k) / std::max(steps, 1));
        for (int j = 0; j < sub; j++) {
            const double t = (k * sub + j + 0.5) * h;  // the controls stay as they are during a step
            const Now a = rate(x, t);
            if (j == 0) {
                Flight::Moment q;
                const Vec3 fwd = x.earth({1, 0, 0}), wing = x.earth({0, 1, 0}), floor = x.earth({0, 0, 1});
                q.t = k * output_step, q.state = s, q.position = x.at;
                q.pitch = std::asin(std::clamp(-fwd.z, -1.0, 1.0)) / rad, q.bank = std::atan2(wing.z, floor.z) / rad, q.heading = std::atan2(fwd.y, fwd.x) / rad;
                q.load_factor = -turn(p.force).z / (mass * g0), q.stalled = p.stalled;
                out.path.push_back(q);
                if (k == steps) break;
                if (std::abs(s.alpha) > 60 || s.speed < 0.2 * trim.speed) {
                    out.note = fmt("stopped at %.2f s: the angle of attack is %.0f degrees at %.1f m/s, beyond what the method covers", q.t, s.alpha, s.speed);
                    return out;
                }
            }
            const Now b = rate(x.plus(a, h / 2), t), c = rate(x.plus(b, h / 2), t), d = rate(x.plus(c, h), t);
            auto mean = [&](auto Now::*k) { return (a.*k + b.*k * 2 + c.*k * 2 + d.*k) / 6; };
            x = x.plus({mean(&Now::v), mean(&Now::w), mean(&Now::at), mean(&Now::q0), mean(&Now::q1), mean(&Now::q2), mean(&Now::q3)}, h);
        }
    }
    return out;
}

}  // namespace foiley
