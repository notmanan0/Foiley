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

Vec wing_crossings(const Plane& plane, size_t wing, bool port) {
    Vec out;
    const Wing& W = plane.wings[wing];
    const double y0 = W.sections.front().y, L = W.sections.back().y - y0;
    constexpr int steps = 200;
    for (size_t o = 0; o < plane.wings.size(); o++) {
        const Wing& O = plane.wings[o];
        if (o == wing) continue;
        for (bool other : O.sides())
            for (size_t s = 0; s + 1 < O.sections.size(); s++) {
                const Frame a = O.frame(O.sections[s].y, other), b = O.frame(O.sections[s + 1].y, other);
                const Vec3 across = b.le + b.chord * 0.5 - (a.le + a.chord * 0.5), n = (a.chord + b.chord).cross(across).unit();
                // where the middle of the chord lies: along the other wing's span and chord, and above it
                auto at = [&](double y) {
                    const Frame f = W.frame(y, port);
                    const Vec3 p = f.le + f.chord * 0.5, side = n.cross(a.chord + b.chord).unit();
                    const double t = (p - a.le).dot(side) / (b.le - a.le).dot(side);
                    const Vec3 c = lerp(a.chord, b.chord, t), r = p - lerp(a.le, b.le, t);
                    return std::array<double, 4>{t, r.dot(c) / c.dot(c), r.dot(n), std::abs(f.up.dot(n))};
                };
                const double loose = 0.1 * W.frame(y0, port).chord.norm() / across.norm();
                auto last = at(y0);
                for (int i = 1; i <= steps; i++) {
                    const double y = y0 + L * i / steps;
                    const auto now = at(y);
                    const double f = last[2] / (last[2] - now[2]), t = last[0] + f * (now[0] - last[0]), u = last[1] + f * (now[1] - last[1]);
                    if ((last[2] > 0) != (now[2] > 0) && t > -loose && t < 1 + loose && u > -0.5 && u < 1.5 && now[3] < 0.94) out.push_back(y - L / steps * (1 - f));
                    last = now;
                }
            }
    }
    std::ranges::sort(out);
    out.erase(std::unique(out.begin(), out.end(), [&](double a, double b) { return b - a < 1e-3 * L; }), out.end());
    std::erase_if(out, [&](double y) { return y < y0 + 1e-3 * L || y > y0 + L * (1 - 1e-3); });
    return out;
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
        bool cut = false, trimmed = false;  // by a body; by another wing
        std::vector<char> sunk_a, sunk_b;   // points of the edges that were inside one of them
        Vec3 root;                          // middle of the inner section before the cut
        std::vector<Vec3>& edge(bool second) { return second ? b : a; }
        std::vector<char>& sunk(bool second) { return second ? sunk_b : sunk_a; }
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
        section(S, S.mix, o.x, o.z), o.sunk_a.assign(m + 1, 0), o.sunk_b.assign(m + 1, 0), all.push_back(std::move(o));
    }
    // Strips that mirror each other in y = 0 are cut alike, whatever rounding makes of points right on a surface: what
    // happens to the first of a pair is repeated on the second
    struct Pair {
        size_t from, to;
        bool turned;  // the upper side of the one mirrors the lower side of the other
        bool swapped;  // edge a mirrors edge b
    };
    std::vector<Pair> pairs;
    auto mirrored = [](Vec3 p) { return Vec3{p.x, -p.y, p.z}; };
    for (size_t k = 0; k < all.size(); k++)
        for (size_t q = 0; q < all.size(); q++) {
            if (q == k || strips[k].quarter.y <= 1e-6 * mac || (mirrored(strips[k].quarter) - strips[q].quarter).norm() > 1e-6 * mac) continue;
            for (int way = 0; way < 4; way++) {
                const Pair t{k, q, way % 2 == 1, way < 2};
                double off = 0;
                for (size_t i = 0; i <= m; i++)
                    for (bool second : {false, true}) off = std::max(off, (mirrored(all[k].edge(second)[i]) - all[q].edge(second != t.swapped)[t.turned ? m - i : i]).norm());
                if (off < 1e-6 * mac) {
                    pairs.push_back(t);
                    break;
                }
            }
        }
    auto repeat = [&](const Outline& from, const Strip& S, Outline& to, Strip& T, const Pair& t) {
        Outline f = from;
        for (bool second : {false, true})
            for (size_t i = 0; i <= m; i++) {
                const size_t j = t.turned ? m - i : i;
                to.edge(second != t.swapped)[j] = mirrored(f.edge(second)[i]), to.sunk(second != t.swapped)[j] = f.sunk(second)[i];
            }
        to.trimmed = f.trimmed, T.width = S.width, T.centre = t.swapped ? 1 - S.centre : S.centre;
        (t.swapped ? T.b : T.a).le = mirrored(S.a.le), (t.swapped ? T.a : T.b).le = mirrored(S.b.le);
    };
    std::vector<Outline> uncut = all;  // with small gaps closed, see below
    std::vector<Strip> uncut_strips = strips;
    auto in_body = [&](Vec3 p) { return std::ranges::any_of(pl.bodies, [&](const Body& b) { return inside(b, p); }); };
    // the wing that holds a point, but for one wing, and for those along `up` if it is given; -1: none
    auto in_wing = [&](Vec3 p, int but, const Vec3* up) {
        for (size_t k = 0; k < uncut.size(); k++) {
            const Strip& S = uncut_strips[k];
            if (S.wing == but || (up && std::abs(S.up.dot(*up)) > 0.94)) continue;
            const Vec3 r = p - S.a.le, across = S.b.le - S.a.le;
            const double t = r.dot(S.span) / across.dot(S.span);
            if (!(t >= 0 && t <= 1)) continue;
            const Vec3 d = p - lerp(S.a.le, S.b.le, t);
            const double c = lerp(S.a.chord, S.b.chord, t).norm(), u = d.dot(S.back) / c, h = d.dot(S.up) / c;
            // the edges have no thickness, yet what meets them must end there
            if (u <= -0.01 || u >= 1.01) continue;
            const Outline& o = uncut[k];
            const Vec lx(o.x.begin() + long(half), o.x.end()), hi(o.z.begin() + long(half), o.z.end()), lo(o.z.rend() - long(half) - 1, o.z.rend());
            const double top = interp(lx, hi, u), low = interp(lx, lo, u), middle = 0.5 * (top + low), room = std::max(0.5 * (top - low), 0.002);
            if (std::abs(h - middle) < room) return S.wing;
        }
        return -1;
    };
    // whether both halves of a wing meet in the middle
    auto run_end = [](const std::vector<Strip>& s, size_t k) {
        size_t e = k;
        while (e < s.size() && s[e].wing == s[k].wing && s[e].port == s[k].port) e++;
        return e;
    };
    std::vector<char> closed(pl.wings.size(), 0);
    for (size_t k = 0; k < all.size(); k = run_end(strips, k))
        for (size_t q = 0; q < k; q = run_end(strips, q)) {
            if (strips[q].wing != strips[k].wing) continue;
            const auto &u = strips[k].port ? all[k].b : all[k].a, &v = strips[q].port ? all[q].b : all[q].a;
            double gap = 0;
            for (size_t i = 0; i <= m; i++) gap = std::max(gap, (u[i] - v[i]).norm());
            closed[size_t(strips[k].wing)] = gap <= 1e-3 * strips[k].chord;
        }

    // a small gap at either end of a wing is closed: that end goes on until it is in the body or the other wing, to be cut there
    parallel_for(all.size(), [&](size_t k) {
        if (k && strips[k - 1].wing == strips[k].wing && strips[k - 1].port == strips[k].port) return;
        const size_t e = run_end(strips, k);
        const bool port = strips[k].port;
        for (bool tip : {false, true}) {
            if (!tip && closed[size_t(strips[k].wing)]) continue;
            Strip& S = strips[tip ? e - 1 : k];
            Outline& o = all[tip ? e - 1 : k];
            std::vector<Vec3>& edge = o.edge(tip != port);
            const std::vector<Vec3>& from = o.edge(tip == port);
            const Vec3 way = (lerp(edge[0], edge[half], 0.5) - lerp(from[0], from[half], 0.5)).unit() * S.chord;
            // how far each point is from being inside, in chords; -1: too far, or beyond the edges of the other wing
            Vec far(m + 1, -1);
            double least = 1;
            for (size_t i = 0; i <= m; i++) {
                auto in = [&](double d) { return in_wing(edge[i] + way * d, S.wing, &S.up) >= 0 || in_body(edge[i] + way * d); };
                constexpr double step = 0.001;
                double d = 0;
                while (d < cfg.seal + 0.1 && !in(d)) d += step;
                if (d < cfg.seal + 0.1) far[i] = d, least = std::min(least, std::max(d - step, 0.0));
            }
            if (least > cfg.seal || (least > 0 && cfg.seal <= 0)) continue;
            for (size_t i = 0; i <= m; i++) {  // those beyond go as far as the nearest that meets it
                size_t best = m + 1;
                for (size_t j = 0; j <= m; j++)
                    if (far[j] >= 0 && (best > m || (edge[j] - edge[i]).norm() < (edge[best] - edge[i]).norm())) best = j;
                if (far[i] < 0) far[i] = -2 - far[best];
            }
            double most = 0;
            for (size_t i = 0; i <= m; i++) {
                const double d = far[i] < 0 ? -2 - far[i] : far[i];
                edge[i] += way * d, most = std::max(most, d);
            }
            ((tip != port) ? S.b : S.a).le += way * most;
        }
    });
    for (auto& t : pairs) repeat(all[t.from], strips[t.from], all[t.to], strips[t.to], t);
    uncut = all, uncut_strips = strips;

    // A wing that enters another one, or passes through a body, ends at its surface: at the root, at the tip, or on both sides.
    // Every line of corners along the span is cut where it leaves the other part
    crossings.clear(), joints.clear();
    std::vector<char> dropped(all.size(), 0);
    struct Half {  // the inner part of a strip that has something in its middle
        size_t before;
        Outline outline;
        Strip strip;
    };
    std::vector<Half> halves;
    std::mutex guard;
    parallel_for(all.size(), [&](size_t k) {
        if (k && strips[k - 1].wing == strips[k].wing && strips[k - 1].port == strips[k].port) return;
        const size_t count = run_end(strips, k) - k;
        const bool port = strips[k].port;
        const std::vector<Outline> run(all.begin() + long(k), all.begin() + long(k + count));
        const std::vector<Strip> plain(strips.begin() + long(k), strips.begin() + long(k + count));
        const auto edge = [&](size_t q, bool outer) -> const std::vector<Vec3>& { return outer != port ? run[q].b : run[q].a; };
        // positions along the span: strip q reaches from q to q + 1
        auto point = [&](size_t i, double at) {
            const size_t q = std::min(size_t(std::max(at, 0.0)), count - 1);
            return lerp(edge(q, false)[i], edge(q, true)[i], at - double(q));
        };
        // a body that the root lies in is cut below
        const bool rooted = std::ranges::any_of(edge(0, false), in_body);
        auto held = [&](size_t i, double at) {
            const Strip& S = strips[k + std::min(size_t(std::max(at, 0.0)), count - 1)];
            const Vec3 p = point(i, at);
            const int w = in_wing(p, S.wing, &S.up);
            if (w >= 0 || rooted) return w;
            for (size_t b = 0; b < pl.bodies.size(); b++)
                if (inside(pl.bodies[b], p)) return int(pl.wings.size() + b);
            return -1;
        };
        constexpr size_t fine = 6;  // samples to a strip
        const size_t samples = count * fine + 1;
        std::vector<int> found((m + 1) * samples, -1);
        std::vector<char> any(samples, 0);
        for (size_t j = 0; j < samples; j++)
            for (size_t i = 0; i <= m; i++) {
                const int w = found[j * (m + 1) + i] = held(i, double(j) / fine);
                any[j] |= w >= 0 && !(rooted && in_body(point(i, double(j) / fine)));
            }
        auto distance = [&](double u, double v) { return (lerp(point(0, u), point(half, u), 0.5) - lerp(point(0, v), point(half, v), 0.5)).norm() / strips[k + std::min(size_t(u), count - 1)].chord; };
        constexpr double near = 0.1;  // chords: what is left between two parts, or beyond the last, goes too
        for (size_t j = 0; j < samples; j++) {
            if (!any[j]) continue;
            size_t last = j;
            for (size_t next = j; next < samples && distance(double(last) / fine, double(next) / fine) < near; next++)
                if (any[next]) last = next;
            // where every line enters and leaves; near the edges of the other wing that takes small steps
            Vec from(m + 1, -1), to(m + 1, -1);
            std::vector<int> others;
            for (size_t i = 0; i <= m; i++)
                for (size_t q = j; q <= last; q++)
                    if (const int w = found[q * (m + 1) + i]; w >= 0 && std::ranges::find(others, w) == others.end()) others.push_back(w);
            size_t stop = std::min(last + 1, samples - 1);  // the lines need not start side by side: some may enter later
            while (stop + 1 < samples && distance(double(last) / fine, double(stop) / fine) < near) stop++;
            const double begins = std::max(double(j) - 1, 0.0) / fine, ends = double(stop) / fine;
            const double step = (ends - begins) / std::ceil(distance(begins, ends) / 0.001);  // finds a trailing edge too
            auto refine = [&](size_t i, double in, double out) {
                if (out < 0 || out > double(count)) return in;
                for (int it = 0; it < 40; it++) (held(i, 0.5 * (in + out)) >= 0 ? in : out) = 0.5 * (in + out);
                return out;
            };
            double low = double(count), high = 0;
            for (size_t i = 0; i <= m; i++)
                for (double x = begins; x < ends + 0.5 * step; x += step) {
                    if (held(i, std::min(x, ends)) < 0) continue;
                    double y = ends;
                    while (y > x && held(i, y) < 0) y -= step;
                    y = std::max(x, y);
                    from[i] = refine(i, x, x - step), to[i] = refine(i, y, y + step);
                    low = std::min(low, from[i]), high = std::max(high, to[i]);
                    break;
                }
            // The trailing edge is so thin that it can just miss the other part. It ends where the lines beside it do, or the wake
            // would leave on both sides
            for (size_t i = 0, best = m + 1; i <= half && xs[half - i] > 0.95; i++)
                for (size_t j : {i, m - i})
                    if (best > m && from[j] >= 0) {
                        best = j;
                        for (size_t q = 0; q <= half && xs[half - q] > 0.95; q++)
                            for (size_t o : {q, m - q})
                                if (from[o] < 0) from[o] = from[best], to[o] = to[best];
                    }
            {
                std::lock_guard g(guard);
                for (int w : others) w < int(pl.wings.size()) ? crossings.push_back({strips[k].wing, w}) : joints.push_back({strips[k].wing, w - int(pl.wings.size())});
            }
            const bool root = distance(0, low) < near, tip = distance(high, double(count)) < near;
            const double middle = root ? 0 : tip ? double(count) : 0.5 * (low + high);  // where the lines that miss the other part are divided
            double below = 0, above = double(count);
            std::vector<char> gone(count, 0), kept(count, 0);
            for (bool outward : {true, false}) {
                if (outward ? tip && !root : root) continue;
                const bool facing = outward == port;  // the edge towards the other part
                Vec start(m + 1);
                std::vector<char> sunk(m + 1);
                for (size_t i = 0; i <= m; i++) sunk[i] = from[i] >= 0, start[i] = !sunk[i] ? middle : outward ? to[i] : from[i];
                const auto [least, most] = std::ranges::minmax(start);
                const double first = outward ? least : most, end = outward ? most : least, sign = outward ? 1 : -1;
                double carried = 0;
                bool open = true;  // whether the strip before is gone
                const bool slanted = distance(std::min(first, end), std::max(first, end)) < 0.5;  // one strip can end in the whole cut
                for (long q = outward ? long(first) : long(std::ceil(first)) - 1; q >= 0 && q < long(count); q += outward ? 1 : -1) {
                    const double begin = double(outward ? q : q + 1), stop = double(outward ? q + 1 : q);
                    if (sign * (end - begin) <= 0 && !open) break;
                    double left = 0;
                    for (double x : start) left += std::clamp(sign * (stop - x), 0.0, 1.0) / double(m + 1);
                    const bool twice = !outward && kept[size_t(q)];  // the outer side of the same part cut it already
                    Half half{k + size_t(q), run[size_t(q)], plain[size_t(q)]};
                    Outline& o = twice ? half.outline : all[k + size_t(q)];
                    Strip& S = twice ? half.strip : strips[k + size_t(q)];
                    const bool next = outward ? q + 1 < long(count) : q > 0;
                    if ((left < 0.5 || (slanted && open && next && sign * (stop - end) < 0.3)) && (next || (outward ? low > 0.5 : high < double(count) - 0.5))) {  // too narrow to stand alone
                        gone[size_t(q)] = 1, carried += left * S.width, open = true;
                        continue;
                    }
                    for (size_t i = 0; i <= m; i++) {
                        const double x = open ? start[i] : outward ? std::max(begin, start[i]) : std::min(begin, start[i]);
                        o.edge(facing)[i] = point(i, x);
                        if (sign * (start[i] - stop) > 0) o.edge(!facing)[i] = point(i, start[i]);
                    }
                    if (open || left < 1) o.sunk(facing) = sunk, o.trimmed = true, S.width = left * S.width + carried, S.centre = 0.5;
                    if (twice) {
                        std::lock_guard g(guard);
                        halves.push_back(std::move(half));
                    }
                    kept[size_t(q)] = 1;
                    carried = 0, open = false;
                }
                (outward ? above : below) = first;
            }
            for (size_t q = 0; q < count; q++)  // between the two ends
                if ((gone[q] && !kept[q]) || (double(q) >= below - 1e-9 && double(q + 1) <= above + 1e-9)) dropped[k + q] = 1;
            j = std::max(last, std::min(size_t(high * fine), samples - 1));
        }
    });
    for (auto& t : pairs) {
        std::erase_if(halves, [&](const Half& h) { return h.before == t.to; });
        for (size_t i = 0, n = halves.size(); i < n; i++)
            if (halves[i].before == t.from) {
                Half h{t.to, uncut[t.to], uncut_strips[t.to]};
                repeat(halves[i].outline, halves[i].strip, h.outline, h.strip, t), halves.push_back(std::move(h));
            }
        repeat(all[t.from], strips[t.from], all[t.to], strips[t.to], t), dropped[t.to] = dropped[t.from];
    }
    for (size_t k = all.size(); k-- > 0;) {
        if (dropped[k]) all.erase(all.begin() + long(k)), strips.erase(strips.begin() + long(k));
        for (Half& h : halves)
            if (h.before == k) all.insert(all.begin() + long(k), std::move(h.outline)), strips.insert(strips.begin() + long(k), std::move(h.strip));
    }
    const std::vector<Outline> whole = all;
    const std::vector<Strip> before = strips;

    // a wing that starts inside a body is cut along the body's surface. The wake of one that goes through still starts
    // inside, so that the lift carries over; that of a fin starts at the surface, and the flow evens out around the body
    wakes.clear();
    std::vector<Strip> kept;
    std::vector<Outline> outlines;
    for (size_t k = 0; k < all.size();) {
        size_t e = k;
        while (e < all.size() && strips[e].wing == strips[k].wing && strips[e].port == strips[k].port) e++;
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
            Strip& S = strips[q];
            auto &in = S.port ? o.b : o.a, &out = S.port ? o.a : o.b;
            const bool merged = o.cut;  // its inner edge is already that of the strip before, mostly on the body
            if (!merged) o.root = lerp(in[0], in[half], 0.5);
            const std::vector<Vec3> start = in;
            double left = 0;
            const bool enters = std::ranges::any_of(in, in_body);
            for (size_t i = 0; i <= m; i++) {
                double lo = -1, hi = 0;
                for (int j = 0; j <= 8 && enters; j++)
                    if (in_body(lerp(in[i], out[i], j / 8.0))) lo = j / 8.0;
                if (lo >= 0) {
                    hi = std::min(lo + 1 / 8.0, 1.0), o.cut = true, o.sunk(S.port)[i] = 1;
                    for (int it = 0; it < 40 && lo < 1; it++) (in_body(lerp(in[i], out[i], 0.5 * (lo + hi))) ? lo : hi) = 0.5 * (lo + hi);
                    in[i] = lerp(in[i], out[i], hi);
                }
                left += (1 - hi) / double(m + 1);
            }
            double moved = 0;
            for (size_t i = 0; i <= m; i++) moved = std::max(moved, (in[i] - start[i]).norm());
            if (moved > 1e-6 * S.chord) S.port ? through(in, start, 0.5, kept.size()) : through(start, in, 0.5, kept.size());
            const auto& beyond = o.sunk(!S.port);
            if (moved > 1e-6 * S.chord && left < 0.5 && q + 1 < e && std::ranges::find(beyond, char(1)) != beyond.end()) continue;  // between a body and a wing
            if (moved > 1e-6 * S.chord && left < 0.5 && q + 1 < e) {  // too narrow to stand alone: the next strip starts at the body instead
                (S.port ? all[q + 1].b : all[q + 1].a) = in;
                strips[q + 1].width += left * S.width, strips[q + 1].centre = 0.5;
                all[q + 1].cut = true, all[q + 1].root = o.root, all[q + 1].sunk(S.port) = o.sunk(S.port);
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
            if (!o.cut && !o.trimmed) panels[size_t(p)].centre = lerp(lerp(o.a[i], o.a[i + 1], 0.5), lerp(o.b[i], o.b[i + 1], 0.5), strips[k].centre);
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
    auto join = [&](size_t p, size_t q) {  // edge b of the one and a of the other, but for what a body or another wing parts
        const auto &u = outlines[p].b, &v = outlines[q].a;
        for (size_t i = 0; i < m; i++)
            if ((u[i] - v[i]).norm() + (u[i + 1] - v[i + 1]).norm() < 4e-3 * strips[p].chord) connect(int(p * m + i), int(q * m + i), 2);
    };
    for (size_t k = 0; k < ns; k++) {
        const Strip& S = strips[k];
        const bool last = k + 1 == ns || strips[k + 1].wing != S.wing || strips[k + 1].port != S.port;
        const bool first = k == 0 || strips[k - 1].wing != S.wing || strips[k - 1].port != S.port;
        if (!last) S.port ? join(k + 1, k) : join(k, k + 1);
        if (last) cap(k, outlines[k].edge(!S.port), S.port, outlines[k].sunk(!S.port));
        if (!first) continue;
        if (!closed[size_t(S.wing)]) cap(k, outlines[k].edge(S.port), !S.port, outlines[k].sunk(S.port));
        else if (S.port)
            for (size_t q = 0; q < ns; q++)
                if (strips[q].wing == S.wing && !strips[q].port) {
                    join(k, q);
                    break;
                }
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
        if (!p.hidden && (p.strip < 0 || !outlines[size_t(p.strip)].trimmed)) p.hidden = in_wing(p.centre, wing, nullptr) >= 0;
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
    // a panel right in the plane of a wake can see it from either side, and then the halves of the matrix differ
    std::atomic<bool> even = symmetric;
    if (symmetric)
        parallel_for(n, [&](size_t i) {
            const double *u = &a[i * n], *v = &a[size_t(mirror.partner[i]) * n];
            for (size_t j = 0; j < n; j++)
                if (std::abs(u[j] - v[size_t(mirror.partner[j])]) > 1e-7) return void(even = false);
        }, 64);
    symmetric = even;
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
    std::vector<int> body_parts = joined_parts;
    for (auto [u, v] : crossings) {
        const int from = joined_parts[size_t(u)], to = joined_parts[size_t(v)];
        for (int& g : joined_parts)
            if (g == from) g = to;
    }
    for (size_t source = 0; source < pl.wings.size(); source++) {
        const bool carried = std::ranges::any_of(wakes, [&](const WakeStrip& k) { return k.inside && size_t(strips[k.strip].wing) == source; });
        const bool fin = !carried && std::ranges::any_of(joints, [&](auto& j) { return size_t(j[0]) == source; });
        std::vector<int> group = joined_parts;
        if (fin)  // its wake does not divide the inside of the body
            for (size_t g = 0; g < group.size(); g++) group[g] = g >= pl.wings.size() && joined_parts[g] == joined_parts[source] ? -1 : int(g);
        // nor does a wake that passes beside a body, or one with an end inside it, which the flow can pass there
        for (size_t b = 0; b < pl.bodies.size() && !carried; b++) {
            const Body& B = pl.bodies[b];
            auto enters = [&](Vec3 p) {
                const double reach = std::max(0.0, B.position.x + B.frames.back().x - p.x);
                for (int j = 0; j <= 40; j++)
                    if (inside(B, p + w * (reach * j / 40))) return true;
                return false;
            };
            bool through = false, ends = false;
            for (const WakeStrip& k : wakes) {
                if (size_t(strips[k.strip].wing) != source) continue;
                for (int j = 0; j <= 4 && !through; j++) through = enters(lerp(k.a, k.b, j / 4.0));
                for (Vec3 end : {k.a, k.b})
                    if (std::ranges::none_of(wakes, [&](const WakeStrip& o) { return &o != &k && size_t(strips[o.strip].wing) == source && std::min((o.a - end).norm(), (o.b - end).norm()) < 1e-6 * mac; })) ends |= enters(end);
            }
            if (!through || ends) group[pl.wings.size() + b] = -1;
        }
        for (auto [u, v] : crossings)  // nor does the wake of a wing divide one that crosses it
            for (auto [w, o] : {std::pair{u, v}, {v, u}})
                if (size_t(w) == source && !(carried && body_parts[size_t(o)] == body_parts[source])) group[size_t(o)] = -1;
        Influence::Sheet sheet;
        sheet.value.assign(n, {{{-1, 0}, {-1, 0}}}), sheet.above.assign(n, 0), sheet.shared.assign(n, 0);
        std::vector<char> found(n, 0);  // 1 below the sheet, 2 above it
        parallel_for(n, [&](size_t i) {
            const SkinPanel& p = panels[i];
            if (p.hidden || (p.body < 0 && size_t(strips[size_t(p.strip)].wing) == source)) return;
            // All panels around a wing or fin at one station must agree on the strip, or the potential jumps inside: the middle
            // of the chord decides
            Vec3 middle = p.centre;
            if (p.body < 0) {
                const Strip& P = strips[size_t(p.strip)];
                middle = P.quarter + P.back * (0.25 * P.chord);
            }
            // the strip of the sheet nearest to the panel: they do not lie in one plane, so there are gaps between them
            struct Nearest {
                double miss = std::numeric_limits<double>::max(), t = 0, share = 1, height = 0;
                size_t k, twin;
            };
            auto nearest = [&](Vec3 beside) {  // for a point as far along the span as `beside`
                Nearest N;
            auto& [miss, t, share, height, k, twin] = N;
            k = twin = wakes.size();
            for (size_t q = 0; q < wakes.size(); q++) {
                const WakeStrip& W = wakes[q];
                const Strip& S = strips[W.strip];
                if (size_t(S.wing) != source) continue;
                const Vec3 across = S.b.le - S.a.le;
                const Vec3 back = (lerp(W.a, W.b, 0.5) - lerp(W.chord[0][0], W.chord[0][1], 0.5)).unit();
                struct Edge { double at, off, down, height; };  // where the panel lies from the edge a-b, for a sheet along s
                auto from = [&](Vec3 a, Vec3 b, Vec3 s) {
                    const Vec3 side = (across - s * s.dot(across)).unit(), l = b - a, r = p.centre - a;
                    const double wide = l.dot(side), x = (beside - a).dot(side), y = std::clamp(x, 0.0, std::max(wide, 0.0)), at = wide > 1e-9 * mac ? y / wide : 0.5;
                    return Edge{at, std::abs(x - y), (r - l * at).dot(s), (r - l * at).dot(s.cross(side))};
                };
                auto take = [&](Edge e, double f) {
                    const double tiny = 1e-9 * mac;
                    if (e.off < std::min(miss - tiny, 0.5 * across.norm())) miss = e.off, t = e.at, k = q, share = f, height = e.height, twin = wakes.size();
                    // in the plane of symmetry both halves of the wing are equally near
                    else if (std::abs(e.off - miss) < tiny && std::abs(e.height - height) < tiny && strips[wakes[k].strip].port != S.port) twin = q;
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
            return N;
            };
            const Nearest own = nearest(p.centre), at = p.body < 0 ? nearest(middle) : own;
            const Nearest& pick = at.k < wakes.size() ? at : own;
            const double t = pick.t, share = own.share, height = own.height;
            const size_t k = own.k < wakes.size() ? pick.k : own.k, twin = pick.twin;
            if (k == wakes.size()) return;
            const WakeStrip& W = wakes[k];
            const Strip& S = strips[W.strip];
            const Vec3 l = W.b - W.a;
            found[i] = height > 0 ? 2 : 1, sheet.above[i] = height > 0 ? float(share) : 0;
            // between the middles of two strips; at the tip the circulation ends
            const bool outward = (t > 0.5) != S.port;
            size_t q = outward ? k + 1 : k - 1;
            bool next = q < wakes.size() && strips[wakes[q].strip].wing == S.wing && strips[wakes[q].strip].port == S.port;
            if (!next && !outward) {  // the other half
                const Vec3 edge = S.port ? W.b : W.a;
                for (q = 0; q < wakes.size() && !next; q += !next) {
                    const Strip& O = strips[wakes[q].strip];
                    next = O.wing == S.wing && O.port != S.port && ((O.port ? wakes[q].b : wakes[q].a) - edge).norm() < 1e-6 * mac;
                }
            }
            const double here = l.norm(), there = next ? (wakes[q].b - wakes[q].a).norm() : 0;
            const double mix = next || outward ? std::abs(t - 0.5) * here / std::max(0.5 * (here + there), 1e-12) : 0;
            if (W.twin != W.strip) sheet.value[i] = {{{int(W.strip), 0.5}, {int(W.twin), 0.5}}}, sheet.shared[i] = 1;
            else sheet.value[i] = {{{int(W.strip), 1 - mix}, {next ? int(wakes[q].strip) : -1, mix}}};
            if (twin < wakes.size() && !sheet.shared[i]) sheet.value[i] = {{{int(W.strip), 0.5}, {int(wakes[twin].strip), 0.5}}}, sheet.shared[i] = 1;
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
