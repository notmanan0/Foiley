#include "aero/plane.hpp"

#include <cstring>
#include <ranges>
#include <set>

namespace foiley {

static constexpr Vec3 X{1, 0, 0}, Y{0, 1, 0}, Z{0, 0, 1};

std::vector<bool> Wing::sides() const {
    if (two_sided) return {true, false};
    return {left_half};
}
const std::string& Wing::foil(size_t i, bool port) const {
    const Section& s = sections[i];
    return port && !s.foil_left.empty() ? s.foil_left : s.foil;
}
bool Wing::flexible() const {
    return std::ranges::any_of(sections, [](const Section& s) { return s.ei > 0 || s.gj > 0; });
}
Vec3 Propeller::forward() const { return (X * -1).rotated(Y, pitch * rad).rotated(Z, -yaw * rad); }
Vec3 Wing::to_plane(Vec3 p) const { return p.rotated(X, rx * rad).rotated(Y, ry * rad).rotated(Z, rz * rad); }

void Wing::make_left_half() { two_sided = false, left_half = true, rz += ry, ry = 0; }

Frame Wing::frame(double y, bool port) const {
    const size_t n = sections.size();
    auto up = [&](size_t panel) {
        double d = sections[panel].dihedral * rad;
        return Vec3{0, -std::sin(d), std::cos(d)};
    };
    auto placed = [&](size_t k) {
        double yy = sections[0].y, z = 0;
        for (size_t i = 0; i < k; i++) {
            double l = sections[i + 1].y - sections[i].y, d = sections[i].dihedral * rad;
            yy += l * std::cos(d), z += l * std::sin(d);
        }
        const Section& s = sections[k];
        Vec3 u = k == 0 ? (two_sided && std::abs(s.y) < 1e-9 ? Z : up(0)) : k == n - 1 ? up(n - 2) : (up(k - 1) + up(k)).unit();
        Vec3 axis = u.cross(X).unit(), chord = X.rotated(axis, s.twist * rad) * s.chord, q{s.offset + 0.25 * s.chord, yy, z};
        return Frame{q - chord * 0.25, chord, u.rotated(axis, s.twist * rad), s.y};
    };
    size_t i = 0;
    while (i + 2 < n && y > sections[i + 1].y) i++;
    double l = sections[i + 1].y - sections[i].y, t = l > 0 ? std::clamp((y - sections[i].y) / l, 0.0, 1.0) : 0;
    Frame a = placed(i), b = placed(i + 1), r{lerp(a.le, b.le, t), lerp(a.chord, b.chord, t), lerp(a.up, b.up, t).unit(), y};
    if (port) r.le.y = -r.le.y, r.chord.y = -r.chord.y, r.up.y = -r.up.y;
    Frame out{position + to_plane(r.le), to_plane(r.chord), to_plane(r.up), y};
    if (const Bend& q = bend[port]; !q.y.empty()) {
        const size_t k = std::clamp<size_t>(size_t(std::upper_bound(q.y.begin(), q.y.end(), y) - q.y.begin()), 1, q.y.size() - 1);
        const double u = std::clamp((y - q.y[k - 1]) / (q.y[k] - q.y[k - 1]), 0.0, 1.0);
        const Vec3 turn = lerp(q.turn[k - 1], q.turn[k], u), axis = out.le + out.chord * elastic_axis + lerp(q.move[k - 1], q.move[k], u);
        if (const double angle = turn.norm(); angle > 0) out.chord = out.chord.rotated(turn / angle, angle), out.up = out.up.rotated(turn / angle, angle);
        out.le = axis - out.chord * elastic_axis;
    }
    return out;
}

template <class F>
static double over_panels(const Wing& w, F f) {
    double s = 0;
    for (size_t i = 0; i + 1 < w.sections.size(); i++) {
        const Section &a = w.sections[i], &b = w.sections[i + 1];
        s += f(a, b, b.y - a.y);
    }
    return s;
}
double Wing::span(bool projected) const {
    double b = over_panels(*this, [&](auto& a, auto&, double l) { return projected ? l * std::cos(a.dihedral * rad) : l; });
    return b * (two_sided ? 2 : 1) + (two_sided ? 2 * sections[0].y : 0);
}
double Wing::area(bool projected) const {
    return (two_sided ? 2 : 1) *
           over_panels(*this, [&](auto& a, auto& b, double l) { return 0.5 * (a.chord + b.chord) * l * (projected ? std::cos(a.dihedral * rad) : 1); });
}
double Wing::mac() const {
    double c2 = over_panels(*this, [](auto& a, auto& b, double l) { return (a.chord * a.chord + a.chord * b.chord + b.chord * b.chord) / 3 * l; });
    return c2 * (two_sided ? 2 : 1) / area();
}

BodyFrame Body::at(double x) const {
    size_t i = 0;
    while (i + 2 < frames.size() && x > frames[i + 1].x) i++;
    const BodyFrame &a = frames[i], &b = frames[i + 1];
    double l = b.x - a.x, t = l > 0 ? std::clamp((x - a.x) / l, 0.0, 1.0) : 0;
    auto mix = [&](double p, double q) { return p + t * (q - p); };
    return {x, mix(a.z, b.z), mix(a.half_width, b.half_width), mix(a.half_height, b.half_height)};
}
static Vec3 on_section(const BodyFrame& f, double exponent, double angle) {
    auto p = [&](double c) { return std::copysign(std::pow(std::abs(c), 2 / exponent), c); };
    return {f.x, f.half_width * p(std::sin(angle)), f.z + f.half_height * p(std::cos(angle))};
}
std::pair<double, double> Body::section(const BodyFrame& f) const {
    double perimeter = 0, area = 0;
    constexpr int n = 48;
    Vec3 a = on_section(f, exponent, 0);
    for (int i = 1; i <= n; i++) {
        Vec3 b = on_section(f, exponent, 2 * pi * i / n);
        perimeter += (b - a).norm(), area += 0.5 * std::abs((a.y) * (b.z - f.z) - (a.z - f.z) * b.y), a = b;
    }
    return {perimeter, area};
}
double Body::wetted_area() const {
    double s = 0;
    for (size_t i = 0; i + 1 < frames.size(); i++) {
        const BodyFrame &a = frames[i], &b = frames[i + 1];
        double dr = 0.5 * (b.half_width + b.half_height - a.half_width - a.half_height);
        s += 0.5 * (section(a).first + section(b).first) * std::hypot(b.x - a.x, dr);
    }
    return s;
}
Vec3 Body::surface(double x, double angle) const { return position + on_section(at(x), exponent, angle); }

Body Body::from_points(std::string name, const std::vector<std::array<Vec3, 3>>& tris) {
    double lo = 1e30, hi = -1e30;
    for (auto& t : tris)
        for (Vec3 p : t) lo = std::min(lo, p.x), hi = std::max(hi, p.x);
    if (!(hi > lo)) throw Error("'" + name + "': the body has no length");
    Body b;
    b.name = std::move(name), b.position = {lo, 0, 0};
    Vec xs = distribution(Spacing::Cosine, 30);
    std::vector<std::array<double, 4>> ext(xs.size(), {1e30, -1e30, 1e30, -1e30});
    for (size_t k = 0; k < xs.size(); k++) {
        double x = lo + std::clamp(xs[k], 1e-4, 1 - 1e-4) * (hi - lo);
        for (auto& t : tris)
            for (int e = 0; e < 3; e++) {
                Vec3 p = t[size_t(e)], q = t[size_t(e + 1) % 3];
                if ((p.x < x) == (q.x < x)) continue;
                Vec3 c = lerp(p, q, (x - p.x) / (q.x - p.x));
                auto& r = ext[k];
                r = {std::min(r[0], c.y), std::max(r[1], c.y), std::min(r[2], c.z), std::max(r[3], c.z)};
            }
    }
    double y0 = 0, n = 0;
    for (auto& r : ext)
        if (r[1] >= r[0]) y0 += 0.5 * (r[0] + r[1]), n++;
    b.position.y = n > 0 ? y0 / n : 0;
    for (size_t k = 0; k < xs.size(); k++)
        if (auto& r = ext[k]; r[1] >= r[0]) b.frames.push_back({xs[k] * (hi - lo), 0.5 * (r[2] + r[3]), 0.5 * (r[1] - r[0]), 0.5 * (r[3] - r[2])});
    if (b.frames.size() < 2) throw Error("'" + b.name + "': the body has no cross-sections");
    return b;
}

Body Body::from_nurbs(std::string name, Vec3 position, std::vector<std::vector<Vec3>> frames, int du, int dv) {
    std::erase_if(frames, [](auto& f) { return f.empty() || !std::ranges::all_of(f, [](Vec3 p) { return std::isfinite(p.x + p.y + p.z); }); });
    std::ranges::stable_sort(frames, {}, [](auto& f) { return f[0].x; });
    if (frames.size() < 2) throw Error("'" + name + "' needs two frames");
    // basis functions over clamped uniform knots
    auto basis = [](int count, int degree, double t) {
        degree = std::clamp(degree, 1, count - 1);
        const int spans = count - degree;
        auto knot = [&](int k) { return double(std::clamp(k - degree, 0, spans)) / spans; };
        const int span = std::min(int(t * spans), spans - 1) + degree;
        Vec n(size_t(count), 0.0), b(size_t(degree) + 1, 0.0);
        b[0] = 1;
        for (int d = 1; d <= degree; d++)
            for (int k = d; k >= 0; k--) {
                const int i = span - d + k;  // b[k] belongs to the control point i
                double v = 0;
                if (k > 0) v += b[size_t(k - 1)] * (t - knot(i)) / (knot(i + d) - knot(i));
                if (k < d) v += b[size_t(k)] * (knot(i + d + 1) - t) / (knot(i + d + 1) - knot(i + 1));
                b[size_t(k)] = v;
            }
        for (int k = 0; k <= degree; k++) n[size_t(span - degree + k)] = b[size_t(k)];
        return n;
    };
    size_t points = frames[0].size();
    for (auto& f : frames) points = std::max(points, f.size());
    for (auto& f : frames) f.resize(points, f.back());  // a nose is often a single point
    Body b;
    b.name = std::move(name), b.position = position;
    b.exponent = du <= 1 && dv <= 1 && points > 3 ? 4 : 2;
    const Vec at = du <= 1 ? Vec{} : distribution(Spacing::Cosine, 24);
    auto add = [&](const Vec& nu) {
        BodyFrame f;
        double lo = 1e30, hi = -1e30;
        for (int k = 0; k <= 32; k++) {
            const Vec nv = points < 2 ? Vec{1} : basis(int(points), dv, k / 32.0);
            Vec3 p;
            for (size_t i = 0; i < frames.size(); i++)
                if (nu[i] != 0)
                    for (size_t j = 0; j < points; j++) p += frames[i][j] * (nu[i] * nv[j]);
            f.x = p.x, f.half_width = std::max(f.half_width, std::abs(p.y)), lo = std::min(lo, p.z), hi = std::max(hi, p.z);
        }
        f.z = 0.5 * (lo + hi), f.half_height = 0.5 * (hi - lo);
        if (b.frames.empty() || f.x > b.frames.back().x + 1e-9) b.frames.push_back(f);
    };
    if (at.empty())
        for (size_t i = 0; i < frames.size(); i++) {
            Vec nu(frames.size(), 0.0);
            nu[i] = 1, add(nu);
        }
    for (double t : at) add(basis(int(frames.size()), du, t));
    if (b.frames.size() < 2) throw Error("'" + b.name + "' has no length");
    return b;
}

Body Body::from_stl(const std::string& path, double scale) {
    std::string s = read_file(path);
    std::vector<std::array<Vec3, 3>> tris;
    uint32_t n = 0;
    if (s.size() >= 84) std::memcpy(&n, &s[80], 4);
    if (s.size() >= 84 && s.size() == 84 + size_t(n) * 50) {
        for (size_t i = 0; i < n; i++) {
            float v[9];
            std::memcpy(v, &s[84 + 50 * i + 12], 36);
            tris.push_back({Vec3{v[0], v[1], v[2]} * scale, Vec3{v[3], v[4], v[5]} * scale, Vec3{v[6], v[7], v[8]} * scale});
        }
    } else {
        std::vector<Vec3> p;
        for (auto& l : split(s, "\r\n")) {
            auto w = split(l, " \t");
            if (w.size() == 4 && w[0] == "vertex") p.push_back(Vec3{std::stod(w[1]), std::stod(w[2]), std::stod(w[3])} * scale);
        }
        for (size_t i = 0; i + 2 < p.size(); i += 3) tris.push_back({p[i], p[i + 1], p[i + 2]});
    }
    if (tris.empty()) throw Error("'" + path + "' is not an STL file");
    size_t a = path.find_last_of("/\\"), b = path.rfind('.');
    a = a == path.npos ? 0 : a + 1;
    return from_points(path.substr(a, b == path.npos || b < a ? path.npos : b - a), tris);
}

void Plane::add_fin(Wing fin, bool pair, bool symmetric) {
    fin.rx = -90;
    if (symmetric) return fin.two_sided = true, wings.push_back(std::move(fin));
    Wing right = fin;
    right.two_sided = false, right.rx = 90, right.rz = -fin.ry, right.ry = 0;
    fin.make_left_half();
    if (pair) {
        for (Wing* w : {&fin, &right}) {
            w->mass *= 0.5;
            for (auto& m : w->point_masses) m.mass *= 0.5;
        }
        fin.position.y = -right.position.y, fin.name += " (left)", right.name += " (right)";
    }
    wings.push_back(std::move(fin));
    if (pair) wings.push_back(std::move(right));
}

void Plane::check(const FoilMap& foils) const {
    auto need = [&](bool ok, const std::string& what) {
        if (!ok) throw Error("plane '" + name + "': " + what);
    };
    need(!wings.empty(), "it has no wing");
    for (const Wing& w : wings) {
        need(w.sections.size() >= 2, "wing '" + w.name + "' needs at least two sections");
        for (size_t i = 0; i < w.sections.size(); i++) {
            const Section& s = w.sections[i];
            need(s.chord > 0 && std::isfinite(s.chord + s.y + s.offset + s.twist + s.dihedral), fmt("wing '%s' section %d: bad number", w.name.c_str(), int(i + 1)));
            need(s.ei >= 0 && s.gj >= 0, fmt("wing '%s' section %d: a stiffness cannot be negative", w.name.c_str(), int(i + 1)));
            need(i == 0 || s.y >= w.sections[i - 1].y, "wing '" + w.name + "': sections must run outwards");
            for (bool port : {false, true}) need(foils.contains(w.foil(i, port)), "unknown foil '" + w.foil(i, port) + "' on wing '" + w.name + "'");
        }
        need(w.span() > 0, "wing '" + w.name + "' has no span");
        for (const Flap& f : w.flaps) need(f.hinge >= 0 && f.hinge < 1 && f.to > f.from && !f.control.empty(), "wing '" + w.name + "' has a bad control surface");
    }
    for (const Body& b : bodies) {
        need(b.frames.size() >= 2 && b.exponent > 0.5, "body '" + b.name + "' needs at least two frames");
        for (size_t i = 1; i < b.frames.size(); i++) need(b.frames[i].x >= b.frames[i - 1].x, "body '" + b.name + "': frames must run aft");
    }
    for (const Propeller& p : propellers) {
        need(p.diameter > 0, "propeller '" + p.name + "' has no diameter");
        if (!p.rotor) continue;
        need(p.rotor->stations.size() >= 2 && p.rpm > 0, "propeller '" + p.name + "' needs blades and a positive rpm");
        for (auto& s : p.rotor->stations) need(foils.contains(s.foil), "unknown foil '" + s.foil + "' on propeller '" + p.name + "'");
    }
}

const Wing& Plane::main_wing() const {
    for (const Wing& w : wings)
        if (w.kind == WingKind::Main) return w;
    if (wings.empty()) throw Error("the plane has no wing");
    return wings[0];
}

std::vector<std::string> Plane::controls() const {
    std::vector<std::string> r;
    for (const Wing& w : wings)
        for (const Flap& f : w.flaps)
            if (std::find(r.begin(), r.end(), f.control) == r.end()) r.push_back(f.control);
    return r;
}

Inertia Plane::inertia(const FoilMap& foils) const {
    std::vector<std::pair<double, Vec3>> lumps;
    std::map<std::string, double> areas;  // of the foils
    // spreads `mass` over weighted points
    auto spread = [&](double mass, const std::vector<std::pair<double, Vec3>>& pts) {
        double total = 0;
        for (auto& p : pts) total += p.first;
        if (total > 0)
            for (auto& p : pts) lumps.emplace_back(mass * p.first / total, p.second);
    };
    for (const Wing& w : wings) {
        for (auto& m : w.point_masses) lumps.emplace_back(m.mass, w.position + m.position);
        if (w.mass <= 0) continue;
        std::vector<std::pair<double, Vec3>> pts;
        for (bool port : w.sides())
            for (size_t i = 0; i + 1 < w.sections.size(); i++) {
                auto area = [&](size_t k) {
                    auto [at, added] = areas.emplace(w.foil(k, port), 0.08);
                    if (auto f = foils.find(at->first); added && f != foils.end()) at->second = std::max(f->second.props().area, 0.01);
                    return at->second;
                };
                double a = area(i), b = area(i + 1), l = w.sections[i + 1].y - w.sections[i].y;
                for (int k = 0; k < 10; k++) {
                    double t = (k + 0.5) / 10;
                    Frame f = w.frame(w.sections[i].y + t * l, port);
                    for (int m = 0; m < 8; m++) {
                        double x = (m + 0.5) / 8;
                        pts.emplace_back((a + t * (b - a)) * f.chord.dot(f.chord) * l * (std::sqrt(x) * (1 - x) + 0.05), f.le + f.chord * x);
                    }
                }
            }
        spread(w.mass, pts);
    }
    for (const Body& b : bodies) {
        if (b.mass <= 0) continue;
        std::vector<std::pair<double, Vec3>> pts;
        for (int i = 0; i < 40; i++) {
            double x = b.frames[0].x + (i + 0.5) / 40 * b.length();
            for (int k = 0; k < 16; k++) pts.emplace_back(b.section(b.at(x)).first, b.surface(x, 2 * pi * k / 16));
        }
        spread(b.mass, pts);
    }
    for (auto& m : point_masses) lumps.emplace_back(m.mass, m.position);
    Inertia r;
    for (auto& [m, p] : lumps) r.mass += m, r.cog += p * m;
    if (r.mass <= 0) return {};
    r.cog = r.cog / r.mass;
    for (auto& [m, p] : lumps) {
        Vec3 d = p - r.cog;
        r.ixx += m * (d.y * d.y + d.z * d.z), r.iyy += m * (d.x * d.x + d.z * d.z), r.izz += m * (d.x * d.x + d.y * d.y);
        r.ixz += m * d.x * d.z, r.ixy += m * d.x * d.y, r.iyz += m * d.y * d.z;
    }
    return r;
}

Plane Plane::glider(const std::string& wf, const std::string& tf) {
    Plane p;
    Wing w, e, v;
    w.name = "Main wing", w.mass = 0.8, w.sections = {{0, 0.30, 0, 0, 0, wf, ""}, {1.5, 0.19, 0.085, 0, 0, wf, ""}};
    w.flaps = {{"aileron", 0.9, 1.4, 0.75, 1, true}};
    w.sections[0].dihedral = 3;
    e.name = "Elevator", e.kind = WingKind::Elevator, e.position = {0.95, 0, 0.025}, e.ry = -1.5, e.mass = 0.1;
    e.sections = {{0, 0.20, 0, 0, 0, tf, ""}, {0.32, 0.11, 0.05, 0, 0, tf, ""}}, e.flaps = {{"elevator", 0, 0.32, 0.7, 1, false}};
    v.name = "Fin", v.kind = WingKind::Fin, v.position = {0.95, 0, 0.05}, v.rx = 90, v.two_sided = false, v.mass = 0.05;
    v.sections = {{0, 0.20, 0, 0, 0, tf, ""}, {0.29, 0.12, 0.08, 0, 0, tf, ""}}, v.flaps = {{"rudder", 0, 0.29, 0.65, 1, false}};
    p.wings = {w, e, v};
    p.point_masses = {{"battery and ballast", 0.6, {-0.13, 0, 0}}};
    return p;
}

// ---- JSON ----------------------------------------------------------------------------------------------------------

static const char* kinds[] = {"Main", "Elevator", "Fin", "Other"};
static const char* flap_kinds[] = {"plain", "split", "slotted", "fowler"};
std::string flap_name(FlapKind k) { return flap_kinds[int(k)]; }
FlapKind flap_kind(const std::string& s) {
    for (int k = 0; k < 4; k++)
        if (s == flap_kinds[k]) return FlapKind(k);
    throw Error("a flap is plain, split, slotted or fowler, not '" + s + "'");
}

static Json masses(const std::vector<PointMass>& v) {
    Json::Array a;
    for (auto& m : v) a.push_back(Json::Object{{"tag", m.tag}, {"mass", m.mass}, {"position", m.position}});
    return a;
}
static std::vector<PointMass> masses(const Json& j) {
    std::vector<PointMass> r;
    for (auto& m : j.items()) r.push_back({m["tag"].string(), m["mass"].number(0), m["position"].point()});
    return r;
}

Json Plane::json() const {
    Json::Array ws, bs, ps;
    for (const Wing& w : wings) {
        Json::Array ss, fs;
        for (const Section& s : w.sections) {
            Json::Object o{{"y", s.y}, {"chord", s.chord}, {"offset", s.offset}, {"dihedral", s.dihedral}, {"twist", s.twist}, {"foil", s.foil}};
            if (!s.foil_left.empty()) o.emplace_back("foil_left", s.foil_left);
            if (s.ei > 0) o.emplace_back("ei", s.ei);
            if (s.gj > 0) o.emplace_back("gj", s.gj);
            ss.push_back(o);
        }
        for (const Flap& f : w.flaps) {
            Json::Object o{{"control", f.control}, {"from", f.from}, {"to", f.to}, {"hinge", f.hinge}, {"gain", f.gain}, {"differential", f.differential}};
            if (f.kind != FlapKind::Plain) o.emplace_back("kind", flap_kinds[int(f.kind)]);
            fs.push_back(o);
        }
        ws.push_back(Json::Object{{"name", w.name}, {"kind", kinds[int(w.kind)]}, {"position", w.position}, {"rx", w.rx}, {"ry", w.ry}, {"rz", w.rz},
                                  {"two_sided", w.two_sided}, {"left_half", w.left_half}, {"mass", w.mass}, {"sections", ss}, {"flaps", fs},
                                  {"point_masses", masses(w.point_masses)}, {"elastic_axis", w.elastic_axis}});
    }
    for (const Body& b : bodies) {
        Json::Array fr;
        for (auto& f : b.frames) fr.push_back(Json::Object{{"x", f.x}, {"z", f.z}, {"half_width", f.half_width}, {"half_height", f.half_height}});
        bs.push_back(Json::Object{{"name", b.name}, {"position", b.position}, {"exponent", b.exponent}, {"mass", b.mass}, {"frames", fr}});
    }
    for (const Propeller& p : propellers) {
        Json o(Json::Object{{"name", p.name}, {"position", p.position}, {"diameter", p.diameter}, {"thrust", p.thrust}, {"rpm", p.rpm},
                            {"efficiency", p.efficiency}, {"clockwise", p.clockwise}, {"pitch", p.pitch}, {"yaw", p.yaw}});
        if (p.rotor) o.set("rotor", p.rotor->json());
        ps.push_back(o);
    }
    return Json::Object{{"name", name}, {"description", description}, {"wings", ws}, {"bodies", bs}, {"propellers", ps}, {"point_masses", masses(point_masses)}};
}

static Body from_nurbs_or_empty(std::vector<std::vector<Vec3>> frames, int du, int dv) {
    try {
        return Body::from_nurbs("", {}, std::move(frames), du, dv);
    } catch (const Error&) {
        return {};
    }
}

Plane Plane::from_json(const Json& j) {
    Plane p;
    p.name = j["name"].string("Plane"), p.description = j["description"].string();
    for (const Json& q : j["wings"].items()) {
        Wing w;
        w.name = q["name"].string("Wing");
        for (int k = 0; k < 4; k++)
            if (q["kind"].string("Main") == kinds[k]) w.kind = WingKind(k);
        w.position = q["position"].point();
        w.rx = q["rx"].number(0), w.ry = q["ry"].number(0), w.rz = q["rz"].number(0);
        w.two_sided = q["two_sided"].boolean(true), w.left_half = q["left_half"].boolean(false);
        w.mass = q["mass"].number(0), w.point_masses = masses(q["point_masses"]);
        for (const Json& s : q["sections"].items()) {
            Section c{s["y"].number(0), s["chord"].number(0), s["offset"].number(0), s["dihedral"].number(0), s["twist"].number(0),
                      s["foil"].string(s["foil_right"].string()), s["foil_left"].string()};
            if (c.foil_left == c.foil) c.foil_left.clear();
            c.ei = s["ei"].number(0), c.gj = s["gj"].number(0);
            w.sections.push_back(c);
        }
        for (const Json& f : q["flaps"].items())
            w.flaps.push_back({f["control"].string(), f["from"].number(0), f["to"].number(1e9), f["hinge"].number(0.75), f["gain"].number(1),
                               f["differential"].boolean(false), flap_kind(f["kind"].string("plain"))});
        w.elastic_axis = q["elastic_axis"].number(0.35);
        p.wings.push_back(w);
    }
    for (const Json& q : j["bodies"].items()) {
        Body b;
        b.name = q["name"].string("Fuselage"), b.position = q["position"].point(), b.exponent = q["exponent"].number(2), b.mass = q["mass"].number(0);
        for (const Json& f : q["frames"].items()) b.frames.push_back({f["x"].number(0), f["z"].number(0), f["half_width"].number(0), f["half_height"].number(0)});
        p.bodies.push_back(b);
    }
    // bodies of versions 1 and 2: frames, triangles, or the control net of a NURBS surface
    for (const Json& q : j["fuses"].items()) {
        Body b;
        if (!q["triangles"].items().empty()) {
            std::vector<std::array<Vec3, 3>> t;
            for (const Json& k : q["triangles"].items()) t.push_back({k.items().at(0).point(), k.items().at(1).point(), k.items().at(2).point()});
            b = Body::from_points("Fuselage", t);
        } else if (!q["nurbs"].is_null()) {
            std::vector<std::vector<Vec3>> frames;
            for (const Json& f : q["nurbs"]["frames"].items()) {
                auto& r = frames.emplace_back();
                for (const Json& k : f["points"].items()) r.push_back(k.point()), r.back().x = f["x"].number(0);
            }
            b = from_nurbs_or_empty(std::move(frames), q["nurbs"]["degree_u"].integer(3), q["nurbs"]["degree_v"].integer(3));
        } else {
            for (const Json& f : q["frames"].items()) b.frames.push_back({f["x"].number(0), f["z"].number(0), f["half_width"].number(0), f["half_height"].number(0)});
        }
        b.name = q["name"].string("Fuselage"), b.position += q["position"].point(), b.exponent = q["exponent"].number(2), b.mass = q["mass"].number(0);
        if (b.frames.size() >= 2) p.bodies.push_back(b);
    }
    for (const Json& q : j["propellers"].items()) {
        p.propellers.push_back({q["name"].string("Propeller"), q["position"].point(), q["diameter"].number(0.25), q["thrust"].number(0), q["rpm"].number(0),
                                q["efficiency"].number(0.75), q["clockwise"].boolean(true), q["pitch"].number(0), q["yaw"].number(0), {}});
        if (!q["rotor"].is_null()) p.propellers.back().rotor = Rotor::from_json(q["rotor"]);
    }
    p.point_masses = masses(j["point_masses"]);
    return p;
}

// ---- xflr5 / flow5 XML ---------------------------------------------------------------------------------------------

namespace {
struct Xml {
    std::string tag, text;
    std::vector<Xml> children;

    static Xml parse(std::string_view s) {
        std::vector<Xml> stack(1);
        for (size_t i = 0; i < s.size();) {
            size_t a = s.find('<', i);
            if (a == s.npos) break;
            stack.back().text += trim(s.substr(i, a - i));
            if (s.substr(a, 4) == "<!--") {
                size_t e = s.find("-->", a);
                i = e == s.npos ? s.size() : e + 3;
                continue;
            }
            size_t b = s.find('>', a);
            if (b == s.npos) throw Error("XML: unfinished tag");
            std::string_view t = s.substr(a + 1, b - a - 1);
            i = b + 1;
            if (t.empty() || t[0] == '?' || t[0] == '!') continue;
            bool closing = t[0] == '/', single = t.back() == '/';
            if (!closing) {
                Xml x;
                x.tag = lower(std::string(t.substr(0, t.find_first_of(" \t\r\n/"))));
                stack.push_back(std::move(x));
            }
            if (closing || single) {
                if (stack.size() < 2) throw Error("XML: unmatched closing tag");
                Xml x = std::move(stack.back());
                stack.pop_back();
                for (auto [from, to] : {std::pair{"&lt;", "<"}, {"&gt;", ">"}, {"&quot;", "\""}, {"&apos;", "'"}, {"&amp;", "&"}})
                    for (size_t k = 0; (k = x.text.find(from, k)) != x.text.npos; k++) x.text.replace(k, strlen(from), to);
                stack.back().children.push_back(std::move(x));
            }
        }
        if (stack.size() != 1) throw Error("XML: a tag is not closed");
        return std::move(stack[0]);
    }
    const Xml* find(std::string_view t) const {
        for (auto& c : children)
            if (c.tag == t) return &c;
        return nullptr;
    }
    const Xml* deep(std::string_view t) const {
        for (auto& c : children) {
            if (c.tag == t) return &c;
            if (auto* r = c.deep(t)) return r;
        }
        return nullptr;
    }
    std::string str(std::string_view t, const std::string& d = "") const { return find(t) ? find(t)->text : d; }
    double num(std::string_view t, double d = 0) const { return find(t) && !find(t)->text.empty() ? std::strtod(find(t)->text.c_str(), nullptr) : d; }
    bool flag(std::string_view t, bool d = false) const { return find(t) ? lower(find(t)->text) == "true" : d; }
    Vec3 point(std::string_view t) const {
        auto w = split(str(t), ", \t");
        return w.size() < 3 ? Vec3{} : Vec3{std::strtod(w[0].c_str(), nullptr), std::strtod(w[1].c_str(), nullptr), std::strtod(w[2].c_str(), nullptr)};
    }
};
}  // namespace

Plane Plane::from_xml(const std::string& text) {
    const Xml doc = Xml::parse(text);
    const Xml* x = doc.deep("plane");
    if (!x) x = doc.deep("wing") && !doc.children.empty() ? &doc.children.back() : nullptr;  // a file of one wing
    if (!x) throw Error("the XML file holds no plane");
    const bool flow5 = doc.find("xflplane") != nullptr;
    double L = 1, M = 1;
    if (auto* u = doc.deep("units")) {
        // flow5 writes the same factor under the opposite name
        L = u->num("meter_to_length_unit", u->num("length_unit_to_meter", 1)), M = u->num("kg_to_mass_unit", u->num("mass_unit_to_kg", 1));
        if (!(L > 0 && M > 0)) throw Error("XML: the unit factors must be positive");
    }
    auto mass_list = [&](const Xml* n, std::vector<PointMass>& out) {
        if (!n) return 0.0;
        for (auto& c : n->children)
            if (c.tag == "point_mass") out.push_back({c.str("tag"), c.num("mass") * M, c.point("coordinates") * L});
        return n->num("volume_mass", n->num("mass") * M);  // the volume mass is in kg whatever the unit
    };
    Plane p;
    p.name = x->str("name", "Plane"), p.description = x->str("description");
    mass_list(x->find("inertia"), p.point_masses);
    for (auto& c : x->children) {
        if (c.tag == "wing") {
            Wing w;
            const std::string type = lower(c.str("type"));
            w.kind = type == "fin" ? WingKind::Fin : type == "elevator" ? WingKind::Elevator : type == "mainwing" ? WingKind::Main : WingKind::Other;
            w.name = c.str("name", "Wing"), w.position = c.point("position") * L, w.ry = c.num("tilt_angle");
            w.mass = mass_list(c.find("inertia"), w.point_masses);
            auto file = [](std::string f) { return f.ends_with(".dat") ? f.substr(0, f.size() - 4) : f; };
            if (auto* ss = c.find("sections"))
                for (auto& s : ss->children)
                    if (s.tag == "section") {
                        std::string l = file(s.str("left_side_foilname", s.str("left_side_foil_file"))), r = file(s.str("right_side_foilname", s.str("right_side_foil_file")));
                        if (r.empty()) r = l;
                        w.sections.push_back({s.num("y_position") * L, s.num("chord") * L, s.num("xoffset") * L, s.num("dihedral"), s.num("twist"), r, l == r ? "" : l});
                    }
            if (flow5) {
                w.rx = c.num("rx_angle"), w.ry = c.num("ry_angle");
                if (!c.flag("two_sided", true)) w.make_left_half();
                p.wings.push_back(w);
            } else if (c.flag("isfin", w.kind == WingKind::Fin)) {
                w.kind = WingKind::Fin, p.add_fin(w, c.flag("isdoublefin"), c.flag("issymfin"));
            } else p.wings.push_back(w);
        } else if (c.tag == "body") {
            const Vec3 at = c.point("position") * L;
            std::vector<PointMass> extra;
            const double mass = mass_list(c.find("inertia"), extra);
            for (auto& m : extra) m.position += at, p.point_masses.push_back(m);
            const Xml& surface = c.find("nurbs") ? *c.find("nurbs") : c;
            std::vector<std::vector<Vec3>> frames;
            for (auto& f : surface.children) {
                if (f.tag != "frame") continue;
                auto& r = frames.emplace_back();
                for (auto& q : f.children)
                    if (auto t = split(q.text, ", \t\r\n"); q.tag == "point" && t.size() >= 3)
                        r.push_back(Vec3{std::strtod(t[0].c_str(), nullptr), std::abs(std::strtod(t[1].c_str(), nullptr)), std::strtod(t[2].c_str(), nullptr)} * L);
                const bool placed = std::ranges::any_of(r, [](Vec3 q) { return q.x != 0; });
                const double fx = placed ? r[0].x : f.point("position").x * L;
                for (Vec3& q : r) q.x = fx;
            }
            const bool flat = lower(c.str("type")).find("flat") != std::string::npos;
            const int du = int(c.num("x_degree", surface.num("u_degree", 3))), dv = int(c.num("hoop_degree", surface.num("v_degree", 3)));
            Body b = from_nurbs_or_empty(std::move(frames), flat ? 1 : du, flat ? 1 : dv);
            b.name = c.str("name", "Fuselage"), b.position = at, b.mass = mass;
            if (b.frames.size() >= 2) p.bodies.push_back(b);
        }
    }
    return p;
}

// ---- exports -------------------------------------------------------------------------------------------------------

std::string Plane::avl(const FoilMap& foils, double mach) const {
    check(foils);
    const Wing& m = main_wing();
    Inertia in = inertia(foils);
    std::string s = name + "\n" + fmt("%g\n0 0 0\n%.6g %.6g %.6g\n%.6g %.6g %.6g\n0\n", mach, m.area(true), m.mac(), m.span(true), in.cog.x, in.cog.y, in.cog.z);
    for (const Wing& w : wings)
        for (bool port : w.sides()) {
            s += "\nSURFACE\n" + w.name + (w.two_sided ? port ? " port" : " starboard" : "") + "\n10 1.0 24 -1.1\n";
            s += fmt("COMPONENT\n%d\n", int(&w - wings.data()) + 1);
            std::set<double> ys;
            for (auto& c : w.sections) ys.insert(c.y);
            for (auto& f : w.flaps)
                for (double y : {f.from, f.to})
                    if (y > w.sections.front().y && y < w.sections.back().y) ys.insert(y);
            std::vector<double> order(ys.begin(), ys.end());
            if (port) std::reverse(order.begin(), order.end());  // AVL wants a surface from port to starboard
            for (double y : order) {
                Frame f = w.frame(y, port);
                double in_plane = f.chord.norm();
                s += fmt("SECTION\n%.6g %.6g %.6g %.6g %.4f\n", f.le.x, f.le.y, f.le.z, in_plane, std::asin(std::clamp(-f.chord.z / in_plane, -1.0, 1.0)) / rad);
                size_t i = 0;
                while (i + 1 < w.sections.size() && w.sections[i + 1].y <= y) i++;
                const Foil& a = foils.at(w.foil(i, port));
                s += "AIRFOIL\n";
                for (size_t k = 0; k < a.x.size(); k++) s += fmt("%.5f %.5f\n", a.x[k], a.y[k]);
                for (auto& c : w.flaps)
                    if (y >= c.from - 1e-9 && y <= c.to + 1e-9)
                        s += fmt("CONTROL\n%s %g %g 0 0 0 %d\n", c.control.c_str(), port && c.differential ? -c.gain : c.gain, c.hinge, 1);
            }
        }
    return s;
}

std::string Plane::stl(const FoilMap& foils) const {
    check(foils);
    std::string s(84, '\0');
    uint32_t count = 0;
    auto tri = [&](Vec3 a, Vec3 b, Vec3 c) {
        Vec3 n = (b - a).cross(c - a);
        if (n.norm() < 1e-14) return;
        n = n.unit();
        float v[12] = {float(n.x), float(n.y), float(n.z), float(a.x), float(a.y), float(a.z), float(b.x), float(b.y), float(b.z), float(c.x), float(c.y), float(c.z)};
        s.append(reinterpret_cast<const char*>(v), 48), s.append(2, '\0'), count++;
    };
    auto skin = [&](const std::vector<std::vector<Vec3>>& g, bool flip) {
        auto put = [&](Vec3 a, Vec3 b, Vec3 c) { flip ? tri(a, c, b) : tri(a, b, c); };
        for (size_t i = 0; i + 1 < g.size(); i++)
            for (size_t k = 0; k + 1 < g[i].size(); k++) put(g[i][k], g[i + 1][k], g[i + 1][k + 1]), put(g[i][k], g[i + 1][k + 1], g[i][k + 1]);
        for (bool end : {false, true}) {  // flat caps
            auto& r = end ? g.back() : g.front();
            for (size_t k = 1; k + 2 < r.size(); k++) end ? put(r[0], r[k + 1], r[k]) : put(r[0], r[k], r[k + 1]);
        }
    };
    const Vec xc = distribution(Spacing::Cosine, 40);
    for (const Wing& w : wings)
        for (bool port : w.sides()) {
            std::vector<std::vector<Vec3>> g;
            for (size_t i = 0; i < w.sections.size(); i++) {
                Frame f = w.frame(w.sections[i].y, port);
                double c = f.chord.norm();
                auto [up, lo] = foils.at(w.foil(i, port)).surfaces(xc);
                std::vector<Vec3> r;
                for (size_t k = xc.size(); k-- > 0;) r.push_back(f.le + f.chord * xc[k] + f.up * (c * up[k]));
                for (size_t k = 1; k < xc.size(); k++) r.push_back(f.le + f.chord * xc[k] + f.up * (c * lo[k]));
                r.push_back(r[0]);
                g.push_back(r);
            }
            skin(g, port);
        }
    for (const Body& b : bodies) {
        std::vector<std::vector<Vec3>> g;
        for (double t : distribution(Spacing::Cosine, 40)) {
            std::vector<Vec3> r;
            for (int k = 0; k <= 32; k++) r.push_back(b.surface(b.frames[0].x + t * b.length(), 2 * pi * (k % 32) / 32));
            g.push_back(r);
        }
        skin(g, false);
    }
    std::memcpy(&s[80], &count, 4);
    return s;
}

}  // namespace foiley
