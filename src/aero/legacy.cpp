// Project archives of xflr5 (.xfl) and flow5 (.fl5): foils, aircraft and the definitions of the plane polars.
// Both are Qt data streams: big-endian, every float as a double, strings as a byte count and UTF-16. Nothing in them can
// be skipped by length, so every object in front of a wanted one is walked field by field, in the order of
// MainFrame::serializeProjectXFL (xflr5 6.61) and FileIO::serializeProjectFl5 (flow5 7.5).
#include <bit>
#include <ranges>

#include "aero/study.hpp"

namespace foiley {
namespace {

using Triangles = std::vector<std::array<Vec3, 3>>;

struct Archive {
    std::string_view b;
    size_t p = 0;

    [[noreturn]] void fail(const std::string& why) const { throw Error(fmt("the file is damaged or of an unknown version: byte %d: ", int(p)) + why); }
    const char* take(size_t n) {
        if (n > b.size() - p) fail("unexpected end");
        p += n;
        return b.data() + p - n;
    }
    uint64_t bits(size_t n) {
        const char* c = take(n);
        uint64_t v = 0;
        for (size_t i = 0; i < n; i++) v = v << 8 | uint8_t(c[i]);
        return v;
    }
    int i() { return int(uint32_t(bits(4))); }
    bool flag() { return bits(1) != 0; }
    double d() { return std::bit_cast<double>(bits(8)); }
    Vec3 v() {
        const double x = d(), y = d();
        return {x, y, d()};
    }
    std::string s() {
        const uint32_t n = uint32_t(bits(4));
        if (n == 0xFFFFFFFF) return {};
        if (n % 2) fail("a bad text length");
        const char* c = take(n);
        std::string out;
        auto unit = [&](size_t k) { return uint32_t(uint8_t(c[k])) << 8 | uint8_t(c[k + 1]); };
        for (size_t k = 0; k < n; k += 2) {
            uint32_t u = unit(k);
            if (u >= 0xD800 && u < 0xDC00 && k + 3 < n) u = 0x10000 + ((u - 0xD800) << 10) + (unit(k += 2) - 0xDC00);
            if (u < 0x80) out += char(u);
            else if (u < 0x800) out += char(0xC0 | u >> 6), out += char(0x80 | (u & 63));
            else if (u < 0x10000) out += char(0xE0 | u >> 12), out += char(0x80 | (u >> 6 & 63)), out += char(0x80 | (u & 63));
            else out += char(0xF0 | (u >> 18 & 7)), out += char(0x80 | (u >> 12 & 63)), out += char(0x80 | (u >> 6 & 63)), out += char(0x80 | (u & 63));
        }
        return trim(out);
    }
    /// A count of things that take at least `size` bytes each; a negative one means none.
    size_t count(size_t size) {
        const int n = i();
        if (n > 0 && size_t(n) > (b.size() - p) / std::max<size_t>(size, 1)) fail(fmt("a count of %d", n));
        return n > 0 ? size_t(n) : 0;
    }
    int version(int lo, int hi) {
        const int n = i();
        if (n < lo || n > hi) p -= 4, fail(fmt("version %d where %d to %d was expected", n, lo, hi));
        return n;
    }
    /// Passes over fields: numbers repeat the letter after them. i integer, d double, b flag, v vector, c colour, s text,
    /// S spare integers and doubles, X and F the line styles of xflr5 and flow5.
    void skip(const char* spec) {
        for (; *spec; spec++) {
            size_t n = 0;
            for (; *spec >= '0' && *spec <= '9'; spec++) n = 10 * n + size_t(*spec - '0');
            for (n = std::max<size_t>(n, 1); n--;) switch (*spec) {
                    case 'i': take(4); break;
                    case 'd': take(8); break;
                    case 'b': take(1); break;
                    case 'v': take(24); break;
                    case 'c': take(11); break;
                    case 's': s(); break;
                    case 'S': take(4 * count(4)), take(8 * count(8)); break;
                    case 'X': skip("3icb"); break;
                    case 'F': skip(i() >= 500001 ? "3icbs" : "2icbs"); break;
                    default: break;
                }
        }
    }
    void skip(size_t n, const char* spec) {
        while (n--) skip(spec);
    }
    std::vector<PointMass> masses(Vec3 origin = {}) {
        std::vector<PointMass> out(count(36));
        for (auto& m : out) m.mass = d(), m.position = v() + origin, m.tag = s();
        return out;
    }
};

/// A plane polar's definition.
struct Definition {
    std::string plane, name;
    int type = 1;
    double speed = 0, alpha = 0, beta = 0, height = 0, rho = 0, mass = 0, cda = 0;
    bool viscous = true, ground = false, own_inertia = false, bodies = true;
    Vec3 cog;
    size_t points = 0;
};

struct Import {
    Project out;

    void note(std::string s) { out.notes.push_back(std::move(s)); }

    void foil(std::string name, Archive& a, double le, bool te_flap, double te, double xh, double yh) {
        Foil f;
        f.name = name.empty() ? fmt("Foil %d", int(out.foils.size()) + 1) : name;
        for (size_t n = a.count(16); n--;) f.x.push_back(a.d()), f.y.push_back(a.d());
        if (te_flap) f.hinge = {{xh, yh}};
        try {
            f.check();
        } catch (const std::exception& e) {
            return note("airfoil left out: " + std::string(e.what()));
        }
        if ((te_flap && std::abs(te) > 1e-6) || std::abs(le) > 1e-6)
            note("airfoil '" + f.name + "' was saved with its flap " + fmt("at %.4g degrees", te_flap ? te : le) + "; it comes in undeflected");
        out.foils[f.name] = std::move(f);
    }

    void body(Plane& p, std::string name, Vec3 position, std::vector<std::vector<Vec3>> frames, int du, int dv, double mass) {
        if (name.empty()) name = "Fuselage";
        try {
            p.bodies.push_back(Body::from_nurbs(name, position, std::move(frames), du, dv)), p.bodies.back().mass = mass;
        } catch (const std::exception& e) {
            note("'" + p.name + "': body left out: " + e.what());
        }
    }

    void plane(Plane p) {
        std::erase_if(p.wings, [&](auto& w) {
            if (w.sections.size() < 2) note("'" + p.name + "': wing '" + w.name + "' has fewer than two sections and is left out");
            return w.sections.size() < 2;
        });
        if (p.name.empty()) p.name = "Imported plane";
        if (p.wings.empty()) return note("plane '" + p.name + "' has no wing and is left out");
        out.planes.push_back(std::move(p));
    }

    void study(const Definition& d) {
        auto owner = std::ranges::find(out.planes, d.plane, &Plane::name);
        const std::string id = "plane polar '" + d.name + "' of '" + d.plane + "'";
        if (owner == out.planes.end()) return note(id + " is left out: its plane is not in the file");
        Study s;
        s.name = d.name.empty() ? "Study" : d.name, s.plane = d.plane;
        if (std::ranges::contains(out.studies, s.name, &Study::name)) s.name += " (" + d.plane + ")";
        for (int k = 2; std::ranges::contains(out.studies, s.name, &Study::name); k++) s.name = d.name + fmt(" (%d)", k);
        if (d.speed > 0 && std::isfinite(d.speed)) s.state.speed = d.speed;
        s.state.alpha = d.alpha, s.state.beta = d.beta;
        s.aero.viscous = d.viscous, s.aero.height = d.ground ? std::max(d.height, 0.0) : 0, s.aero.extra_cda = d.cda;
        if (d.own_inertia) s.mass = d.mass, s.cog = d.cog;
        switch (d.type) {
            case 1: break;
            case 2:
            case 3: s.level = true; break;
            case 4: s.vary = Vary::Speed, s.values = range(8, 24, 1); break;
            case 5: s.vary = Vary::Beta, s.values = range(-10, 10, 1); break;
            case 7: s.level = s.stability = true; break;
            default: note(id + fmt(": type %d becomes a sweep of the angle of attack", d.type));
        }
        // the air is stored as a density; a study wants the altitude that has it
        if (d.rho > 0.1 && d.rho < 1.224) {
            double lo = 0, hi = 20000;
            for (int k = 0; k < 40; k++) (atmosphere(0.5 * (lo + hi)).rho > d.rho ? lo : hi) = 0.5 * (lo + hi);
            s.altitude = std::round(lo);
        } else if (d.rho >= 1.3) note(id + fmt(": the density of %.4g kg/m3 is replaced by air at sea level", d.rho));
        if (!d.bodies && !owner->bodies.empty()) note(id + " leaves the fuselage out; the study includes it");
        out.studies.push_back(std::move(s));
    }

    Project finish(const char* what) {
        size_t points = 0;
        for (auto& w : out.planes)
            for (auto& x : w.wings)
                for (size_t k = 0; k < x.sections.size(); k++)
                    for (bool port : {false, true}) {
                        const std::string n = x.foil(k, port);
                        if (out.foils.contains(n)) continue;
                        try {
                            Foil f = Foil::naca(n);
                            f.name = n, out.foils[n] = f, note("airfoil '" + n + "' is not in the file and was generated from its name");
                        } catch (const std::exception&) {
                            if (points++ == 0) note("'" + w.name + "' uses the airfoil '" + n + "', which is not in the file");
                        }
                    }
        out.controls_from_hinges();
        if (!out.planes.empty()) out.name = out.planes[0].name;
        note(std::string(what) + fmt(" project: %d airfoils, %d planes, %d studies. Computed results are not read: run the studies.", int(out.foils.size()), int(out.planes.size()), int(out.studies.size())));
        return std::move(out);
    }
};

WingKind kind(int k) { return k == 0 ? WingKind::Main : k == 2 ? WingKind::Elevator : k == 3 ? WingKind::Fin : WingKind::Other; }

Section section(Archive& a) {
    Section s;
    s.foil = a.s(), s.foil_left = a.s();
    if (s.foil_left == s.foil) s.foil_left.clear();
    s.chord = a.d(), s.y = a.d(), s.offset = a.d(), s.dihedral = a.d(), s.twist = a.d();
    a.skip("4i");  // panels and their distribution
    return s;
}

// ---- xflr5 -----------------------------------------------------------------------------------------------------------

struct Xfl : Import {
    Archive a;

    void foil() {
        const int f = a.version(100000, 110000);
        std::string name = a.s();
        a.skip("s"), a.skip(f < 100007 ? "2icbb" : "X"), a.skip("b");
        const bool le = a.flag(), te = a.flag();
        const double leading = a.d();
        a.skip("2d");
        const double angle = a.d(), xh = a.d(), yh = a.d();
        Import::foil(name, a, le ? leading : 0, te, angle, xh / 100, yh / 100);
    }

    Definition polar() {
        const int f = a.version(200000, 205000);
        Definition d;
        d.plane = a.s(), d.name = a.s();
        a.skip("3d"), a.skip(f < 200014 ? "2ic2b" : "X"), a.skip("i");
        d.type = a.i(), a.skip("4b");  // method; VLM1, thin, tilted, boundary condition
        d.viscous = a.flag(), d.bodies = !a.flag(), d.ground = a.flag(), d.height = a.d(), d.rho = a.d(), a.skip("di");
        d.own_inertia = !a.flag(), d.mass = a.d(), d.cog = a.v(), a.skip("4d");
        a.skip(a.count(8), "d"), a.skip("i2d");  // control gains, wake
        d.speed = a.d(), d.alpha = a.d(), d.beta = a.d();
        a.skip(d.points = a.count(36 * 8), "36d"), a.skip("20i35d");
        double area[4], cd[4];
        for (double& x : area) x = a.d();
        for (double& x : cd) x = a.d();
        for (int k = 0; k < 4 && f >= 200013; k++) d.cda += area[k] * cd[k];
        a.skip("7d");
        return d;
    }

    struct Raw {
        Wing w;
        int version = 0, type[2] = {};
    };
    Raw wing() {
        Raw r;
        r.version = a.version(100000, 100003), r.w.name = a.s(), a.skip("scb");
        for (size_t n = a.count(64); n--;) r.w.sections.push_back(section(a));
        r.w.mass = a.d(), r.w.point_masses = a.masses();
        a.skip("18i"), r.type[0] = a.i(), r.type[1] = a.i(), a.skip("50d");
        return r;
    }

    void body(Plane& p, Vec3 position, const std::string& fallback) {
        a.version(100000, 200000);
        std::string name = a.s();
        a.skip("sc");
        const bool flat = a.i() == 1;
        a.skip("3id"), a.skip(a.count(4), "i");
        std::vector<std::vector<Vec3>> frames;
        for (size_t n = a.count(16); n--;) {
            a.skip("i");
            const double x = a.d();
            a.version(1000, 1100);
            auto& f = frames.emplace_back(a.count(24));
            for (Vec3& q : f) q = a.v(), q.x = x;
        }
        const double mass = a.d();
        for (auto& m : a.masses(position)) p.point_masses.push_back(m);
        a.skip("18i");
        const int du = a.i(), dv = a.i();
        a.skip("50d");
        Import::body(p, name.empty() ? fallback : name, position, std::move(frames), flat ? 1 : du, flat ? 1 : dv, mass);
    }

    void plane() {
        const int f = a.version(100001, 110000);
        Plane p;
        p.name = a.s(), p.description = a.s();
        if (f >= 100002) a.skip("F");
        std::vector<Raw> w;
        for (int k = 0; k < 4; k++) w.push_back(wing());
        const bool second = a.flag(), stabiliser = a.flag(), fin = a.flag(), doubled = a.flag(), symmetric = a.flag();
        a.skip("b");
        for (Raw& r : w) {
            auto sane = [](double x) { return !std::isfinite(x) || std::abs(x) < 1e-6 || std::abs(x) > 1000 ? 0 : x; };
            const Vec3 q = a.v();
            r.w.position = {sane(q.x), sane(q.y), sane(q.z)}, r.w.ry = sane(a.d());
        }
        const bool has_body = a.flag();
        const double bx = a.d(), bz = a.d();
        Plane bodies;
        bodies.name = p.name;
        if (has_body) {
            const std::string name = a.s();
            body(bodies, {bx, 0, bz}, name);
        }
        p.point_masses = a.masses(), p.bodies = bodies.bodies;
        p.point_masses.insert(p.point_masses.end(), bodies.point_masses.begin(), bodies.point_masses.end());
        a.skip("20i50d");
        const bool present[] = {true, second, stabiliser, fin};
        const char* names[] = {"Main wing", "Second wing", "Elevator", "Fin"};
        for (int k = 0; k < 4; k++) {
            if (!present[k]) continue;
            Wing& x = w[size_t(k)].w;
            const int own = w[size_t(k)].type[w[size_t(k)].version >= 100002 ? 0 : 1];
            x.kind = f >= 100003 && own >= 0 && own <= 4 ? kind(own) : kind(k);
            if (x.name.empty()) x.name = names[k];
            if (x.kind == WingKind::Fin && x.sections.size() > 1) p.add_fin(x, doubled, symmetric);
            else p.wings.push_back(x);
        }
        Import::plane(std::move(p));
    }

    void wing_result() {
        a.skip("i2sib");
        const size_t n = a.count(22 * 8);
        a.skip("3i21d"), a.skip(n, "22d"), a.skip(a.count(8), "d"), a.skip("20i50d");
    }
    void plane_result() {
        const int f = a.version(200000, 200100);
        a.skip("2s"), a.skip(f < 200002 ? "2ic2b" : "X"), a.skip("4bi");
        const int method = a.i();
        const size_t panels = a.count(0);
        a.skip("i5d");
        if (method != 1) a.take(panels * 24);
        for (int k = 0; k < 4; k++)
            if (a.i()) wing_result();
        a.skip("32di127d20i50d");
    }

    Project read() {
        if (a.version(200001, 210000) == 200001) a.skip("6i2i9d2b");
        else a.skip("6i"), polar();
        for (size_t n = a.count(1); n--;) plane();
        for (size_t n = a.count(1); n--;) study(polar());
        for (size_t n = a.count(1); n--;) plane_result();
        for (size_t n = a.count(1); n--;) foil();
        return finish("xflr5");
    }
};

// ---- flow5 -----------------------------------------------------------------------------------------------------------

struct Fl5 : Import {
    Archive a;

    void foil() {
        const int f = a.version(500000, 550000);
        std::string name = a.s();
        a.skip("s3ic2b");
        const bool le = a.flag(), te = a.flag();
        const double leading = a.d();
        a.skip("2d");
        const double angle = a.d(), xh = a.d(), yh = a.d();
        if (f >= 500753) a.skip("di");
        const bool baked = f >= 500750;  // later versions store the turned shape itself
        Import::foil(name, a, le && !baked ? leading : 0, te, baked ? 0 : angle, xh, yh);
    }
    void foil_polar() {
        const int f = a.version(500000, 501000);
        a.skip("2sF4i"), a.skip(f < 500750 ? "4d" : "d"), a.skip("5d"), a.skip(a.count(16), "2d"), a.skip("i"), a.skip(a.count(128), "16d");
        a.skip(a.count(4), "i"), a.skip(a.i() > 0 ? "d" : "");
    }
    void boundary_layer() {
        a.skip("5ib8d");
        const size_t n = a.count(0), m = a.count(0);
        if (m && n > a.b.size() / m) a.fail("a bad count");
        a.take(8 * n * m), a.skip("S");
    }
    void foil_result() {
        const int f = a.version(500000, 550000);
        a.skip("2sFi3d"), a.skip(f >= 500750 ? "d" : ""), a.skip("2b10d");
        if (f >= 500003) a.skip(a.count(37), "ib4d");
        const size_t n = a.count(16);
        a.skip(n, f >= 500002 ? "4d" : "2d");
        if (f >= 500004) {
            a.skip("3i");
            const size_t d1 = size_t(std::max(a.i(), -1) + 1), d2 = size_t(std::max(a.i(), 0)), d3 = size_t(std::max(a.i(), 0));
            a.take(16 * (d1 + d2 + d3)), a.skip("S");
        } else boundary_layer(), boundary_layer();
        a.skip("S");
    }
    void spline() { a.version(500001, 500001), a.skip("Fbi"), a.skip(a.count(16), "2d"), a.skip(a.count(8), "d"), a.skip("2bd2iS"); }
    void bspline() { spline(), a.skip("3i"); }

    std::vector<double> angles() {
        a.skip("is");
        std::vector<double> v(a.count(8));
        for (double& x : v) x = a.d();
        return v;
    }
    void ranges() { a.skip(a.count(20), "s2d"); }
    void forces() { a.skip(a.version(500000, 510000) >= 500750 ? "27d" : "24d"); }

    /// Plane polars of flow5 before 7.5 are passed over.
    void old_polar() {
        const int f = a.version(500001, 500100);
        a.skip("sFi4bi"), a.skip(a.count(20), "s2d"), a.skip("b"), a.skip(f >= 500029 ? "b" : ""), a.skip("6db10d2b3d2i2di");
        const int extra = a.i();
        a.skip(size_t(std::clamp(extra, 0, 2)), "i");
        for (int k = 2; k < extra; k++) k = std::min(a.i(), 1 << 20);  // as flow5 reads it: into the loop's own counter
        const int more = a.i();
        a.skip(more >= 4 ? "4d" : more >= 2 ? "2d" : "");
        a.skip(f >= 500015 ? "d" : ""), a.skip(f >= 500016 ? "d" : ""), a.skip(f >= 500019 ? "i" : "");
        a.skip("s2dbi3d");
        if (f >= 500021)
            for (size_t n = a.count(12); n--;) angles();
        for (size_t n = a.count(4); n--;) a.skip(a.count(8), f >= 500007 ? "2d" : "d");
        a.skip("7di");
        for (size_t n = a.count(4); n--;) ranges();
        if (f >= 500002) ranges();
        if (f >= 500003)
            for (size_t n = a.count(4); n--;) ranges();
        ranges(), ranges(), a.skip(f >= 500004 ? "3i" : "2i");
        const size_t spare = size_t(std::clamp(a.i(), 0, 10000));
        for (size_t n = a.count(8); n--;) {
            if (f < 500022) a.skip("18d");
            else forces();
            a.skip("22d"), a.take(8 * spare);
        }
        if (f >= 500017) a.skip("b"), bspline();
        a.skip(size_t(std::clamp(a.i(), 0, 2)), "i"), a.skip(a.i() >= 1 ? "d" : "");
    }

    Definition polar(std::map<std::string, std::vector<std::vector<double>>>* flaps = nullptr) {
        a.version(500750, 501000);
        Definition d;
        d.name = a.s(), a.skip("Fi2b");  // method, Trefftz drag, boundary condition
        d.bodies = !a.flag(), d.type = a.i();
        for (size_t n = a.count(20); n--;) {
            a.skip("s");
            const double area = a.d();
            d.cda += area * a.d();
        }
        d.ground = a.flag(), a.skip("b"), d.height = a.d(), a.skip("d"), d.rho = a.d(), a.skip("d"), d.beta = a.d(), a.skip("d");
        d.own_inertia = !a.flag(), d.mass = a.d(), d.cog = a.v(), a.skip("6d");
        d.viscous = a.flag(), a.skip("b3dbi2db4di10b20i20d");
        d.plane = a.s(), d.speed = a.d(), d.alpha = a.d(), a.skip("2bi3d");
        std::vector<std::vector<double>> set;
        for (size_t n = a.count(12); n--;) set.push_back(angles());
        if (flaps) (*flaps)[d.plane + "/" + d.name] = set;
        for (size_t n = a.count(12); n--;) angles();
        a.skip("b");
        for (size_t n = a.count(4); n--;) ranges();
        ranges(), ranges(), a.skip("2bi");
        const size_t spare = size_t(std::clamp(a.i(), 0, 10000));
        d.points = a.count(8);
        for (size_t n = d.points; n--;) forces(), a.skip("23d"), a.take(8 * spare);
        a.skip("b"), bspline(), a.skip("2bd10b20i20d");
        return d;
    }

    struct Part {
        std::string name;
        double mass = 0;
        std::vector<PointMass> masses;
    };
    void inertia(Part& p, Vec3 origin = {}) { a.version(500001, 500001), p.mass = a.d(), a.skip("9d"), p.masses = a.masses(origin), a.skip("S"); }
    Part part() {
        const int f = a.version(500000, 501000);
        Part p;
        p.name = a.s(), a.skip("sF"), inertia(p), a.skip(f >= 500002 ? "2b" : "b"), a.skip(f >= 500754 ? "2di2di" : ""), a.skip("S");
        return p;
    }

    Wing wing() {
        const Part q = part();
        Wing w;
        a.version(500001, 500002), a.skip("b");
        for (size_t n = a.count(60); n--;) {
            a.version(500001, 500001);
            w.sections.push_back(section(a));
            const size_t spare = a.count(12);
            a.take(12 * spare);
        }
        const bool two = a.flag();
        a.skip("2b"), w.kind = kind(a.i()), w.position = a.v();
        const Vec3 r = a.v();
        w.rx = r.x, w.ry = r.y, w.rz = r.z;
        a.skip("S");
        static const char* names[] = {"Main wing", "Elevator", "Fin", "Wing"};
        w.name = q.name.empty() ? names[int(w.kind)] : q.name, w.mass = q.mass, w.point_masses = q.masses;
        if (!two && w.sections.size() > 1) w.make_left_half();
        return w;
    }

    void fuselage(Plane& p) {
        const int type = a.i();
        if (type < 100001 || type > 100006) a.fail(fmt("a fuselage of type %d", type));
        Part q = part();
        const int f = a.version(500001, 500003);
        const Vec3 at = a.v(), turn = a.v();
        if (turn.norm() > 1e-9) note("'" + p.name + "': the rotation of the body '" + q.name + "' is left out");
        a.skip(f >= 500002 ? "ib6d4i" : ""), a.skip(f >= 500003 ? "d" : ""), a.skip("2i");
        std::vector<std::vector<Vec3>> frames;
        Triangles tris;
        int du = 3, dv = 3;
        if (type == 100002) a.version(500001, 500100), a.skip(a.count(4), "s"), a.skip("S");  // CAD shapes: the mesh below stands for them
        else if (type == 100003) {
            a.version(500001, 500010);
            tris.resize(a.count(72));
            for (auto& t : tris)
                for (Vec3& x : t) x = a.v();
            a.skip("S");
        } else {
            a.version(500001, 500001);
            const bool flat = a.i() == 1;
            a.version(500001, 500001), a.skip("c"), du = a.i(), dv = a.i(), a.skip("4d");
            const int axis = a.i();
            a.skip("2i");
            for (size_t n = a.count(48); n--;) {
                a.version(500001, 500001);
                const Vec3 o = a.v();
                a.skip("d");
                auto& g = frames.emplace_back(a.count(24));
                for (Vec3& x : g) x = a.v(), x.x = axis == 1 ? o.y : axis == 2 ? o.z : o.x;
                a.skip("S");
            }
            a.skip("S2i"), a.skip(frames.empty() ? 0 : frames[0].size(), "i"), a.skip(frames.size(), "i"), a.skip("S");
            if (flat) du = dv = 1;
        }
        a.skip("i");
        Triangles mesh(a.count(73));
        for (auto& t : mesh) {
            for (Vec3& x : t) x = a.v();
            a.skip("b");
        }
        a.skip("S");
        for (PointMass m : q.masses) m.position += at, p.point_masses.push_back(m);
        if (!frames.empty()) return body(p, q.name, at, std::move(frames), du, dv, q.mass);
        try {
            Body b = Body::from_points(q.name.empty() ? "Fuselage" : q.name, tris.size() < 4 ? mesh : tris);
            b.position += at, b.mass = q.mass, p.bodies.push_back(b);
        } catch (const std::exception&) {
            note("'" + p.name + "': the body '" + q.name + "' has no usable surface and is left out");
        }
    }

    void plane() {
        const int f = a.version(500000, 500010);
        const size_t wings = a.count(100);
        Plane p;
        p.name = a.s(), p.description = a.s(), a.skip("3ic");
        for (size_t n = wings; n--;) p.wings.push_back(wing());
        for (size_t n = a.count(100); n--;) fuselage(p);
        Part own;
        if (f >= 500002) a.skip("b"), inertia(own);
        else own.masses = a.masses();
        p.point_masses.insert(p.point_masses.end(), own.masses.begin(), own.masses.end());
        a.skip("S");
        Import::plane(std::move(p));
    }

    void surface_plane() {  // an aircraft made of triangles only
        const int f = a.version(500000, 500100);
        const std::string name = a.s();
        a.skip(f >= 500004 ? "sc" : "s");
        Part none;
        if (f < 500002) a.skip("3ic");
        else a.skip("Fb7d"), inertia(none);
        if (f <= 500002) a.skip(a.count(72), "9d"), a.skip("S");
        else {
            const int g = a.i();
            for (size_t n = a.count(61); n--;) a.skip("i6db"), a.skip(a.count(4), "i"), a.skip(a.count(4), "i");
            a.skip(a.count(34), g >= 500002 ? "7i2b2i" : "7i2bi");
            if (f >= 500005) a.version(500001, 500010), a.skip(a.count(72), "9d");
            a.skip("2i");
        }
        note("plane '" + name + "' is a triangulated surface without wings and is left out");
    }

    Project read() {
        const int f = a.version(500001, 501000);
        foil_polar();
        if (f <= 500006) old_polar();
        else polar();
        if (f >= 500002) a.skip("s");
        if (f >= 500003) a.version(500000, 510000), a.skip("F"), bspline(), bspline(), a.skip("5bS"), bspline(), bspline();
        if (f >= 500006) bspline(), spline(), a.skip("S");
        a.skip(a.count(4), "i");
        if (f >= 500002) a.skip(a.count(8), "d");
        if (f >= 500750) a.skip("i");
        for (size_t n = a.count(1); n--;) foil();
        for (size_t n = a.count(1); n--;) foil_polar();
        for (size_t n = a.count(1); n--;) a.skip("i"), foil_result();
        for (size_t n = a.count(1); n--;) {
            const int type = f >= 500004 ? a.i() : 0;
            if (type == 0) plane();
            else if (type == 1) surface_plane();
            else a.fail(fmt("a plane of type %d", type));
        }
        // the aircraft are what matters: polars that cannot be read are only reported
        if (a.p < a.b.size()) try {
                const size_t n = a.count(1);
                if (f < 500750 && n) note(fmt("%d plane polars of an early flow5 version are left out", int(n)));
                else read_polars(n);
            } catch (const Error& e) {
                note(std::string("plane polars are left out: ") + e.what());
            }
        return finish("flow5");
    }
    void read_polars(size_t n) {
        while (n--) {
            std::map<std::string, std::vector<std::vector<double>>> flaps;
            study(polar(&flaps));
            for (auto& [id, wings] : flaps)
                for (auto& w : wings)
                    if (std::ranges::any_of(w, [](double x) { return x != 0; })) {
                        note("plane polar '" + id + "' has preset flap angles; set them as control angles of the study");
                        break;
                    }
        }
    }
};

}  // namespace

Project read_xfl(std::string_view bytes) {
    Xfl x;
    x.a.b = bytes;
    return x.read();
}
Project read_fl5(std::string_view bytes) {
    Fl5 x;
    x.a.b = bytes;
    return x.read();
}

}  // namespace foiley
