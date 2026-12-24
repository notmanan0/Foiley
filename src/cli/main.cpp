// The foiley command line.
#include "aero/rotor.hpp"
#include "aero/study.hpp"

#include <chrono>
#include <cstdio>
#include <filesystem>

using namespace foiley;

#ifdef FOILEY_STUDIO
int studio(const std::string& file, const std::string& shot, int page);
#endif

namespace {

constexpr const char* help = R"(Foiley - airfoils, wings and aircraft

foiley foil info FOIL...                       geometry of airfoils
foiley foil polar FOIL... --re LIST            viscous polars; every foil at every Reynolds number, in parallel
    --alpha RANGE | --cl RANGE | --re-sweep RANGE --at-alpha A | --flap-sweep RANGE --at-alpha A --hinge X
    --mach M --ncrit N --xtr TOP,BOTTOM --type 1|2|3 --inviscid --panels N -o FILE.csv|FILE.pol|DIRECTORY
foiley foil point FOIL --alpha A | --cl C      one condition with pressures and boundary layer (-o FILE.csv)
foiley foil edit FOIL -o FILE.dat              --flap X,DEG  --thickness T  --camber C  --te-gap G  --nose-radius K
                                               --high-points XT,XC  --blend FOIL,SHARE  --normalize
foiley foil gen cst|parsec|kt -o FILE.dat      --upper LIST --lower LIST | --set LIST | --x --y --te-angle
foiley foil fit FOIL --order N                 weights of the class-shape form
foiley foil optimize FOIL --point P... -o FILE least drag at the points; P is CL@RE[:WEIGHT] or aALPHA@RE[:WEIGHT]
    --thickness MIN  --spar X,MIN  --cm MIN  --cl-max MIN  --order N  --generations N  --ncrit N
foiley foil inverse FOIL --alpha A --segment upper|lower,X0,X1 --scale K -o FILE   prescribe the surface speed

foiley plane info FILE                         dimensions, masses and tail volumes
foiley plane run FILE                          one study; FILE is a .foiley project or an xflr5 plane .xml
    --plane NAME  --alpha RANGE | --beta RANGE | --speed-sweep RANGE | --sweep CONTROL=RANGE
    --speed V  --at-alpha A  --at-beta B  --set CONTROL=DEG,...  --level  --trim CONTROL  --stability
    --inviscid  --ncrit N  --altitude H  --height H  --mass M  --cog X,Y,Z  --extra-cda A  --strips N  --chordwise N
    --technology K    of the sections in Korn's relation for shock drag: 0.90, supercritical 0.95, 0 leaves shocks out
    --power-balance   the throttle makes the thrust equal to the drag    --throttle T   share of the propellers' rpm or thrust
    --surface  --pressures FILE.csv|FILE.vtk    panels on the real surface instead of a vortex lattice, and their pressures
    --seal SHARE      with --surface: closes gaps up to this share of the chord between a wing's end and another part (0.03)
    --strips-out FILE.csv  --respond CONTROL=DEG[:HOLD]  --json FILE  -o FILE.csv
foiley plane fly FILE --speed V                flies the aircraft from trimmed level flight; -o FILE.csv has the path
    --input CONTROL=DEG[@START][:HOLD] ...  --duration T   and the options of plane run; the control may be the throttle
foiley plane set FILE [-o PROJECT]             changes the aircraft; run and fly take the same options without saving them
    --flap CONTROL=plain|split|slotted|fowler   --stiffness WING=EI,GJ[,EI,GJ at the tip]  in N m2   --elastic-axis WING=X
    --propeller FILE.json --at X,Y,Z --rpm N    a propeller of 'prop design'   --tilt PITCH,YAW  of its thrust line
foiley plane fuselage FILE STL --scale K --mass M --at X,Y,Z -o PROJECT   adds a body from an STL surface
foiley plane export FILE --avl FILE --stl FILE
foiley prop design --thrust N | --power W      --diameter D --speed V --rpm N --blades B --foil FOIL --cl ROOT,TIP -o FILE.json
foiley prop run FILE.json --speed RANGE --rpm N | --motor KV,OHM,AMP0,VOLT[,GEAR] --throttle T   -o FILE.csv

foiley new FILE.foiley                         a project with an example aircraft
foiley convert FILE OUT.foiley                 older projects, xflr5 .xfl, flow5 .fl5 and plane .xml
foiley run PROJECT [STUDY...] [-o DIRECTORY]   the studies stored in a project
foiley studio [PROJECT]                        the desktop application (--shot FILE.bmp --page 0..6 writes a picture)

FOIL is a NACA designation ("2412", "23012", "0012-64", "64(2)-415", "2412 closed TE") or a coordinate file.
RANGE is FROM:TO:STEP or a comma-separated list. --threads N limits the processor cores.
)";

/// Command-line options, taken by name; whatever is left over is positional or an error.
class Args {
    std::vector<std::string> v;
    int next(const std::string& name) {
        for (size_t i = 0; i < v.size(); i++)
            if (v[i] == name || v[i].starts_with(name + "=")) return int(i);
        return -1;
    }

public:
    explicit Args(std::vector<std::string> a) : v(std::move(a)) {}
    bool flag(const std::string& name) {
        int i = next(name);
        if (i >= 0) v.erase(v.begin() + i);
        return i >= 0;
    }
    std::optional<std::string> text(const std::string& name) {
        int i = next(name);
        if (i < 0) return {};
        size_t eq = v[size_t(i)].size() > name.size() ? name.size() + 1 : 0;
        std::string r;
        if (eq) r = v[size_t(i)].substr(eq);
        else if (size_t(i) + 1 < v.size()) r = v[size_t(i) + 1];
        else throw Error(name + " needs a value");
        v.erase(v.begin() + i, v.begin() + i + (eq ? 1 : 2));
        return r;
    }
    static double number(const std::string& s, const std::string& what) {
        char* end = nullptr;
        double x = std::strtod(s.c_str(), &end);
        if (s.empty() || *end || !std::isfinite(x)) throw Error(what + ": '" + s + "' is not a number");
        return x;
    }
    static Vec list(const std::string& s, const std::string& what) {
        Vec r;
        auto c = split(s, ":");
        if (c.size() == 3 || c.size() == 2) return range(number(c[0], what), number(c[1], what), c.size() == 3 ? number(c[2], what) : 1);
        for (auto& x : split(s, ",")) r.push_back(number(x, what));
        if (r.empty()) throw Error(what + " needs numbers");
        return r;
    }
    double num(const std::string& name, double d) {
        auto t = text(name);
        return t ? number(*t, name) : d;
    }
    std::optional<Vec> nums(const std::string& name, size_t count = 0) {
        auto t = text(name);
        if (!t) return {};
        Vec r = list(*t, name);
        if (count && r.size() != count) throw Error(fmt("%s needs %d numbers", name.c_str(), int(count)));
        return r;
    }
    /// Everything that is left; call it after every option has been taken.
    std::vector<std::string> rest(size_t least = 0) {
        for (auto& s : v)
            if (s.size() > 1 && s[0] == '-' && !std::isdigit(static_cast<unsigned char>(s[1])) && s[1] != '.') throw Error("unknown option " + s);
        if (v.size() < least) throw Error("too few arguments; 'foiley help' shows the usage");
        return v;
    }
};

std::string stem(const std::string& s) {
    std::string r;
    for (char c : s) r += std::isalnum(static_cast<unsigned char>(c)) || c == '-' || c == '.' ? c : '_';
    return r;
}
void output(const std::optional<std::string>& path, const std::string& text) {
    if (!path) return void(std::fputs(text.c_str(), stdout));
    write_file(*path, text);
    std::printf("wrote %s\n", path->c_str());
}
void print_log(const Progress& p) {
    for (auto& w : p.take_log()) std::fprintf(stderr, "note: %s\n", w.c_str());
}
std::pair<std::string, std::string> assignment(const std::string& s) {
    size_t e = s.find('=');
    if (e == s.npos) throw Error("'" + s + "' should read NAME=VALUE");
    return {s.substr(0, e), s.substr(e + 1)};
}
FlowConditions flow_options(Args& a) {
    FlowConditions c;
    c.mach = a.num("--mach", 0), c.ncrit = a.num("--ncrit", 9), c.max_iter = int(a.num("--iter", 100));
    if (auto x = a.nums("--xtr", 2)) c.xtr_top = (*x)[0], c.xtr_bot = (*x)[1];
    c.viscous = !a.flag("--inviscid");
    return c;
}

// ---- airfoils ------------------------------------------------------------------------------------------------------

void foil_polar(Args& a) {
    PolarSettings s;
    s.flow = flow_options(a);
    s.flow.re_type = int(a.num("--type", 1));
    if (s.flow.re_type < 1 || s.flow.re_type > 3) throw Error("--type is 1 (fixed Reynolds number), 2 (fixed lift) or 3 (rubber chord)");
    if (s.flow.re_type == 2) s.flow.mach_type = 2;
    s.paneling.panels = int(a.num("--panels", 160));
    s.alpha = a.num("--at-alpha", 0);
    if (auto h = a.num("--hinge", 0); h > 0) s.hinge.first = h;
    s.values = range(-6, 14, 0.5);
    for (auto [name, sweep] : {std::pair{"--alpha", Sweep::Alpha}, {"--cl", Sweep::Cl}, {"--re-sweep", Sweep::Re}, {"--flap-sweep", Sweep::Flap}})
        if (auto v = a.nums(name)) s.values = *v, s.sweep = sweep;
    Vec re = a.nums("--re").value_or(Vec{1e6});
    auto out = a.text("-o");
    std::vector<std::pair<Foil, double>> jobs;
    for (auto& n : a.rest(1))
        for (double r : re) jobs.emplace_back(Foil::find(n), r);
    std::vector<Polar> polars(jobs.size());
    Progress prog;
    parallel_for(jobs.size(), [&](size_t i) {
        PolarSettings t = s;
        t.flow.re = jobs[i].second;
        polars[i] = run_polar(jobs[i].first, t, prog);
    });
    const bool directory = out && (jobs.size() > 1 || std::filesystem::is_directory(*out));
    if (directory) std::filesystem::create_directories(*out);
    for (auto& p : polars) {
        const bool text = out && !directory && !lower(*out).ends_with(".csv");
        if (directory) output(*out + "/" + stem(p.foil + "_" + p.settings.label()) + ".csv", p.csv());
        else output(out, !out || text ? p.xfoil_text() : p.csv());
    }
    print_log(prog);
}

void foil_command(Args& a, const std::string& what) {
    if (what == "polar") return foil_polar(a);
    if (what == "info") {
        std::printf("%-24s %8s %6s %8s %6s %8s %8s %7s %8s\n", "airfoil", "t/c", "at", "camber", "at", "LE rad", "TE gap", "TE deg", "area");
        for (auto& n : a.rest(1)) {
            auto f = Foil::find(n);
            auto p = f.props();
            std::printf("%-24s %8.4f %6.3f %8.4f %6.3f %8.5f %8.5f %7.2f %8.5f\n", f.name.c_str(), p.thickness, p.x_thickness, p.camber, p.x_camber, p.le_radius, p.te_gap, p.te_angle, p.area);
        }
        return;
    }
    auto out = a.text("-o");
    if (what == "point") {
        PolarSettings s;
        s.flow = flow_options(a), s.flow.re = a.num("--re", 1e6);
        auto cl = a.text("--cl");
        double v = cl ? Args::number(*cl, "--cl") : a.num("--alpha", 0);
        auto d = run_point(Foil::find(a.rest(1)[0]), s, v, !cl);
        if (!d) throw Error("the boundary layer did not converge at this condition");
        auto& p = d->point;
        std::printf("alpha %.3f  CL %.4f  CD %.5f (pressure %.5f)  Cm %.4f  L/D %.1f  transition %.3f / %.3f  Cp min %.3f\n", p.alpha, p.cl, p.cd, p.cdp, p.cm, p.cd > 0 ? p.cl / p.cd : 0.0,
                    p.xtr_top, p.xtr_bot, p.cpmin);
        if (!out) return;
        std::string t = "x,y,cp,cp_inviscid\n";
        for (size_t i = 0; i < d->x.size(); i++) t += fmt("%.6f,%.6f,%.6f,%.6f\n", d->x[i], d->y[i], d->cp[i], d->cp_inviscid[i]);
        int k = 0;
        for (auto* b : {&d->top, &d->bottom, &d->wake}) {
            t += fmt("\n%s: x,ue,dstar,theta,h,cf,n\n", std::array{"upper", "lower", "wake"}[size_t(k++)]);
            for (size_t i = 0; i < b->x.size(); i++) t += fmt("%.6f,%.6f,%.7f,%.7f,%.4f,%.6f,%.4f\n", b->x[i], b->ue[i], b->dstar[i], b->theta[i], b->h[i], b->cf[i], b->n[i]);
        }
        return output(out, t);
    }
    if (what == "edit") {
        auto flap = a.nums("--flap", 2), high = a.nums("--high-points", 2);
        double t = a.num("--thickness", -1), c = a.num("--camber", -1), gap = a.num("--te-gap", -1), nose = a.num("--nose-radius", -1);
        auto blend = a.text("--blend"), name = a.text("--name");
        const bool norm = a.flag("--normalize");
        Foil f = Foil::find(a.rest(1)[0]);
        if (norm) f = f.normalized();
        if (blend) {
            auto b = split(*blend, ",");
            if (b.size() != 2) throw Error("--blend needs FOIL,SHARE");
            f = Foil::blend(f, Foil::find(b[0]), Args::number(b[1], "--blend"));
        }
        if (t >= 0 || c >= 0) {
            auto p = f.props();
            f = f.scaled(t >= 0 ? t / p.thickness : 1, c >= 0 && std::abs(p.camber) > 1e-9 ? c / p.camber : 1);
        }
        if (high) f = f.with_high_points((*high)[0], (*high)[1]);
        if (nose > 0) f = f.with_nose_radius(nose);
        if (gap >= 0) f = f.with_te_gap(gap);
        if (flap) f = f.flapped((*flap)[0], 0.5, (*flap)[1]);
        if (name) f.name = *name;
        return output(out, f.dat());
    }
    if (what == "gen") {
        auto upper = a.nums("--upper"), lower_ = a.nums("--lower"), set = a.nums("--set", 11);
        KarmanTrefftz k;
        k.x_center = a.num("--x", k.x_center), k.y_center = a.num("--y", k.y_center), k.te_angle = a.num("--te-angle", k.te_angle);
        double gap = a.num("--te-gap", 0);
        auto name = a.text("--name");
        std::string kind = a.rest(1)[0];
        if (kind == "cst") {
            if (!upper || !lower_) throw Error("cst needs --upper and --lower weights");
            return output(out, Cst{*upper, *lower_, gap / 2, -gap / 2}.foil(name.value_or("CST")).dat());
        }
        if (kind == "parsec") {
            Parsec p;
            if (set) {
                auto& v = *set;
                p = {v[0], v[1], v[2], v[3], v[4], v[5], v[6], v[7], v[8], v[9], v[10]};
            }
            return output(out, p.foil(name.value_or("PARSEC")).dat());
        }
        if (kind == "kt") return output(out, k.foil(name.value_or("Karman-Trefftz")).dat());
        return output(out, Foil::naca(kind).dat());
    }
    if (what == "fit") {
        int order = int(a.num("--order", 6));
        Cst c = Cst::fit(Foil::find(a.rest(1)[0]), order);
        return output(out, Json(Json::Object{{"upper", c.upper}, {"lower", c.lower}, {"te_upper", c.te_upper}, {"te_lower", c.te_lower}}).dump(1) + "\n");
    }
    if (what == "optimize") {
        OptimiseSettings s;
        while (auto p = a.text("--point")) {
            auto w = split(*p, "@:");
            if (w.size() < 2) throw Error("--point needs CL@RE, for example 0.5@5e5");
            DesignPoint d;
            d.by_alpha = w[0][0] == 'a';
            d.value = Args::number(w[0].substr(d.by_alpha), "--point"), d.re = Args::number(w[1], "--point");
            if (w.size() > 2) d.weight = Args::number(w[2], "--point");
            s.points.push_back(d);
        }
        if (s.points.empty()) s.points = {{}};
        s.flow = flow_options(a);
        s.order = int(a.num("--order", s.order)), s.generations = int(a.num("--generations", s.generations));
        s.min_thickness = a.num("--thickness", 0), s.min_cm = a.num("--cm", -1e9), s.min_cl_max = a.num("--cl-max", 0);
        if (auto x = a.nums("--spar", 2)) s.spar_x = (*x)[0], s.spar_thickness = (*x)[1];
        auto name = a.text("--name");
        auto r = optimise(Foil::find(a.rest(1)[0]), s, {}, [](const OptimiseResult& q) { std::fprintf(stderr, "\r%4d polars, drag %.2f %% of the start", q.evaluations, 100 * q.score / q.initial); });
        std::fprintf(stderr, "\n");
        if (name) r.foil.name = *name;
        return output(out, r.foil.dat());
    }
    if (what == "inverse") {
        double alpha = a.num("--alpha", 2), scale = a.num("--scale", 1);
        auto seg = split(a.text("--segment").value_or("upper,0.2,0.8"), ",");
        if (seg.size() != 3) throw Error("--segment needs upper|lower,FROM,TO");
        int side = seg[0] == "lower";
        double x0 = Args::number(seg[1], "--segment"), x1 = Args::number(seg[2], "--segment");
        Foil f = inverse_design(Foil::find(a.rest(1)[0]), alpha, [&](int s, double x, double q) {
            if (s != side || x <= x0 || x >= x1) return q;
            double r = std::sin(pi * (x - x0) / (x1 - x0));
            return q * (1 + (scale - 1) * std::min(1.0, 2 * r * r));
        });
        return output(out, f.dat());
    }
    throw Error("unknown command 'foil " + what + "'");
}

// ---- aircraft ------------------------------------------------------------------------------------------------------

void print_stability(const Stability& s, double mac) {
    std::printf("neutral point x %.4f m, static margin %.1f %% of %.4f m\n", s.neutral_point, 100 * s.static_margin, mac);
    int k = 0;
    for (auto& [n, v] : s.derivatives) std::printf("  %-14s %9.4f%s", n.c_str(), v, ++k % 4 ? "" : "\n");
    std::printf("%s", k % 4 ? "\n" : "");
    for (auto& m : s.modes) {
        std::printf("  %-13s %9.4f %+9.4fi 1/s", m.name.c_str(), m.value.real(), m.value.imag());
        if (m.value.imag() > 0) std::printf("   %.3f Hz, damping %.3f", m.frequency(), m.damping());
        double t = m.time_to_half();
        std::printf("   %s in %.2f s\n", t > 0 ? "halves" : "doubles", std::abs(t));
    }
}

void report(const StudyResult& r) {
    const bool pushed = std::ranges::any_of(r.points, [](auto& p) { return p.thrust.norm() > 0; });
    std::printf("%8s %7s %8s %9s %9s %8s %8s %8s %7s", "alpha", "beta", "V m/s", "CL", "CD", "CDi", "Cm", "L/D", "sink");
    for (auto& [c, v] : r.points.empty() ? std::map<std::string, double>{} : r.points[0].state.controls) std::printf(" %9.9s", c.c_str());
    std::printf("%s\n", pushed ? "  thrust N  power W throttle" : "");
    for (auto& p : r.points) {
        std::printf("%8.3f %7.2f %8.3f %9.4f %9.5f %8.5f %8.4f %8.2f %7.3f", p.state.alpha, p.state.beta, p.state.speed, p.cl, p.cd, p.cdi, p.cm, p.cd > 0 ? p.cl / p.cd : 0.0, p.sink());
        for (auto& [c, v] : p.state.controls) std::printf(" %9.3f", v);
        if (pushed) std::printf(" %9.3f %8.1f %8.3f", p.thrust.norm(), p.shaft_power, p.state.throttle);
        std::printf("%s%s\n", p.stalled ? "  stalled" : "", p.converged ? "" : "  approximate");
    }
    std::fputs(r.summary().c_str(), stdout);
    for (auto& p : r.points)
        if (p.stability) {
            std::printf("\nalpha %.3f, %.3f m/s: ", p.state.alpha, p.state.speed);
            print_stability(*p.stability, r.mac);
        }
}

std::string strips_csv(const StudyResult& r, const Plane& plane) {
    std::string s = "alpha,beta,speed,wing,side,y,chord,re,cl,cl_max,cd,cm,alpha_effective,downwash,xtr_top,xtr_bot,stalled,cd_wave,hinge_Nm\n";
    for (auto& p : r.points)
        for (auto& k : p.strips)
            s += fmt("%.3f,%.3f,%.3f,%s,%s,%.5f,%.5f,%.0f,%.5f,%.4f,%.6f,%.5f,%.4f,%.4f,%.4f,%.4f,%d,%.6f,%.5g\n", p.state.alpha, p.state.beta, p.state.speed, plane.wings[size_t(k.wing)].name.c_str(),
                     k.port ? "port" : "starboard", k.y, k.chord, k.re, k.cl, k.cl_max, k.cd, k.cm, k.alpha, k.downwash, k.xtr_top, k.xtr_bot, k.stalled, k.cdw, k.hinge);
    return s;
}

/// Pressures of the surface method: a table, or a .vtk file of one point for ParaView.
std::string pressures(const StudyResult& r, const Plane& plane, const FoilMap& foils, bool vtk) {
    AeroSettings s = r.study.aero;
    s.air = atmosphere(r.study.altitude);
    // flexible wings have another shape at every point
    auto model = [&](const StudyPoint& p) { return AeroModel(p.bent ? *p.bent : plane, foils, s); };
    auto visible = [](const AeroModel& m) {
        std::vector<size_t> shown;
        for (size_t i = 0; i < m.skin().size(); i++)
            if (!m.skin()[i].hidden) shown.push_back(i);
        return shown;
    };
    std::string t;
    if (!vtk) {
        t = "alpha,beta,speed,part,x,y,z,nx,ny,nz,area,cp\n";
        for (auto& p : r.points) {
            const AeroModel m = model(p);
            for (size_t i : visible(m)) {
                const auto& k = m.skin()[i];
                t += fmt("%.3f,%.3f,%.3f,%s,%.6f,%.6f,%.6f,%.5f,%.5f,%.5f,%.6g,%.5f\n", p.state.alpha, p.state.beta, p.state.speed, m.part(i).c_str(), k.centre.x, k.centre.y, k.centre.z, k.normal.x, k.normal.y,
                         k.normal.z, k.area, double(p.cp[i]));
            }
        }
        return t;
    }
    if (r.points.size() != 1) throw Error("a .vtk file holds one point; this study has " + std::to_string(r.points.size()));
    const AeroModel m = model(r.points[0]);
    const auto shown = visible(m);
    const int n = int(shown.size());
    t = fmt("# vtk DataFile Version 3.0\n%s, alpha %.3f\nASCII\nDATASET POLYDATA\nPOINTS %d double\n", stem(plane.name).c_str(), r.points[0].state.alpha, 4 * n);
    for (size_t i : shown)
        for (Vec3 c : m.skin()[i].corner) t += fmt("%.7g %.7g %.7g\n", c.x, c.y, c.z);
    t += fmt("POLYGONS %d %d\n", n, 5 * n);
    for (int i = 0; i < n; i++) t += fmt("4 %d %d %d %d\n", 4 * i, 4 * i + 1, 4 * i + 2, 4 * i + 3);
    t += fmt("CELL_DATA %d\nSCALARS cp double 1\nLOOKUP_TABLE default\n", n);
    for (size_t i : shown) t += fmt("%.5f\n", double(r.points[0].cp[i]));
    return t;
}

Json result_json(const StudyResult& r) {
    Json::Array pts;
    for (auto& p : r.points) {
        Json::Object c;
        for (auto& [n, v] : p.state.controls) c.emplace_back(n, v);
        Json j = Json::Object{{"alpha", p.state.alpha}, {"beta", p.state.beta}, {"speed", p.state.speed}, {"controls", c}, {"CL", p.cl}, {"CD", p.cd}, {"CDi", p.cdi}, {"CDv", p.cdv}, {"CDbody", p.cdp},
                              {"CY", p.cy}, {"Cl", p.cr}, {"Cm", p.cm}, {"Cn", p.cn}, {"lift", p.lift}, {"drag", p.drag}, {"x_cp", p.x_cp}, {"efficiency", p.efficiency}, {"stalled", p.stalled}, {"converged", p.converged}};
        Json::Array hinges;
        for (auto& h : p.hinges) hinges.push_back(Json::Object{{"control", h.control}, {"wing", h.wing}, {"port", h.port}, {"moment", h.moment}});
        j.set("CDwave", p.cdw), j.set("hinge_moments", hinges), j.set("thrust", p.thrust.norm()), j.set("shaft_power", p.shaft_power), j.set("throttle", p.state.throttle);
        if (p.bent) j.set("divergence_speed", p.divergence);
        if (p.stability) {
            Json::Object d;
            Json::Array m;
            for (auto& [n, v] : p.stability->derivatives) d.emplace_back(n, v);
            for (auto& q : p.stability->modes) m.push_back(Json::Object{{"name", q.name}, {"real", q.value.real()}, {"imag", q.value.imag()}});
            j.set("neutral_point", p.stability->neutral_point), j.set("static_margin", p.stability->static_margin), j.set("derivatives", d), j.set("modes", m);
        }
        pts.push_back(j);
    }
    return Json::Object{{"study", to_json(r.study)}, {"mass", r.mass}, {"cog", r.cog}, {"area", r.area}, {"span", r.span}, {"mac", r.mac}, {"points", pts}, {"failed", r.failed}};
}

/// Takes the options that change the aircraft itself; says whether there were any.
bool change_plane(Args& a, Project& project, const std::string& name) {
    auto wing_of = [&](Plane& p, const std::string& n) -> Wing& {
        for (auto& w : p.wings)
            if (lower(w.name) == lower(n)) return w;
        throw Error("the aircraft has no wing '" + n + "'");
    };
    project.plane(name);
    Plane& p = *std::ranges::find_if(project.planes, [&](auto& q) { return name.empty() || q.name == name; });
    bool any = false;
    while (auto t = a.text("--flap")) {
        auto [control, kind] = assignment(*t);
        bool found = false;
        for (auto& w : p.wings)
            for (auto& f : w.flaps)
                if (f.control == control) f.kind = flap_kind(lower(kind)), found = any = true;
        if (!found) throw Error("the aircraft has no control '" + control + "'");
    }
    while (auto t = a.text("--stiffness")) {
        auto [w, v] = assignment(*t);
        const Vec k = Args::list(v, "--stiffness");
        if (k.size() != 2 && k.size() != 4) throw Error("--stiffness needs WING=EI,GJ or the values at the root and the tip");
        Wing& W = wing_of(p, w);
        for (auto& s : W.sections) {
            const double f = k.size() < 4 ? 0 : (s.y - W.sections.front().y) / (W.sections.back().y - W.sections.front().y);
            s.ei = k[0] + f * (k[k.size() - 2] - k[0]), s.gj = k[1] + f * (k[k.size() - 1] - k[1]);
        }
        any = true;
    }
    while (auto t = a.text("--elastic-axis")) {
        auto [w, x] = assignment(*t);
        wing_of(p, w).elastic_axis = Args::number(x, "--elastic-axis"), any = true;
    }
    auto file = a.text("--propeller");
    auto at = a.nums("--at", 3), tilt = a.nums("--tilt", 2);
    auto rpm = a.text("--rpm");
    if (file || at || tilt || rpm) {
        if (p.propellers.empty() && !file) throw Error("the aircraft has no propeller; --propeller FILE.json adds one");
        if (p.propellers.empty()) p.propellers.emplace_back();
        Propeller& q = p.propellers.front();
        if (file) {
            q.rotor = Rotor::from_json(Json::parse(read_file(*file))), q.name = q.rotor->name, q.diameter = q.rotor->diameter;
            for (auto& s : q.rotor->stations)
                if (!project.foils.contains(s.foil)) project.foils[s.foil] = Foil::find(s.foil);
        }
        if (at) q.position = {(*at)[0], (*at)[1], (*at)[2]};
        if (tilt) q.pitch = (*tilt)[0], q.yaw = (*tilt)[1];
        if (rpm) q.rpm = Args::number(*rpm, "--rpm");
        if (q.rotor && q.rpm <= 0) throw Error("the propeller needs --rpm");
        any = true;
    }
    if (any) p.check(project.foils);
    return any;
}

/// The file, which is what is left when the options of change_plane() are taken as well.
std::string file_after_changes(Args a) {
    for (const char* o : {"--flap", "--stiffness", "--elastic-axis", "--propeller", "--at", "--tilt", "--rpm"})
        while (a.text(o)) {}
    return a.rest(1)[0];
}

void plane_command(Args& a, const std::string& what) {
    auto out = a.text("-o"), name = a.text("--plane");
    if (what == "info") {
        Project p = Project::load(a.rest(1)[0]);
        const Plane& q = p.plane(name.value_or(""));
        q.check(p.foils);
        const Wing& m = q.main_wing();
        std::printf("%s\n", q.name.c_str());
        double vh = 0, vv = 0;
        auto quarter = [](const Wing& w) { return w.position.x + w.sections[0].offset + 0.25 * w.sections[0].chord; };
        for (auto& w : q.wings) {
            std::printf("  %-16s span %.3f m  area %.4f m2  mean chord %.4f m  aspect ratio %.2f  mass %.3f kg\n", w.name.c_str(), w.span(), w.area(), w.mac(), sq2(w.span()) / w.area(), w.mass);
            const double arm = quarter(w) - quarter(m);
            if (w.kind == WingKind::Elevator) vh += w.area(true) * arm / (m.area(true) * m.mac());
            if (w.kind == WingKind::Fin) vv += w.area() * arm / (m.area(true) * m.span(true));
            for (auto& f : w.flaps) std::printf("    %-14s %.3f .. %.3f m, hinge %.2f%s\n", f.control.c_str(), f.from, std::min(f.to, w.sections.back().y), f.hinge, f.differential ? ", differential" : "");
        }
        for (auto& b : q.bodies) std::printf("  %-16s length %.3f m  wetted area %.4f m2  mass %.3f kg\n", b.name.c_str(), b.length(), b.wetted_area(), b.mass);
        Inertia i = q.inertia(p.foils);
        std::printf("  tail volumes %.3f horizontal, %.4f vertical\n  mass %.4f kg, CoG (%.4f, %.4f, %.4f) m\n  inertia Ixx %.5f  Iyy %.5f  Izz %.5f  Ixz %.5f kg m2\n", vh, vv, i.mass, i.cog.x, i.cog.y, i.cog.z, i.ixx,
                    i.iyy, i.izz, i.ixz);
        return;
    }
    if (what == "export") {
        auto avl = a.text("--avl"), stl = a.text("--stl");
        Project p = Project::load(a.rest(1)[0]);
        const Plane& q = p.plane(name.value_or(""));
        if (!avl && !stl) throw Error("give --avl FILE or --stl FILE");
        if (avl) output(avl, q.avl(p.foils));
        if (stl) output(stl, q.stl(p.foils));
        return;
    }
    if (what == "fuselage") {
        double scale = a.num("--scale", 1), mass = a.num("--mass", 0);
        auto at = a.nums("--at", 3);
        auto f = a.rest(2);
        Project p = Project::load(f[0]);
        p.plane(name.value_or(""));
        Body b = Body::from_stl(f[1], scale);
        b.mass = mass;
        if (at) b.position += {(*at)[0], (*at)[1], (*at)[2]};
        for (auto& q : p.planes)
            if (!name || q.name == *name) {
                q.bodies.push_back(b);
                break;
            }
        p.save(out.value_or(f[0]));
        std::printf("added '%s', %.3f m long, wetted area %.4f m2\n", b.name.c_str(), b.length(), b.wetted_area());
        return;
    }
    if (what == "set") {
        const std::string file = file_after_changes(a);
        Project p = Project::load(file);
        if (!change_plane(a, p, name.value_or(""))) throw Error("nothing to change; 'foiley help' lists the options");
        if (!out && !lower(file).ends_with(".foiley")) throw Error("this file is of another program; give the project to write with -o");
        p.save(out.value_or(file));
        std::printf("wrote %s\n", out.value_or(file).c_str());
        return;
    }
    const bool fly = what == "fly";
    if (what != "run" && !fly) throw Error("unknown command 'plane " + what + "'");
    Study s;
    if (auto v = a.nums("--alpha")) s.values = *v;
    if (auto v = a.nums("--beta")) s.values = *v, s.vary = Vary::Beta;
    if (auto v = a.nums("--speed-sweep")) s.values = *v, s.vary = Vary::Speed;
    if (auto v = a.text("--sweep")) {
        auto [c, r] = assignment(*v);
        s.vary = Vary::Control, s.control = c, s.values = Args::list(r, "--sweep");
    }
    s.state.speed = a.num("--speed", 15), s.state.alpha = a.num("--at-alpha", 0), s.state.beta = a.num("--at-beta", 0);
    if (auto v = a.text("--set"))
        for (auto& t : split(*v, ",")) {
            auto [c, x] = assignment(t);
            s.state.controls[c] = Args::number(x, "--set");
        }
    s.level = a.flag("--level"), s.trim = a.text("--trim").value_or(""), s.stability = a.flag("--stability");
    s.aero.surface = a.flag("--surface"), s.aero.viscous = !a.flag("--inviscid"), s.aero.ncrit = a.num("--ncrit", 9), s.altitude = a.num("--altitude", 0), s.aero.height = a.num("--height", 0);
    s.aero.technology = a.num("--technology", s.aero.technology), s.aero.seal = a.num("--seal", s.aero.seal), s.power = a.flag("--power-balance"), s.state.throttle = a.num("--throttle", 1);
    if (s.aero.seal < 0 || s.aero.seal > 0.3) throw Error("--seal is a share of the chord from 0 to 0.3");
    s.aero.extra_cda = a.num("--extra-cda", 0), s.mass = a.num("--mass", 0);
    s.aero.strips = int(a.num("--strips", s.aero.strips)), s.aero.chordwise = int(a.num("--chordwise", s.aero.chordwise));
    if (auto c = a.nums("--cog", 3)) s.cog = Vec3{(*c)[0], (*c)[1], (*c)[2]};
    auto strips = a.text("--strips-out"), json = a.text("--json"), cp = a.text("--pressures"), respond = a.text("--respond");
    if (respond) s.stability = true;
    if (cp) s.aero.surface = true;
    std::vector<ControlInput> inputs;
    const double duration = fly ? a.num("--duration", 10) : 0;
    while (fly) {
        auto t = a.text("--input");
        if (!t) break;
        auto [c, x] = assignment(*t);
        ControlInput i{c, 0, 1, 0};
        if (const size_t h = x.find(':'); h != x.npos) i.hold = Args::number(x.substr(h + 1), "--input"), x.resize(h);
        if (const size_t h = x.find('@'); h != x.npos) i.start = Args::number(x.substr(h + 1), "--input"), x.resize(h);
        i.amount = Args::number(x, "--input"), inputs.push_back(i);
    }
    Project p = Project::load(file_after_changes(a));
    change_plane(a, p, name.value_or(""));
    const Plane& q = p.plane(name.value_or(""));
    s.plane = q.name;
    Progress prog;
    if (fly) {
        const auto controls = q.controls();
        s.vary = Vary::Speed, s.values = {s.state.speed}, s.level = true;
        if (s.trim.empty() && std::ranges::find(controls, "elevator") != controls.end()) s.trim = "elevator";
        if (!q.propellers.empty()) s.power = true;
        const Flight f = run_flight(q, p.foils, s, inputs, duration, prog);
        print_log(prog);
        if (!f.note.empty()) std::fprintf(stderr, "note: %s\n", f.note.c_str());
        if (out) {
            const auto& e = f.path.back();
            std::printf("after %.2f s: %.2f m/s, alpha %.2f, pitch %.1f, bank %.1f, heading %.1f deg, %.2f m north, %.2f m east, %.2f m %s\n", e.t, e.state.speed, e.state.alpha, e.pitch, e.bank, e.heading, e.position.x,
                        e.position.y, std::abs(e.position.z), e.position.z > 0 ? "lower" : "higher");
        }
        return output(out, f.csv());
    }
    auto r = run_study(q, p.foils, s, prog);
    report(r);
    print_log(prog);
    if (out) output(out, r.csv());
    if (strips) output(strips, strips_csv(r, q));
    if (cp) output(cp, pressures(r, q, p.foils, lower(*cp).ends_with(".vtk")));
    if (json) output(json, result_json(r).dump(1) + "\n");
    if (respond && !r.points.empty()) {
        auto [c, x] = assignment(*respond);
        auto w = split(x, ":");
        auto h = response(*r.points[0].stability, c, Args::number(w[0], "--respond"), w.size() > 1 ? Args::number(w[1], "--respond") : 0, 10, 100);
        std::printf("\nt,u,alpha,q,theta,beta,p,r,phi\n");
        for (size_t i = 0; i < h.t.size(); i++) {
            std::printf("%.2f", h.t[i]);
            for (double v : h.x[i]) std::printf(",%.4f", v);
            std::printf("\n");
        }
    }
}

void prop_command(Args& a, const std::string& what) {
    auto out = a.text("-o");
    const double ncrit = a.num("--ncrit", 9), altitude = a.num("--altitude", 0);
    Progress prog;
    if (what == "design") {
        RotorDesign d;
        d.diameter = a.num("--diameter", d.diameter), d.hub = a.num("--hub", 0.1 * d.diameter), d.speed = a.num("--speed", d.speed), d.rpm = a.num("--rpm", d.rpm);
        d.blades = int(a.num("--blades", 2)), d.thrust = a.num("--thrust", 0), d.power = a.num("--power", 0), d.stations = int(a.num("--stations", 24));
        if (auto c = a.nums("--cl", 2)) d.cl_root = (*c)[0], d.cl_tip = (*c)[1];
        Foil f = Foil::find(a.text("--foil").value_or("4412"));
        a.rest();
        d.foil = f.name;
        RotorModel m({{f.name, f}}, atmosphere(altitude), ncrit);
        Rotor r = m.design(d, prog);
        std::printf("%8s %9s %9s\n", "r mm", "chord mm", "pitch deg");
        for (auto& s : r.stations) std::printf("%8.1f %9.2f %9.2f\n", 1000 * s.r, 1000 * s.chord, s.pitch);
        auto p = m.at(r, d.speed, d.rpm, prog);
        std::printf("thrust %.3f N, torque %.4f N m, shaft power %.1f W, efficiency %.3f at %.1f m/s and %.0f rpm\n", p.thrust, p.torque, p.power, p.efficiency, p.speed, p.rpm);
        if (out) output(out, r.json().dump(1) + "\n");
        return;
    }
    if (what != "run") throw Error("unknown command 'prop " + what + "'");
    Vec speeds = a.nums("--speed").value_or(range(0, 30, 2)), rpm = a.nums("--rpm").value_or(Vec{8000});
    auto motor = a.nums("--motor");
    double throttle = a.num("--throttle", 1);
    Rotor r = Rotor::from_json(Json::parse(read_file(a.rest(1)[0])));
    FoilMap foils;
    for (auto& s : r.stations)
        if (!foils.contains(s.foil)) foils[s.foil] = Foil::find(s.foil);
    RotorModel m(foils, atmosphere(altitude), ncrit);
    std::string t = "speed,rpm,J,thrust,torque,power,efficiency,CT,CP,current,electric_power,total_efficiency\n";
    for (double n : motor ? Vec{0} : rpm)
        for (double v : speeds) {
            RotorPoint p;
            if (motor) {
                if (motor->size() < 4) throw Error("--motor needs KV,OHM,AMP0,VOLT[,GEAR]");
                p = m.with_motor(r, {(*motor)[0], (*motor)[1], (*motor)[2], (*motor)[3], motor->size() > 4 ? (*motor)[4] : 1}, v, throttle, prog);
            } else p = m.at(r, v, n, prog);
            t += fmt("%.3f,%.1f,%.4f,%.4f,%.5f,%.3f,%.4f,%.5f,%.5f,%.3f,%.3f,%.4f\n", p.speed, p.rpm, p.J, p.thrust, p.torque, p.power, p.efficiency, p.CT, p.CP, p.current, p.electric_power, p.total_efficiency);
        }
    output(out, t);
}

void run_command(Args& a) {
    auto out = a.text("-o");
    auto n = a.rest(1);
    Project p = Project::load(n[0]);
    if (p.studies.empty()) throw Error("the project holds no study");
    for (size_t i = 1; i < n.size(); i++)
        if (std::none_of(p.studies.begin(), p.studies.end(), [&](auto& s) { return s.name == n[i]; })) throw Error("the project has no study '" + n[i] + "'");
    if (out) std::filesystem::create_directories(*out);
    auto tables = std::make_shared<SectionTables>();
    for (auto& s : p.studies) {
        if (n.size() > 1 && std::find(n.begin() + 1, n.end(), s.name) == n.end()) continue;
        std::printf("== %s\n", s.name.c_str());
        Progress prog;
        const Plane& q = p.plane(s.plane);
        auto r = run_study(q, p.foils, s, prog, tables);
        report(r);
        print_log(prog);
        if (out) output(*out + "/" + stem(s.name) + ".csv", r.csv()), output(*out + "/" + stem(s.name) + "_strips.csv", strips_csv(r, q)), output(*out + "/" + stem(s.name) + ".json", result_json(r).dump(1) + "\n");
        if (out && s.aero.surface) output(*out + "/" + stem(s.name) + "_pressures.csv", pressures(r, q, p.foils, false));
    }
}

int run(std::vector<std::string> v) {
    if (v.empty() || v[0] == "help" || std::ranges::any_of(v, [](auto& a) { return a == "--help" || a == "-h"; })) return std::fputs(help, stdout), 0;
    if (v[0] == "--version" || v[0] == "version") return std::printf("foiley %s\n", FOILEY_VERSION), 0;
    if (v[0] == "studio" || (v.size() == 1 && lower(v[0]).ends_with(".foiley"))) {
#ifdef FOILEY_STUDIO
        Args a(std::vector<std::string>(v.begin() + (v[0] == "studio"), v.end()));
        const std::string shot = a.text("--shot").value_or("");
        const int page = int(a.num("--page", 0));
        auto f = a.rest();
        return studio(f.empty() ? "" : f[0], shot, page);
#else
        throw Error("this build has no desktop application (configure with -DFOILEY_STUDIO=ON)");
#endif
    }
    const std::string group = v[0];
    size_t used = 1;
    std::string what;
    if (group == "foil" || group == "plane" || group == "prop") {
        if (v.size() < 2) throw Error("'" + group + "' needs a command; 'foiley help' lists them");
        what = v[1], used = 2;
    }
    Args a({v.begin() + long(used), v.end()});
    set_threads(int(a.num("--threads", 0)));
    if (group == "foil") foil_command(a, what);
    else if (group == "plane") plane_command(a, what);
    else if (group == "prop") prop_command(a, what);
    else if (group == "run") run_command(a);
    else if (group == "new") Project::starter().save(a.rest(1)[0]);
    else if (group == "convert") {
        auto f = a.rest(2);
        const Project p = Project::load(f[0]);
        for (auto& n : p.notes) std::printf("%s\n", n.c_str());
        p.save(f[1]);
    } else throw Error("unknown command '" + group + "'; 'foiley help' lists them");
    return 0;
}

}  // namespace

#ifdef _WIN32
#define WIN32_LEAN_AND_MEAN
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>
// after windows.h
#include <shellapi.h>
/// Arguments as UTF-8, whatever the console's code page.
static std::vector<std::string> arguments(int, char**) {
    int n = 0;
    wchar_t** w = CommandLineToArgvW(GetCommandLineW(), &n);
    std::vector<std::string> r;
    for (int i = 1; i < n; i++) {
        std::string s(size_t(WideCharToMultiByte(CP_UTF8, 0, w[i], -1, nullptr, 0, nullptr, nullptr)), '\0');
        WideCharToMultiByte(CP_UTF8, 0, w[i], -1, s.data(), int(s.size()), nullptr, nullptr);
        s.pop_back();
        r.push_back(s);
    }
    LocalFree(w);
    SetConsoleOutputCP(CP_UTF8);
    return r;
}
#else
static std::vector<std::string> arguments(int n, char** v) { return {v + 1, v + n}; }
#endif

int main(int argc, char** argv) {
    try {
        return run(arguments(argc, argv));
    } catch (const std::exception& e) {
        std::fprintf(stderr, "foiley: %s\n", e.what());
        return 1;
    }
}
