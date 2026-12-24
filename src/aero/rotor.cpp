#include "aero/rotor.hpp"

namespace foiley {

namespace {
/// Flow at radius r where the local velocity makes the angle phi with the rotor plane. The wake induces a velocity
/// normal to the local one, so phi alone fixes both.
struct Helix {
    double w, circulation;  // local speed; circulation per blade that the wake allows (Prandtl's tip loss)
    Helix(int blades, double tip, double r, double ua, double ut, double phi) {
        const double s = std::sin(phi), c = std::cos(phi), lambda = r / tip * std::max(s / std::max(c, 1e-9), 1e-9);
        w = ua * s + ut * c;
        const double vt = (ut * s - ua * c) * s, f = 0.5 * blades * (1 - r / tip) / lambda;
        const double F = 2 / pi * std::acos(std::exp(-std::max(f, 0.0)));
        circulation = vt * 4 * pi * r / blades * F * std::hypot(1.0, 4 * lambda * tip / (pi * blades * r));
    }
};
/// Bisection for f(x) = 0 with f(lo) < 0 < f(hi).
template <class F>
double bisect(double lo, double hi, F f) {
    for (int i = 0; i < 50; i++) {
        double m = 0.5 * (lo + hi);
        (f(m) < 0 ? lo : hi) = m;
    }
    return 0.5 * (lo + hi);
}
}  // namespace

void RotorModel::prepare(const std::vector<Rotor::Station>& st, double speed, double lo, double hi, const Progress& prog) {
    std::vector<SectionTables::Need> needs;
    for (auto& s : st)
        for (double rpm : {lo, hi}) needs.push_back(need(s, std::hypot(speed, rpm * pi / 30 * s.r)));
    FlowConditions f;
    f.ncrit = ncrit;
    tables.prepare(foils, needs, f, prog);
}

Rotor RotorModel::design(const RotorDesign& d, const Progress& prog) {
    if (!(d.diameter > d.hub && d.hub > 0 && d.rpm > 0 && d.speed > 0 && d.blades > 0 && d.stations > 2)) throw Error("propeller design: check diameter, hub, speed and rpm");
    if ((d.thrust > 0) == (d.power > 0)) throw Error("propeller design: give either the thrust or the power");
    const double tip = 0.5 * d.diameter, omega = d.rpm * pi / 30;
    Rotor r;
    r.blades = d.blades, r.diameter = d.diameter, r.hub = d.hub;
    for (int i = 0; i < d.stations; i++) {
        double t = std::sin(0.5 * pi * (i + 0.5) / d.stations);
        r.stations.push_back({0.5 * d.hub + (tip - 0.5 * d.hub) * t, 0.1 * tip, 0, d.foil});
    }
    double result = 0;
    for (int pass = 0; pass < 3; pass++) {  // the chord sets the Reynolds number of the section polars
        prepare(r.stations, d.speed, d.rpm, d.rpm, prog);
        auto load = [&](double loss, bool shape) {  // loss: tan(phi) / tan(phi0) - 1, the same at every radius
            double T = 0, P = 0;
            for (size_t i = 0; i < r.stations.size(); i++) {
                auto& s = r.stations[i];
                const double ut = omega * s.r, phi = std::atan((1 + loss) * d.speed / ut);
                const Helix h(d.blades, tip, s.r, d.speed, ut, phi);
                const double x = s.r / tip, cl = d.cl_root + (d.cl_tip - d.cl_root) * x;
                const double c = std::max(2 * h.circulation / (h.w * cl), 1e-4 * tip);
                auto v = tables.view(need(s, h.w));
                const double al = bisect(-8, 14, [&](double a) { return v.at(a).cl - cl; });
                const double L = air.rho * h.w * h.circulation, D = 0.5 * air.rho * h.w * h.w * c * v.at(al).cd;
                const double a = i ? 0.5 * (r.stations[i - 1].r + s.r) : 0.5 * d.hub, b = i + 1 < r.stations.size() ? 0.5 * (s.r + r.stations[i + 1].r) : tip;
                T += d.blades * (L * std::cos(phi) - D * std::sin(phi)) * (b - a), P += d.blades * (L * std::sin(phi) + D * std::cos(phi)) * s.r * omega * (b - a);
                if (shape) s.chord = c, s.pitch = phi / rad + al;
            }
            return d.thrust > 0 ? T - d.thrust : P - d.power;
        };
        double hi = 0.01;
        while (load(hi, false) < 0 && hi < 50) hi *= 1.5;
        if (hi >= 50) throw Error("propeller design: the disc cannot give that much; try a larger diameter or more rpm");
        result = bisect(0, hi, [&](double x) { return load(x, false); });
        load(result, true);
    }
    return r;
}

RotorPoint RotorModel::at(const Rotor& r, double speed, double rpm, const Progress& prog) {
    if (r.stations.size() < 2 || rpm <= 0) throw Error("the propeller needs at least two stations and a positive rpm");
    const double tip = 0.5 * r.diameter, omega = rpm * pi / 30, disc = 0.5 * r.diameter;
    prepare(r.stations, speed, rpm, rpm, prog);
    RotorPoint p;
    p.speed = speed, p.rpm = rpm;
    const auto& S = r.stations;
    for (size_t i = 0; i < S.size(); i++) {
        const auto& s = S[i];
        if (s.r >= tip) continue;
        const double ut = omega * s.r, still = std::atan2(speed, ut);
        SectionCurve::Coefficients c;
        double w = 0;
        auto excess = [&](double phi) {  // circulation of the wake minus that of the blade; rises with phi
            const Helix h(r.blades, tip, s.r, speed, ut, phi);
            w = std::max(h.w, 1e-6);
            c = tables.view(need(s, w)).at(s.pitch - phi / rad);
            return h.circulation - 0.5 * w * s.chord * c.cl;
        };
        const double phi = excess(still) < 0 ? bisect(still, 0.5 * pi - 1e-3, excess) : bisect(std::min(1e-3, still), still, excess);
        excess(phi);
        const double q = 0.5 * air.rho * w * w * s.chord, L = q * c.cl, D = q * c.cd;
        const double a = i ? 0.5 * (S[i - 1].r + s.r) : std::min(0.5 * r.hub, s.r), b = i + 1 < S.size() ? 0.5 * (s.r + S[i + 1].r) : tip;
        const double t = r.blades * (L * std::cos(phi) - D * std::sin(phi));
        p.thrust += t * (b - a), p.torque += r.blades * (L * std::sin(phi) + D * std::cos(phi)) * s.r * (b - a);
        p.elements.push_back({s.r, s.chord, s.pitch, c.cl, c.cd, s.pitch - phi / rad, w * s.chord / air.nu, w / air.a, phi / rad, t});
    }
    const double n = rpm / 60, D = 2 * disc;
    p.power = p.torque * omega;
    p.J = speed / (n * D), p.CT = p.thrust / (air.rho * n * n * std::pow(D, 4)), p.CP = p.power / (air.rho * n * n * n * std::pow(D, 5));
    p.efficiency = p.power > 0 && p.thrust > 0 ? p.thrust * speed / p.power : 0;
    return p;
}

RotorPoint RotorModel::with_motor(const Rotor& r, const Motor& m, double speed, double throttle, const Progress& prog) {
    const double volts = m.voltage * std::clamp(throttle, 0.0, 1.0), kt = 30 / (pi * m.kv);  // N m / A
    auto current = [&](double rpm) { return (volts - rpm * m.gear / m.kv) / m.resistance; };
    auto torque = [&](double rpm) { return (current(rpm) - m.no_load_current) * kt * m.gear; };
    const double top = volts * m.kv / m.gear;
    if (top < 20) throw Error("the motor does not turn at this throttle");
    RotorPoint p;
    double rpm = bisect(0.2 * top, 1.3 * top, [&](double x) { return (p = at(r, speed, x, prog)).torque - torque(x); });
    p = at(r, speed, rpm, prog);
    p.current = current(rpm), p.electric_power = p.current * volts;
    p.total_efficiency = p.electric_power > 0 && p.thrust > 0 ? p.thrust * speed / p.electric_power : 0;
    return p;
}

double RotorCurve::thrust(double rho, double speed, double rpm, double d) const {
    const double n = std::max(rpm / 60, 1e-6);
    return rho * n * n * std::pow(d, 4) * interp(J, ct, speed / (n * d));
}
double RotorCurve::torque(double rho, double speed, double rpm, double d) const {
    const double n = std::max(rpm / 60, 1e-6);
    return rho * n * n * std::pow(d, 5) * interp(J, cp, speed / (n * d)) / (2 * pi);
}

std::shared_ptr<const RotorCurve> rotor_curve(const Rotor& r, const FoilMap& foils, const Air& air, double rpm, double ncrit) {
    static std::mutex lock;
    static std::map<std::string, std::shared_ptr<const RotorCurve>> known;
    if (!(rpm > 0)) throw Error("propeller '" + r.name + "' needs its rpm");
    FoilMap used;
    std::string key = r.json().dump() + fmt("|%.6g|%.6g|%.6g|%.4g", rpm, air.rho, air.nu, ncrit);
    for (auto& s : r.stations) {
        if (used.contains(s.foil)) continue;
        auto f = foils.find(s.foil);
        used[s.foil] = f != foils.end() ? f->second : Foil::find(s.foil);
        key += "|" + used[s.foil].dat();
    }
    std::lock_guard g(lock);
    if (auto k = known.find(key); k != known.end()) return k->second;
    RotorModel m(used, air, ncrit);
    auto c = std::make_shared<RotorCurve>();
    for (int i = 0; i <= 30; i++) {
        const auto p = m.at(r, 0.05 * i * rpm / 60 * r.diameter, rpm);
        c->J.push_back(0.05 * i), c->ct.push_back(p.CT), c->cp.push_back(p.CP);
    }
    if (known.size() > 100) known.clear();
    return known[key] = c;
}

Json Rotor::json() const {
    Json::Array a;
    for (auto& s : stations) a.push_back(Json::Object{{"r", s.r}, {"chord", s.chord}, {"pitch", s.pitch}, {"foil", s.foil}});
    return Json::Object{{"name", name}, {"blades", blades}, {"diameter", diameter}, {"hub", hub}, {"stations", a}};
}
Rotor Rotor::from_json(const Json& j) {
    Rotor r;
    r.name = j["name"].string(r.name), r.blades = j["blades"].integer(2), r.diameter = j["diameter"].number(0), r.hub = j["hub"].number(0);
    for (auto& s : j["stations"].items()) r.stations.push_back({s["r"].number(0), s["chord"].number(0), s["pitch"].number(0), s["foil"].string()});
    if (r.diameter <= 0 || r.blades < 1 || r.stations.size() < 2) throw Error("this file does not hold a propeller");
    return r;
}

}  // namespace foiley
