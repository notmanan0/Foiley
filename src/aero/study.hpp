// Studies of an aircraft: sweeps, level flight, trim, stability, flight modes and time response; and the project file.
#pragma once
#include "aero/solver.hpp"
#include <functional>

namespace foiley {

enum class Vary { Alpha, Beta, Speed, Control };

struct Study {
    std::string name = "Study", plane;
    Vary vary = Vary::Alpha;
    std::string control;   // of Vary::Control
    Vec values = range(-4, 14, 1);
    State state;           // everything that is not varied
    bool level = false;    // lift carries the weight: the speed follows, or the angle of attack where the speed is given
    std::string trim;      // control that brings the pitching moment to zero
    bool power = false;    // the throttle makes the thrust equal to the drag
    bool stability = false;
    AeroSettings aero;
    double altitude = 0;
    double mass = 0;                 // 0: from the plane's masses
    std::optional<Vec3> cog;
};

struct Mode {
    std::string name;
    Complex value;  // 1/s
    double frequency() const { return std::abs(value) / (2 * pi); }  // undamped, Hz
    double damping() const { return -value.real() / std::max(std::abs(value), 1e-30); }
    double time_to_half() const { return value.real() ? std::log(2.0) / -value.real() : 1e30; }  // negative: to double
};

/// Linearised flight mechanics about one condition, in stability axes.
struct Stability {
    std::vector<std::pair<std::string, double>> derivatives;  // per radian, rates as pb/2V, qc/2V, rb/2V
    double neutral_point = 0, static_margin = 0;              // m, share of the mean chord
    std::vector<Mode> modes;
    std::vector<Vec> longitudinal, lateral;                   // states (u w q theta) and (v p r phi), SI units
    std::map<std::string, std::pair<Vec, Vec>> inputs;        // per radian of a control: columns of both systems
    double speed = 0;
    double z_wdot = 0, m_wdot = 0;                            // N and N m per m/s^2 of dw/dt: the delay of the downwash
    double derivative(std::string_view name) const;
};
Stability stability(const AeroModel& m, const State& s, double mass);

struct Response {
    Vec t;
    std::vector<std::array<double, 8>> x;  // u, alpha, q, theta, beta, p, r, phi in m/s, deg and deg/s
};
/// Linear response to a control pulse of `degrees` that lasts `hold` seconds (0: a step).
Response response(const Stability& s, const std::string& control, double degrees, double hold, double duration, int steps = 400);

/// A load on a wing half, spread from one developed span position to another.
struct Load {
    double from, to;
    Vec3 at, force, moment;
};
/// The shape to which loads bend a wing half whose present shape is wing.bend[port].
Bend bend(const Wing& wing, bool port, const std::vector<Load>& loads);
/// Air loads and weight of a wing half.
std::vector<Load> wing_loads(const Plane& plane, size_t wing, bool port, const Point& p, double load_factor);
struct Aeroelastic {
    Plane plane;  // with its wings bent
    Point point;
    int iterations = 0;
    double divergence = 0;  // speed at which the wings would diverge, m/s, estimated from this one; 0: they do not
};
/// Bends the wings until they balance the loads that `solve` finds for their shape; nothing when they diverge. With `hold`
/// it is to leave the flight condition of `last` as it is. `weight` in N gives the load factor; 0 means 1 g.
std::optional<Aeroelastic> aeroelastic(const Plane& plane, const std::function<std::optional<Point>(const Plane&, const Point* last, bool hold)>& solve, double weight);

/// A step of a control, or of the "throttle", on top of its trimmed setting. hold 0: for good.
struct ControlInput {
    std::string control;
    double amount = 0, start = 0, hold = 0;
};
struct Flight {
    struct Moment {
        double t = 0;
        State state;    // rates in rad/s
        Vec3 position;  // north, east, down, m
        double pitch = 0, bank = 0, heading = 0, load_factor = 1;  // deg
        bool stalled = false;
    };
    std::vector<Moment> path;
    std::string note;
    std::string csv() const;
};
/// Flies the aircraft from a trimmed state. The model's section polars must have been prepared.
Flight fly(const AeroModel& m, const State& trim, double mass, const std::vector<ControlInput>& inputs, double duration, double output_step = 0.05, const Progress& prog = {});
/// Trims as the study says at its first value, then flies.
Flight run_flight(const Plane& plane, const FoilMap& foils, const Study& s, const std::vector<ControlInput>& inputs, double duration, const Progress& prog = {});

struct StudyPoint : Point {
    std::optional<Stability> stability;
    std::shared_ptr<const Plane> bent;  // the aircraft with its loaded wings, where they are flexible
    double divergence = 0;              // speed at which flexible wings diverge, m/s; 0: none
};
struct StudyResult {
    Study study;
    std::vector<StudyPoint> points;
    Vec failed;
    double mass = 0, area = 0, span = 0, mac = 0;
    Vec3 cog;
    std::string csv() const;
    std::string summary() const;
};
StudyResult run_study(const Plane& plane, const FoilMap& foils, const Study& s, const Progress& prog = {}, std::shared_ptr<SectionTables> tables = nullptr);

struct Project {
    std::string name = "Project";
    FoilMap foils;
    std::vector<Plane> planes;
    std::vector<Study> studies;
    std::vector<std::string> notes;  // what an import changed or left out; not saved

    const Plane& plane(const std::string& name) const;
    Json json() const;
    void save(const std::string& path) const { write_file(path, json().dump(1) + "\n"); }
    /// Control surfaces between sections whose foils both have a hinge, as older files define them.
    void controls_from_hinges();
    /// Reads every version of the format, xflr5 .xfl and flow5 .fl5 projects, and their plane XML. Results of older versions are left out: they are quick to run again.
    static Project load(const std::string& path);
    static Project from_json(const Json& j);
    static Project starter();
};
Project read_xfl(std::string_view bytes);
Project read_fl5(std::string_view bytes);
Json to_json(const Study& s);
Study study_from_json(const Json& j);

}  // namespace foiley
