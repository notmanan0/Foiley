// Studies of an aircraft: sweeps, level flight, trim, stability, flight modes and time response; and the project file.
#pragma once
#include "aero/solver.hpp"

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
    double derivative(std::string_view name) const;
};
Stability stability(const AeroModel& m, const State& s, double mass);

struct Response {
    Vec t;
    std::vector<std::array<double, 8>> x;  // u, alpha, q, theta, beta, p, r, phi in m/s, deg and deg/s
};
/// Linear response to a control pulse of `degrees` that lasts `hold` seconds (0: a step).
Response response(const Stability& s, const std::string& control, double degrees, double hold, double duration, int steps = 400);

struct StudyPoint : Point {
    std::optional<Stability> stability;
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
