// Vortex-lattice aircraft solver coupled to the viscous section polars.
#pragma once
#include "aero/plane.hpp"
#include "core/linalg.hpp"
#include "foil/polar.hpp"

namespace foiley {

struct AeroSettings {
    int strips = 20, chordwise = 8;  // strips per wing half (starboard or port), and panels along the chord
    bool viscous = true;             // section polars: viscous drag, lift loss, stall
    double ncrit = 9, xtr_top = 1, xtr_bot = 1;
    Air air;
    double height = 0;      // of the CoG above the ground, m; 0 is free air
    double extra_cda = 0;   // drag area of parts that are not modelled, m^2
};

/// Flight condition. Rates are rad/s about the aircraft's forward, starboard and downward axes.
struct State {
    double speed = 15, alpha = 0, beta = 0, p = 0, q = 0, r = 0;
    std::map<std::string, double> controls;  // deg
};

struct StripResult {
    int wing = 0;
    bool port = false;
    double y = 0, chord = 0, re = 0, cl = 0, cl_max = 0, cd = 0, cm = 0, alpha = 0;  // y along the developed span; alpha effective
    double downwash = 0, xtr_top = 1, xtr_bot = 1;                                 // induced angle, deg
    bool stalled = false, extrapolated = false;
    Vec3 quarter, force;
};

struct Point {
    State state;
    double cl = 0, cy = 0, cd = 0, cdi = 0, cdv = 0, cdp = 0;  // cdp: bodies and extra parts
    double cr = 0, cm = 0, cn = 0;                             // roll, pitch, yaw about the CoG, stability axes
    double lift = 0, drag = 0, x_cp = 0, efficiency = 0;       // N, m, span efficiency
    Vec3 force, moment;                                        // N and N m in geometry axes, about the CoG
    std::vector<Vec3> wing_force, wing_moment;
    std::vector<StripResult> strips;
    std::vector<float> dcp;  // pressure difference per panel, [strip * chordwise + i]
    bool converged = true, stalled = false;
    double sink() const { return state.speed * cd / std::hypot(cl, cd); }
};

/// The lattice of one aircraft. `solve` may be called from several threads once `prepare` has run.
class AeroModel {
public:
    AeroModel(const Plane& plane, const FoilMap& foils, const AeroSettings& s, std::shared_ptr<SectionTables> tables = nullptr);
    /// Builds the section tables that these states need.
    void prepare(const std::vector<State>& states, const Progress& prog = {});

    /// Influence coefficients for one wind direction and Mach number, reused by nearby states (derivatives).
    struct Influence;
    std::shared_ptr<const Influence> influence(const State& s) const;
    Point solve(const State& s, const Influence* shared = nullptr) const;

    const Plane& plane() const { return pl; }
    const Inertia& inertia() const { return in; }
    const AeroSettings& settings() const { return cfg; }
    const FoilMap& foils() const { return foil; }
    double area = 1, span = 1, mac = 1;
    void set_cog(Vec3 c) { in.cog = c; }
    /// Corners of a panel, for display.
    std::array<Vec3, 4> panel(size_t strip, int i) const;
    size_t strip_count() const { return strips.size(); }

private:
    struct Strip {
        int wing;
        bool port, all_moving = false;
        double y, chord, width, centre;  // centre: share of the width, from a to b, where the flow is sampled
        std::vector<Vec3> bound_a, bound_b, mid, control;  // corners of the bound segments (chordwise + 1 with the edge)
        Vec3 up, back, quarter, span;                      // unit vectors; `span` runs so that wind x span points up
        Vec slope;                                         // of the camber line at the control points
        std::vector<std::pair<int, double>> flap;          // control index, gain
        Vec flap_part;                                     // share of each panel behind the hinge
        std::string inner, outer;                          // foils on either side, blended by `mix`
        double mix = 0, hinge = 0;
    };
    struct BodyStation {
        int body;
        Vec3 position;
        double length, radius, area, wetted;
    };
    Plane pl;
    FoilMap foil;
    AeroSettings cfg;
    Inertia in;
    std::shared_ptr<SectionTables> tab;
    std::vector<Strip> strips;
    std::vector<BodyStation> stations;
    std::vector<std::string> names;
    Vec grid, xc, gcl, gcm;  // chordwise vortex and control stations, and the 2D lattice's response to slope
    double slope2d = 0;
    double deflection(const Strip& s, const State& st) const;
    Vec3 onset(const State& s, Vec3 at) const;
    Vec3 body_wash(size_t station, Vec3 at, Vec3 cross, double source) const;
    static Vec3 wind(const State& s);
};

}  // namespace foiley
