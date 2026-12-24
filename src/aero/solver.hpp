// Aircraft solver: a vortex lattice, or doublet panels on the real surface, coupled to the viscous section polars.
#pragma once
#include "aero/plane.hpp"
#include "core/linalg.hpp"
#include "foil/polar.hpp"

namespace foiley {

struct AeroSettings {
    int strips = 20, chordwise = 8;  // strips per wing half (starboard or port), and panels along the chord
    bool surface = false;            // panels on the real surface: pressures, thickness and wing-body joints, for more time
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
    std::vector<float> dcp;  // lattice: pressure difference per panel, [strip * chordwise + i]
    std::vector<float> cp;   // surface method: pressure coefficient of each panel of skin()
    bool converged = true, stalled = false;
    double sink() const { return state.speed * cd / std::hypot(cl, cd); }
};

/// The lattice of one aircraft. `solve` may be called from several threads once `prepare` has run.
class AeroModel {
public:
    AeroModel(const Plane& plane, const FoilMap& foils, const AeroSettings& s, std::shared_ptr<SectionTables> tables = nullptr);
    /// Builds the section tables that these states need.
    void prepare(const std::vector<State>& states, const Progress& prog = {});

    /// Influence coefficients for one wind direction and Mach number, reused by nearby states (derivatives). `last`, of an
    /// earlier call, saves most of the work when the Mach number is about the same.
    struct Influence;
    std::shared_ptr<const Influence> influence(const State& s, const Influence* last = nullptr) const;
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
    /// Panels of the surface method, counter-clockwise seen from outside. Those inside another part are hidden.
    struct SkinPanel {
        std::array<Vec3, 4> corner;
        Vec3 centre, normal;
        double area = 0;
        int strip = -1, body = -1;
        bool hidden = false;
    };
    const std::vector<SkinPanel>& skin() const { return panels; }
    /// Name of the wing or body that a panel of the skin belongs to.
    const std::string& part(size_t panel) const {
        const SkinPanel& p = panels[panel];
        return p.body >= 0 ? pl.bodies[size_t(p.body)].name : pl.wings[size_t(strips[size_t(p.strip)].wing)].name;
    }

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
        Frame a, b;                                        // the edges, with their blend of foils
        double mix_a = 0, mix_b = 0;
    };
    /// Trailing vortex sheet: it carries the mean circulation of `strip` and `twin`. A wing that starts inside a body has more
    /// of them than strips: there both halves share the sheet.
    struct WakeStrip {
        Vec3 a, b;
        double centre;
        size_t strip, twin;
        bool inside = false;                     // of a body
        std::vector<std::array<Vec3, 2>> chord;  // both edges of the upper side, from the nose to the trailing edge
    };
    /// A strip's section in two dimensions, with the same panels as the strip: its response to the angle and the flap.
    struct FlatSection {
        double lift0 = 0, slope = 0, flap = 0;  // lift coefficient at zero angle, per radian of angle and of flap
        std::vector<std::array<double, 3>> speed;  // surface speed in the wind along x, along z and per radian of flap
        std::vector<Vec3> arm;                     // x, z: force and y: pitching moment about the quarter chord of a unit pressure below the stream's
    };
    struct Loads {
        std::vector<Vec3> force, moment;  // of the strips
        Vec3 body_force, body_moment;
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
    std::vector<WakeStrip> wakes;
    std::vector<std::array<int, 2>> joints;  // wings that enter a body, with that body
    Vec grid, xc, gcl, gcm;  // chordwise vortex and control stations, and the 2D lattice's response to slope
    double slope2d = 0;
    Vec body_normal;                      // lattice: normal velocity at the control points for a unit cross-flow (y, then z) at each body station
    std::vector<float> body_velocity[3];  // the same for the velocity at the bound vortices

    std::vector<SkinPanel> panels;  // strip by strip from the lower trailing edge around the nose, then tips and bodies
    size_t around = 0;              // panels per strip
    struct Link {
        std::array<int, 4> to{-1, -1, -1, -1};  // neighbours: before and after along the chord, before and after across it
        std::array<double, 4> distance{};
        Vec3 along, across;
    };
    std::vector<Link> links;
    struct Stencil {
        std::array<int, 3> at{-1, -1, -1};
        std::array<double, 3> weight{};
    };
    static Stencil stencil(const std::vector<Link>& links, size_t panel, size_t side, bool smooth);
    std::vector<FlatSection> flat;
    Vec skin_flap;  // share of each strip panel behind the hinge

    struct Base;
    mutable std::mutex lock;
    mutable std::shared_ptr<const Base> recent;

    double deflection(const Strip& s, const State& st) const;
    Vec3 onset(const State& s, Vec3 at) const;
    Vec3 body_wash(size_t station, Vec3 at, Vec3 cross, double source) const;
    void add_skin();
    FlatSection flat_section(const Vec& x, const Vec& z, const double* flap) const;
    std::shared_ptr<const Base> lattice_base(double stretch, double alpha) const;
    std::shared_ptr<const Base> skin_base(double stretch, double alpha) const;
    struct Field;
    Field field(double stretch, double alpha) const;
    void lattice_wake(Influence& out, double alpha) const;
    void skin_wake(Influence& out, double alpha) const;
    Loads lattice_loads(const State& st, const Influence& I, const Vec& rings, const Vec& circulation, Point& out) const;
    Loads skin_loads(const State& st, const Influence& I, const Vec& potential, const Vec& circulation, Point& out) const;
    static Vec3 wind(const State& s);
};

}  // namespace foiley
