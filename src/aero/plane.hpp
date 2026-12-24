// Aircraft geometry: wings from sections, bodies from frames, control surfaces, propellers and masses.
// Axes: x aft, y to starboard, z up. Lengths in metres, angles in degrees.
#pragma once
#include "aero/rotor.hpp"
#include "core/json.hpp"
#include "foil/polar.hpp"

namespace foiley {

/// The kinds of flap as files and the command line name them.
std::string flap_name(FlapKind k);
FlapKind flap_kind(const std::string& name);

struct Section {
    double y = 0, chord = 0.2, offset = 0;  // y along the developed span; offset of the leading edge
    double dihedral = 0, twist = 0;         // dihedral outboard of the section; twist about its quarter chord
    std::string foil, foil_left;            // foil_left empty: the same on both sides
    double ei = 0, gj = 0;                  // stiffness in bending (up and down) and in twist, N m^2; 0: rigid
};

struct PointMass {
    std::string tag;
    double mass = 0;
    Vec3 position;
};

/// Control surface between two stations of a wing. `hinge` 0 turns the whole chord (an all-moving tail).
struct Flap {
    std::string control;
    double from = 0, to = 1e9, hinge = 0.75;
    double gain = 1;           // deflection per degree of the control, positive trailing edge down
    bool differential = false;  // opposite on the port side (ailerons)
    FlapKind kind = FlapKind::Plain;
};

enum class WingKind { Main, Elevator, Fin, Other };

/// How a loaded wing half has moved from its unloaded shape: its elastic axis, and the rotation (vector) of its sections.
struct Bend {
    Vec y;
    std::vector<Vec3> move, turn;
};

/// A section placed in the aircraft: chord vector (leading to trailing edge) and the direction of its upper side.
struct Frame {
    Vec3 le, chord, up;
    double y = 0;
};

struct Wing {
    std::string name = "Wing";
    WingKind kind = WingKind::Main;
    std::vector<Section> sections;
    std::vector<Flap> flaps;
    Vec3 position;
    double rx = 0, ry = 0, rz = 0;  // rx 90 turns a one-sided wing into a fin; ry is the incidence
    bool two_sided = true, left_half = false;
    double mass = 0;
    std::vector<PointMass> point_masses;  // relative to `position`
    double elastic_axis = 0.35;           // share of the chord about which the wing twists
    Bend bend[2];                         // starboard, port; set by the aeroelastic solution and not saved

    std::vector<bool> sides() const;  // true: port
    bool flexible() const;
    /// The frame at developed span position y.
    Frame frame(double y, bool port) const;
    Vec3 to_plane(Vec3 p) const;
    /// Builds the port half only, turned about z by the tilt, as xflr5 and flow5 do with one-sided wings.
    void make_left_half();
    double span(bool projected = false) const;
    double area(bool projected = false) const;
    double mac() const;
    const std::string& foil(size_t section, bool port) const;
};

struct BodyFrame {
    double x = 0, z = 0, half_width = 0, half_height = 0;
};
struct Body {
    std::string name = "Fuselage";
    Vec3 position;
    std::vector<BodyFrame> frames;
    double exponent = 2;  // of the super-elliptic cross-section
    double mass = 0;

    BodyFrame at(double x) const;  // x relative to `position`
    double length() const { return frames.size() < 2 ? 0 : frames.back().x - frames.front().x; }
    /// Perimeter and area of a cross-section.
    std::pair<double, double> section(const BodyFrame& f) const;
    double wetted_area() const;
    Vec3 surface(double x, double angle) const;
    static Body from_stl(const std::string& path, double scale);
    /// From the control points of a NURBS surface, frame by frame along x, as xflr5 and flow5 store bodies.
    static Body from_nurbs(std::string name, Vec3 position, std::vector<std::vector<Vec3>> frames, int degree_x, int degree_round);
    static Body from_points(std::string name, const std::vector<std::array<Vec3, 3>>& triangles);
};

struct Propeller {
    std::string name = "Propeller";
    Vec3 position;
    double diameter = 0.25, thrust = 0, rpm = 0;  // thrust in N at the condition analysed
    double efficiency = 0.75;                     // of the disc, for the torque
    bool clockwise = true;                        // seen from behind
    double pitch = 0, yaw = 0;                    // of the thrust line, deg: up and to starboard
    std::optional<Rotor> rotor;                   // the blades: then thrust and torque follow from the speed and the rpm
    Vec3 forward() const;
};

struct Inertia {
    double mass = 0;
    Vec3 cog;
    double ixx = 0, iyy = 0, izz = 0, ixz = 0, ixy = 0, iyz = 0;  // about the CoG; ixz = sum m x z
};


struct Plane {
    std::string name = "Plane", description;
    std::vector<Wing> wings;
    std::vector<Body> bodies;
    std::vector<Propeller> propellers;
    std::vector<PointMass> point_masses;

    void check(const FoilMap& foils) const;
    const Wing& main_wing() const;
    /// Adds an xflr5 fin: one, a pair at -y and +y that shares the mass, or one above and below the plane.
    void add_fin(Wing fin, bool pair, bool symmetric);
    std::vector<std::string> controls() const;
    Inertia inertia(const FoilMap& foils) const;
    static Plane glider(const std::string& wing_foil, const std::string& tail_foil);

    Json json() const;
    static Plane from_json(const Json& j);
    /// xflr5 / flow5 plane XML.
    static Plane from_xml(const std::string& text);
    std::string avl(const FoilMap& foils, double mach = 0) const;
    std::string stl(const FoilMap& foils) const;
};

}  // namespace foiley
