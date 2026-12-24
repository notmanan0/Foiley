// Propeller design (minimum induced loss) and analysis (blade elements in a helical vortex wake), with an electric motor.
#pragma once
#include "core/json.hpp"
#include "foil/polar.hpp"

namespace foiley {

struct Rotor {
    std::string name = "Propeller";
    int blades = 2;
    double diameter = 0.3, hub = 0.03;
    struct Station {
        double r, chord, pitch;  // m, m, deg from the rotor plane
        std::string foil;
    };
    std::vector<Station> stations;  // ascending radius
    Json json() const;
    static Rotor from_json(const Json& j);
};

struct Motor {
    double kv = 1000, resistance = 0.05, no_load_current = 0.8, voltage = 11.1, gear = 1;  // rpm/V, ohm, A, V, motor : propeller
};

struct RotorPoint {
    double speed = 0, rpm = 0, thrust = 0, torque = 0, power = 0, efficiency = 0, J = 0, CT = 0, CP = 0;
    double current = 0, electric_power = 0, total_efficiency = 0;  // with a motor
    struct Element {
        double r, chord, pitch, cl, cd, alpha, re, mach, inflow, thrust_per_m;
    };
    std::vector<Element> elements;
};

struct RotorDesign {
    int blades = 2;
    double diameter = 0.3, hub = 0.03, speed = 15, rpm = 8000, thrust = 0, power = 0;  // give the thrust or the shaft power
    double cl_root = 0.6, cl_tip = 0.5;
    std::string foil;
    int stations = 24;
};

class RotorModel {
public:
    RotorModel(FoilMap foils, Air air, double ncrit = 9) : foils(std::move(foils)), air(air), ncrit(ncrit) {}
    Rotor design(const RotorDesign& d, const Progress& prog = {});
    RotorPoint at(const Rotor& r, double speed, double rpm, const Progress& prog = {});
    /// The speed where motor and propeller torque balance, at a throttle in 0..1.
    RotorPoint with_motor(const Rotor& r, const Motor& m, double speed, double throttle, const Progress& prog = {});

private:
    FoilMap foils;
    Air air;
    double ncrit;
    SectionTables tables;
    void prepare(const std::vector<Rotor::Station>& s, double speed, double rpm_lo, double rpm_hi, const Progress& prog);
};

}  // namespace foiley
