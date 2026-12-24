// Influence coefficients shared by the lattice and the surface method.
//
// Only the trailing vortices depend on the wind's direction, and they carry one unknown circulation per strip. The matrix
// for a wake along the x axis is therefore factorised once per Mach number; every wind direction is then a correction of
// low rank that costs a system of one equation per strip.
#pragma once
#include "aero/solver.hpp"

namespace foiley {

/// Pressure coefficient from 1 - (v / v0)^2 in isentropic flow.
inline double pressure(double gain, double mach) {
    const double m2 = mach * mach;
    return m2 > 1e-6 ? std::expm1(3.5 * std::log1p(std::max(0.2 * m2 * gain, -0.99))) / (0.7 * m2) : gain;
}

/// Span positions at which one half of a wing passes through another wing that does not lie along it.
Vec wing_crossings(const Plane& plane, size_t wing, bool port);

/// Factorised matrix. On an aircraft whose halves mirror each other it falls apart into a symmetric and an antisymmetric part
/// of half the size, which take a quarter of the work.
class Factor {
public:
    struct Mirror {
        std::vector<int> partner;  // of each unknown, possibly itself; empty: no symmetry
        Vec sign;                  // of the partner's strength in a symmetric flow
    };
    Factor() = default;
    /// `rows` holds the matrix by rows. Each output is a weighted sum of unknowns; response() gives them for a unit right-hand side.
    Factor(Vec rows, size_t n, const Mirror& mirror, const std::vector<std::vector<std::pair<size_t, double>>>& outputs);
    void solve(Vec& b) const;
    const Vec& response() const { return out; }  // [output + right-hand side * outputs]

private:
    struct Part {
        std::vector<int> index;  // of the unknowns that stand for a pair
        Lu lu;                   // of the transposed matrix
    };
    Mirror mirror;
    Part part[2];
    Vec out;
};

struct AeroModel::Base {
    double stretch = 1, alpha = 0;  // Prandtl-Glauert; the angle matters near the ground only
    Factor matrix;                  // its response: circulation of the strips for a unit right-hand side, wake along x
    Vec sense;                      // surface method: the same for a unit normal onset flow
    Vec wake;                       // [panel + strip n]: the part of the matrix that the wake along x contributes
    std::vector<float> velocity[3];  // lattice: at the bound vortices and body stations, of each ring without its wake
    std::vector<float> source;       // surface method, by rows: potential of the sources
};

struct AeroModel::Influence {
    std::shared_ptr<const Base> base;
    Vec3 wind;
    Vec wake;                   // [panel + strip n]: change of the matrix for this wind
    Vec wake_velocity[3];       // lattice: of the trailing vortices at the bound vortices and body stations
    Vec trefftz;                // [i + j ns]: normal wash times width at strip i in the far wake of strip j
    std::vector<Link> links;    // surface method: without the neighbours across a wake
    /// Surface method: the wake of one wing where it passes through another part. Inside that part the potential is zero below the
    /// sheet and, above it, the circulation of the sheet: a constant on either side, so that there is no flow inside.
    struct Sheet {
        // per panel: the strip whose wake is nearest, and with the next one the shares that give a smooth circulation, for velocities
        std::vector<std::array<std::pair<int, double>, 2>> value;
        std::vector<char> shared;  // whether both halves of the wing have an equal part in it
        std::vector<float> above;  // 1 above the sheet, 0 below; inside a body it grows along the chord of the wing
    };
    std::vector<Sheet> sheets;
    Lu lu;                      // one equation per strip

    /// Circulation of the strips for a normal onset flow (-V.n at each panel).
    Vec circulation(const Vec& normal) const;
    /// Strengths of all panels, given their circulation.
    Vec strengths(const Vec& normal, const Vec& circulation) const;
    /// The right-hand side.
    Vec load(const Vec& normal) const;
};

}  // namespace foiley
