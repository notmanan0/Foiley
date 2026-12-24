// Viscous polars with convergence recovery, polar tables for the 3D solver, and airfoil optimisation.
#pragma once
#include "foil/foil.hpp"
#include "foil/viscous.hpp"

namespace foiley {

enum class Sweep { Alpha, Cl, Re, Flap };

struct PolarSettings {
    FlowConditions flow;
    Paneling paneling;
    Sweep sweep = Sweep::Alpha;
    Vec values;                               // deg, CL, Reynolds number or flap deg, after `sweep`
    double alpha = 0;                         // for the Re and flap sweeps
    std::pair<double, double> hinge{0.75, 0.5};
    bool thorough = true;                     // approach failed points from several sides
    std::string label() const;
};

struct Polar {
    std::string foil;
    PolarSettings settings;
    struct Point : OperatingPoint {
        double flap = 0;
    };
    std::vector<Point> points;  // ascending in the swept variable
    Vec failed;
    std::string csv() const;
    std::string xfoil_text() const;
};

Vec range(double from, double to, double step);
/// Runs one polar.  Sweeps march outwards from zero lift, so every point starts from an attached neighbour; a point
/// that fails is retried from a fresh boundary layer and then approached in small steps.
Polar run_polar(const Foil& foil, const PolarSettings& s, const Progress& prog = {});

struct PointDetail {
    OperatingPoint point;
    Vec x, y, cp, cp_inviscid;
    BlSide top, bottom, wake;
};
std::optional<PointDetail> run_point(const Foil& foil, const PolarSettings& s, double value, bool by_alpha);

/// Section coefficients over angle of attack, log Reynolds number and flap angle for one airfoil, valid for any
/// angle: beyond the computed range the table blends into a separated flat plate (Viterna).
class SectionTable {
public:
    struct Coefficients {
        double cl, cd, cm, xtr_top, xtr_bot;
        bool extrapolated;
    };
    Coefficients at(double alpha_deg, double re, double flap = 0) const;
    /// Drag at a lift coefficient on the attached branch.
    Coefficients at_cl(double cl, double re, double flap = 0) const;
    double alpha0(double re, double flap = 0) const;
    double cl_max(double re, double flap = 0) const;
    static SectionTable build(const Foil& foil, const FlowConditions& flow, double re_min, double re_max, const Vec& flaps, const Progress& prog);

private:
    struct Row {
        double a0 = 0, clmax = 0, a_lo = 0, a_hi = 0, a_min = 0, a_max = 0;
        std::vector<std::array<double, 5>> v;
    };
    static constexpr double step = 0.5, lo = -30, hi = 30;
    Vec log_re, flaps;
    std::vector<Row> rows;  // [flap][re]
    static Row tabulate(const Polar& p);
    template <class F>
    Coefficients blend(double re, double flap, F f) const;
};

struct DesignPoint {
    double value = 0.5, re = 1e6, weight = 1;
    bool by_alpha = false;
};
struct OptimiseSettings {
    std::vector<DesignPoint> points;
    FlowConditions flow;
    int order = 5, generations = 30, population = 0;  // 0: from the number of variables
    double min_thickness = 0, spar_x = 0, spar_thickness = 0, min_cm = -1e9, min_cl_max = 0;
    double spread = 0.02;
};
struct OptimiseResult {
    Foil foil;
    double score = 0, initial = 0;
    int evaluations = 0;
    Vec history;
};
/// Minimises the weighted drag of the design points with CMA-ES over CST weights.
OptimiseResult optimise(const Foil& start, const OptimiseSettings& s, const Progress& prog = {},
                        const std::function<void(const OptimiseResult&)>& report = {});

/// Changes the foil so that its inviscid speed at `alpha` follows `target(surface, x, q)` (surface 0 upper, 1 lower).
Foil inverse_design(const Foil& start, double alpha_deg, const std::function<double(int, double, double)>& target, int iterations = 8);

}  // namespace foiley
