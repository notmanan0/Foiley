// Viscous polars with convergence recovery, polar tables for the 3D solver, and airfoil optimisation.
#pragma once
#include "foil/foil.hpp"
#include "foil/viscous.hpp"
#include <map>

namespace foiley {

enum class Sweep { Alpha, Cl, Re, Flap };

struct PolarSettings {
    FlowConditions flow;
    Paneling paneling;
    Sweep sweep = Sweep::Alpha;
    Vec values;                               // deg, CL, Reynolds number or flap deg, after `sweep`
    double alpha = 0;                         // for the Re and flap sweeps
    std::pair<double, double> hinge{0.75, 0.5};
    double flap = 0;                          // with `pressures`: the angle by which the foil's flap is already turned about `hinge` (x, y)
    bool thorough = true;                     // approach failed points from several sides
    bool pressures = false;                   // keep the pressures of every point (Polar::Point::cp)
    std::string label() const;
};

struct Polar {
    std::string foil;
    PolarSettings settings;
    struct Point : OperatingPoint {
        double flap = 0;
        std::vector<float> cp, layer;  // at chord_nodes() on top, then below; `layer`: less those of potential flow at the same lift
    };
    std::vector<Point> points;  // ascending in the swept variable
    Vec failed;
    std::string csv() const;
    std::string xfoil_text() const;
};

Vec range(double from, double to, double step);
/// Runs one polar.  Sweeps march outwards from zero lift, so every point starts from an attached neighbour; a point
/// that fails is retried from a fresh boundary layer and then approached in small steps.
/// `panels` may hold the foil's panel matrices from an earlier polar with the same paneling.
Polar run_polar(const Foil& foil, const PolarSettings& s, const Progress& prog = {}, std::shared_ptr<const PanelFoil> panels = nullptr);

struct PointDetail {
    OperatingPoint point;
    Vec x, y, cp, cp_inviscid;
    BlSide top, bottom, wake;
};
std::optional<PointDetail> run_point(const Foil& foil, const PolarSettings& s, double value, bool by_alpha);

/// Stations along the chord where section tables keep pressures. Those behind a deflected hinge turn back with the flap.
const Vec& chord_nodes();

/// How a flap works. A plain flap is computed as a deflected section; the others follow correlations of wind-tunnel tests
/// for positive (trailing edge down) angles.
enum class FlapKind { Plain, Split, Slotted, Fowler };

/// Coefficients of one section at one Reynolds number and flap angle, for any angle of attack: beyond the computed
/// range they blend into a separated flat plate (Viterna).
class SectionCurve {
public:
    struct Coefficients {
        double cl = 0, cd = 0, cm = 0, xtr_top = 1, xtr_bot = 1;
        bool extrapolated = false;
    };
    explicit SectionCurve(const Polar& p);
    /// The curve of a split, slotted or Fowler flap behind `hinge`, from that of the section without it.
    SectionCurve(const SectionCurve& clean, FlapKind kind, double hinge, double flap_deg);
    Coefficients at(double alpha_deg) const;
    /// Moment about a hinge on the parts behind it, over q c^2, positive when it pushes the trailing edge down.
    double hinge_moment(double alpha_deg, double hinge) const;
    /// What the boundary layer adds to the pressure coefficient at x/c, at the same lift.
    double layer(double alpha_deg, bool top, double x) const;
    double cl_max = 0;

private:
    static constexpr double step = 0.5, lo = -30, hi = 30;
    double a_min = 0, a_max = 0;
    std::vector<std::array<double, 5>> v;  // cl, log cd, cm, transition
    struct Pressures {
        double alpha;
        std::vector<float> cp, layer;
    };
    std::vector<Pressures> pressures;  // ascending angles
    double shift = 0, flap_load = 0;   // of a correlated flap: how far its curve lies along alpha, and its own hinge moment
    std::array<const Pressures*, 2> around(double alpha, double& t) const;
};

using FoilMap = std::map<std::string, Foil>;

/// Section curves on a fixed grid of Reynolds numbers (factors of two), flap angles (steps of 5 degrees) and Mach numbers,
/// computed when first needed and shared by every study with the same flow settings.
class SectionTables {
public:
    /// What a caller will ask for; hinge 0 is a section without a flap.
    struct Need {
        std::string foil;
        double hinge = 0, re = 1e6, flap = 0, mach = 0;
        FlapKind kind = FlapKind::Plain;
    };
    /// Up to eight curves with their weights.
    struct View {
        std::array<const SectionCurve*, 8> curve{};
        std::array<double, 8> weight{};
        SectionCurve::Coefficients at(double alpha_deg) const;
        double cl_max() const;
        double hinge_moment(double alpha_deg, double hinge) const;
        double layer(double alpha_deg, bool top, double x) const;
    };
    /// The Mach number of `flow` is not used: each need has its own.
    void prepare(const FoilMap& foils, const std::vector<Need>& needs, const FlowConditions& flow, const Progress& prog);
    View view(const Need& n) const;

private:
    struct Key {
        std::string foil;
        double hinge;
        int flap, re, mach;
        FlapKind kind;
        auto operator<=>(const Key&) const = default;
    };
    std::array<double, 3> settings{-1, 0, 0};
    std::map<Key, SectionCurve> curves;
    static std::vector<std::pair<Key, double>> corners(const Need& n);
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
