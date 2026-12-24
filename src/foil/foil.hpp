// Airfoil geometry: files, generators, design operations.
#pragma once
#include "core/core.hpp"
#include "core/spline.hpp"

namespace foiley {

/// Coordinates run from the upper trailing edge around the nose to the lower trailing edge, at unit chord.
struct Foil {
    std::string name;
    Vec x, y;
    std::optional<std::pair<double, double>> hinge;  // x/c and height within the section (0 bottom, 1 top)

    struct Props {
        double thickness, x_thickness, camber, x_camber, le_radius, te_gap, te_angle, area;
    };
    Props props() const;
    int nose() const;
    /// Upper and lower ordinates at x/c.
    std::pair<Vec, Vec> surfaces(const Vec& xc) const;
    double camber(double xc) const;
    double camber_slope(double xc) const;
    double thickness(double xc) const;
    void check() const;

    // design operations; each returns a new foil
    Foil flapped(double x_hinge, double y_rel, double deg) const;
    Foil normalized() const;
    Foil with_te_gap(double gap, double blend = 0.5) const;
    Foil with_nose_radius(double factor, double blend = 0.1) const;
    Foil scaled(double thickness_factor, double camber_factor) const;
    Foil with_high_points(double x_thickness, double x_camber) const;
    static Foil blend(const Foil& a, const Foil& b, double t);

    static Foil load(const std::string& path);
    static Foil parse(const std::string& text, const std::string& fallback_name);
    std::string dat() const;

    /// 4-digit, 5-digit (also reflexed), modified (0012-64), 16-, 6- and 6A-series; "closed TE" and "a=0.5" suffixes.
    static Foil naca(const std::string& designation);
    /// A NACA designation or else a file.
    static Foil find(const std::string& name_or_path);
    static Foil from_surfaces(std::string name, const Vec& x, const Vec& upper, const Vec& lower);
};

/// Class-shape transformation (Kulfan): sqrt(x)(1-x) times a Bernstein polynomial per side.
struct Cst {
    Vec upper, lower;
    double te_upper = 0, te_lower = 0;
    Foil foil(const std::string& name) const;
    static Cst fit(const Foil& f, int order);
};

struct Parsec {
    double r_le = 0.0155, x_up = 0.30, z_up = 0.06, zxx_up = -0.45, x_lo = 0.30, z_lo = -0.06, zxx_lo = 0.45;
    double z_te = 0, dz_te = 0.0025, alpha_te = 0, beta_te = 16;
    Foil foil(const std::string& name) const;
};

/// Karman-Trefftz section, whose potential flow is known exactly.
struct KarmanTrefftz {
    double x_center = 0.08, y_center = 0.05, te_angle = 10;
    Foil foil(const std::string& name) const;
    double lift(double alpha_deg) const;
};

/// Solves a dense square system in place (partial pivoting); b holds the solution afterwards.
void solve_dense(std::vector<Vec>& a, Vec& b);
/// Least-squares solution of a tall system.
Vec least_squares(const std::vector<Vec>& a, const Vec& b);

}  // namespace foiley
