// Cubic splines over arc length (XFoil spline.f), 0-based arrays of n points.
#pragma once
#include "core/core.hpp"

namespace foiley {

/// Tridiagonal solve: a diagonal, b sub-, c super-diagonal; d is replaced by the solution.
void trisol(double* a, const double* b, double* c, double* d, int n);
/// Slopes dx/ds of a spline with zero third derivative at the ends; a repeated s starts a new segment.
void segspl(const double* x, double* xs, const double* s, int n);
double seval(double ss, const double* x, const double* xs, const double* s, int n);
double deval(double ss, const double* x, const double* xs, const double* s, int n);
double d2val(double ss, const double* x, const double* xs, const double* s, int n);

/// A splined plane curve.
struct Curve {
    Vec s, x, y, xs, ys;
    Curve() = default;
    Curve(Vec x, Vec y);
    int n() const { return int(s.size()); }
    double px(double t) const { return seval(t, x.data(), xs.data(), s.data(), n()); }
    double py(double t) const { return seval(t, y.data(), ys.data(), s.data(), n()); }
    double dx(double t) const { return deval(t, x.data(), xs.data(), s.data(), n()); }
    double dy(double t) const { return deval(t, y.data(), ys.data(), s.data(), n()); }
    double curvature(double t) const;
    /// Arc length of the leading edge: where the surface is normal to the chord line.
    double leading_edge() const;
};

}  // namespace foiley
