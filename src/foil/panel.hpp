// Linear-vorticity panel method for one airfoil (XFoil xpanel.f, xgeom.f).
//
// Arrays of the panel method and boundary layer are 1-based, as in XFoil: nodes 1..n run from the
// upper trailing edge around the nose to the lower one, n+1..n+nw follow the wake.
#pragma once
#include "core/core.hpp"
#include "core/spline.hpp"

namespace foiley {

struct Paneling {
    int panels = 160;
    double le_bunching = 1.0, te_ratio = 0.15;
    bool preserve = false;  // use the coordinates as panel nodes
    bool operator==(const Paneling&) const = default;
};

/// Wake shape, wake velocities and source influence dUe/dm for one angle of attack.
struct Wake {
    double alpha = 0;
    int n = 0, nw = 0, ld = 0;
    Vec x, y, s, nx, ny, apan;
    Vec q1, q2;  // tangential speed at alpha = 0 and 90 deg
    Vec dij;     // (n + nw)^2, row-major with stride ld, 1-based
};

class PanelFoil {
public:
    int n = 0;
    Vec x, y, s, xp, yp, nx, ny, apan;
    double xle = 0, yle = 0, xte = 0, yte = 0, sle = 0, chord = 0;
    double ante = 0, aste = 0, dste = 0;
    bool sharp = false;
    Vec g1, g2;  // unit vorticity at alpha = 0 and 90 deg

    PanelFoil(const Vec& xb, const Vec& yb, const Paneling& p);
    /// The wake at `alpha`; the latest ones are cached, so polars at several Reynolds numbers share them.
    std::shared_ptr<const Wake> wake(double alpha, double length_chords) const;

private:
    int ld = 0;
    Vec lu, surf;  // factored influence matrix; dGamma/dSigma of the surface sources, by columns
    std::vector<int> piv;
    mutable std::mutex cache_m;
    mutable std::vector<std::pair<double, std::shared_ptr<const Wake>>> cache;

    void pangen(const Vec& xb, const Vec& yb, const Paneling& p);
    void solve(double* b, int columns, int stride) const;
    struct Influence {
        Vec psi_g, q_g, psi_m, q_m;  // d(psi)/d(gamma), dq/d(gamma), and the same for the sources
    };
    void surface_influence(int io, double xi, double yi, double nxi, double nyi, Influence& o) const;
    void wake_influence(const Wake& w, int io, double xi, double yi, double nxi, double nyi, Influence& o) const;
    std::array<double, 4> gradient(int io, double xi, double yi) const;
    std::shared_ptr<Wake> build_wake(double alpha, double length) const;
};

}  // namespace foiley
