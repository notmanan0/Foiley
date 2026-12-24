// Coupled panel / integral boundary-layer solution of one airfoil (XFoil's formulation).
#pragma once
#include "foil/closure.hpp"
#include "foil/panel.hpp"
#include <tuple>

namespace foiley {

struct FlowConditions {
    double re = 1e6, mach = 0, ncrit = 9, ncrit_bot = 0;  // 0: as on top
    double xtr_top = 1, xtr_bot = 1, wake_length = 1;
    int re_type = 1, mach_type = 1;  // 1 constant, 2 ~ 1/sqrt(CL), 3 (Re only) ~ 1/CL
    int max_iter = 100;
    bool viscous = true;
};

struct OperatingPoint {
    double alpha = 0, cl = 0, cd = 0, cdp = 0, cm = 0, xtr_top = 1, xtr_bot = 1, cpmin = 0, re = 0, mach = 0;
    int iterations = 0;
};

struct BlSide {
    Vec x, ue, dstar, theta, h, cf, n;
};

class ViscousSolver {
public:
    ViscousSolver(std::shared_ptr<const PanelFoil> foil, const FlowConditions& c);
    /// Solves at an angle of attack (deg) or a lift coefficient, starting from the last solution.
    std::optional<OperatingPoint> solve(bool by_alpha, double value, int max_iter, const Progress& prog = {}, bool patient = false);
    void reset() { started = false; }
    void set_re(double re) { c.re = re; }
    Vec cp(bool viscous) const;
    BlSide side(int k) const;  // 1 upper, 2 lower, 3 wake

private:
    std::shared_ptr<const PanelFoil> f;
    std::shared_ptr<const Wake> w;
    FlowConditions c;
    bool started = false, by_alpha = true;
    int n = 0, nt = 0;
    double alpha = 0, cl = 0, cm = 0, cl_target = 0, cl_a = 0, cl_msq = 0, mach = 0, mach_cl = 0, re = 0, re_cl = 0;
    Vec qinv, qinv_a, qvis, gam, gam_a, wgap;

    // boundary-layer stations [side][2..nbl]
    struct Side {
        std::vector<int> pan;
        double vti = 1;
        int te = 0, nbl = 0, itran = 0, iv0 = 0;
        double xtr = 1;
        Vec xi, ue, uinv, uinv_a, th, ds, ct, mass, tau;
    } sd[3];
    int ist = 0, nsys = 0, ldm = 0;
    double sst = 0, sst_go = 0, sst_gp = 0;

    bl::Gas<bl::Local> gas;
    bl::Station<bl::Local> c1, c2;
    bool simi = false, tran = false, turb = false, wake = false;
    double xiforc = 0, ncrit = 9;
    std::tuple<bl::Pair, bl::Down> xt;  // transition point
    struct Block {
        double a[4][4], b[3][4], x[3], ms[3], re[3], r[4];
    } sys;

    using Mat32 = std::array<std::array<double, 2>, 3>;
    std::vector<Mat32> va, vb, vdel;
    double vz[3][2];
    std::vector<float> vm;  // the Newton matrix only gives a direction, so single precision will do
    Vec uem;
    double rms = 0, xtr_x[3] = {0, 0, 0};

    void scale(double cl);
    void inviscid();
    void forces(const Vec& g, const Vec& ga);
    void find_stagnation();
    void map_stations();
    void arc_lengths();
    void move_stagnation();
    void gas_state();
    void trip(int is);
    void primary(double xi, double ami, double cti, double thi, double dsi, double dsw, double ue);
    template <class V>
    void transition();
    template <class V>
    void interval_system();
    void te_system(double cte, double tte, double dte);
    std::array<double, 3> te_values() const;
    void march(bool initial);
    void influence();
    Vec influence_times(const Vec& v) const;
    void assemble();
    void eliminate();
    void update();
};

}  // namespace foiley
