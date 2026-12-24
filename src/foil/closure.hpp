// Integral boundary-layer closure (Drela & Giles) with automatic sensitivities.
#pragma once
#include "core/core.hpp"
#include "core/dual.hpp"

namespace foiley::bl {

/// Derivative slots of one station (Local) and of an interval between stations 1 and 2 (Pair).
/// Slot S holds the shear stress root sqrt(Ctau), or the amplification N where the flow is laminar.
enum { S, T, D, U, LMS, LRE, NLOCAL };
enum { S1, T1, D1, U1, S2, T2, D2, U2, X, MS, RE, NPAIR };
using Local = Dual<NLOCAL>;
using Pair = Dual<NPAIR>;
/// Station 2's variables alone, which is all that marching downstream needs.
using Down = Dual<4>;
enum Kind { Similarity, Laminar, Turbulent, WakeFlow };

inline constexpr double GA = 6.70, GB = 0.75, GC = 18.0, CTC = 0.5 / (GA * GA * GB), SCC = 5.6, DLC = 0.9;
/// Sutherland's constant over the stagnation temperature.
inline constexpr double HVRAT = 0.35;

/// Free-stream quantities; they depend on Mach^2 and Re only.
template <class V>
struct Gas {
    V tk = 0, hinv = 0, rst = 1, rey = 1e6;
};

template <class V>
struct Station {
    V x = 0, u = 0, t = 0, d = 0, s = 0, n = 0;  // n: amplification
    double dw = 0;                               // displacement of the blunt trailing edge's dead air
    V h, hk, m, r, rt, hs, hc, us, cq, cf, di, de;
    static constexpr int NF = 18;
    static constexpr V Station::*fields[NF] = {&Station::x,  &Station::u,  &Station::t,  &Station::d,  &Station::s,  &Station::n,
                                             &Station::h,  &Station::hk, &Station::m,  &Station::r,  &Station::rt, &Station::hs,
                                             &Station::hc, &Station::us, &Station::cq, &Station::cf, &Station::di, &Station::de};

    void kinematics(const Gas<V>& g) {
        V u2 = u * u, he = 1.0 - 0.5 * u2 * g.hinv;
        m = u2 * g.hinv / (0.4 * he);
        r = g.rst * pow(1.0 + 0.2 * m, -2.5);
        h = d / t;
        V visc = he * sqrt(he) * (1 + HVRAT) / (he + HVRAT) / g.rey;
        hk = (h - 0.29 * m) / (1.0 + 0.113 * m);
        rt = r * u * t / visc;
    }
    void secondary(Kind k);
};

template <class V>
V hstar_laminar(const V& hk) {
    if (hk.v < 4.35) {
        V a = hk - 4.35;
        return (0.0111 - 0.0278 * a) * a * a / (hk + 1.0) + 1.528 - 0.0002 * sq(a * hk);
    }
    return 0.015 * sq(hk - 4.35) / hk + 1.528;
}

template <class V>
V hstar_turbulent(const V& hk, const V& rt, const V& m) {
    V ho = rt.v > 400 ? 3.0 + 400.0 / rt : V(4.0), rz = rt.v > 200 ? rt : V(200.0), hs;
    if (hk.v < ho.v) {
        V hr = (ho - hk) / (ho - 1.0);
        hs = (0.5 - 4.0 / rz) * hr * hr * 1.5 / (hk + 0.5) + 1.5 + 4.0 / rz;
    } else {
        V g = log(rz), dh = hk - ho;
        hs = dh * dh * (0.007 * g / sq(dh + 4.0 / g) + 0.015 / hk) + 1.5 + 4.0 / rz;
    }
    return (hs + 0.028 * m) / (1.0 + 0.014 * m);
}

template <class V>
V cf_laminar(const V& hk, const V& rt) {
    if (hk.v < 5.5) {
        V a = 5.5 - hk;
        return (0.0727 * a * a * a / (hk + 1.0) - 0.07) / rt;
    }
    return (0.015 * sq(1.0 - 1.0 / (hk - 4.5)) - 0.07) / rt;
}

template <class V>
V cf_turbulent(const V& hk, const V& rt, const V& m) {
    V fc = sqrt(1.0 + 0.2 * m), g = at_least(log(rt / fc), 3.0);
    V c = 0.3 * exp(at_least(-1.33 * hk, -20.0) - (1.74 + 0.31 * hk) * log(g / 2.3026));
    return (c + 1.1e-4 * (tanh(4.0 - hk / 0.875) - 1.0)) / fc;
}

template <class V>
V skin_friction(Kind k, const V& hk, const V& rt, const V& m) {
    if (k == WakeFlow) return 0.0;
    V l = cf_laminar(hk, rt);
    if (k != Turbulent) return l;
    V t = cf_turbulent(hk, rt, m);
    return l.v > t.v ? l : t;
}

template <class V>
V dissipation_laminar(const V& hk, const V& rt) {
    if (hk.v < 4) return (0.00205 * pow(4.0 - hk, 5.5) + 0.207) / rt;
    V b = sq(hk - 4.0);
    return (0.207 - 0.0016 * b / (1.0 + 0.02 * b)) / rt;
}

template <class V>
void Station<V>::secondary(Kind k) {
    hk = at_least(hk, k == WakeFlow ? 1.00005 : 1.05);
    hc = m * (0.064 / (hk - 0.8) + 0.251);
    hs = k <= Laminar ? hstar_laminar(hk) : hstar_turbulent(hk, rt, m);
    us = 0.5 * hs * (1.0 - (hk - 1.0) / (GB * h));
    if (k != WakeFlow && us.v > 0.95) us = 0.98;
    if (k == WakeFlow && us.v > 0.99995) us = 0.99995;

    V hkc = hk - 1.0;
    if (k == Turbulent) {
        hkc = hkc - GC / rt;
        if (hkc.v < 0.01) hkc = 0.01;
    }
    cq = sqrt(CTC * hs * (hk - 1.0) * hkc * hkc / ((1.0 - us) * h * hk * hk));
    cf = skin_friction(k, hk, rt, m);

    if (k <= Laminar) {
        di = dissipation_laminar(hk, rt);
    } else {
        di = 0.0;
        if (k == Turbulent) {  // wall layer, faded out where the profile separates
            V hmin = 2.1 / log(rt);
            di = cf_turbulent(hk, rt, m) * us / hs * (0.5 + 0.5 * tanh((hk - 1.0) / hmin));
        }
        V w = 0.995 - us;  // outer layer, and the laminar stress in it
        di += (s * s * w + 0.15 * w * w / rt) * 2.0 / hs;
        V l = k == Turbulent ? dissipation_laminar(hk, rt) : 2.2 * sq(1.0 - 1.0 / hk) / hk / (hstar_laminar(hk) * rt);
        if (l.v > di.v) di = l;
        if (k == WakeFlow) di = 2.0 * di;  // two halves
    }
    de = (3.15 + 1.72 / (hk - 1.0)) * t + d;
    if (de.v > 12 * t.v) de = 12.0 * t;
}

/// Envelope e^n amplification rate dN/dx (Drela & Giles).
template <class V>
V amplification(const V& hk, const V& th, const V& rt) {
    const double w = 0.08;
    V hm = 1.0 / (hk - 1.0);
    V gc = 2.492 * pow(hm, 0.43) + 0.7 * (tanh(14.0 * hm - 9.24) + 1.0), g = log(rt) / 2.3025851;
    if (g.v < gc.v - w) return 0.0;
    V q = (g - gc + w) / (2 * w), ramp = q.v >= 1 ? V(1.0) : q * q * (3.0 - 2.0 * q);
    V dadr = 0.028 * (hk - 1.0) - 0.0345 * exp(-sq(3.87 * hm - 2.52));
    V af = -0.05 + hm * (2.7 + hm * (-5.5 + 3.0 * hm));
    return af * dadr / th * ramp;
}

/// Mean amplification rate of an interval, with a small push so that N always reaches Ncrit cleanly.
template <class V>
V mean_amplification(const Station<V>& a, const V& n1, const V& hk2, const V& t2, const V& rt2, const V& n2, double ncrit) {
    V a1 = amplification(a.hk, a.t, a.rt), a2 = amplification(hk2, t2, rt2), q = 0.5 * (a1 * a1 + a2 * a2);
    V ax = q.v > 0 ? sqrt(q) : V(0.0);
    V left = at_most(20.0 * (ncrit - 0.5 * (n1 + n2)), 20.0);
    return ax + 0.002 * (left.v > 0 ? exp(-left) : V(1.0)) / (a.t + t2);
}

/// Residuals of the amplification or shear-lag, momentum and shape-parameter equations between a and b.
template <class V>
std::array<V, 3> interval(Kind k, const Station<V>& a, const Station<V>& b, double ncrit) {
    V xl = 1.0, ul = 1.0, tl = 0.0, hl = 0.0;
    if (k != Similarity) xl = log(b.x / a.x), ul = log(b.u / a.u), tl = log(b.t / a.t), hl = log(b.hs / a.hs);
    // upwinding: central where Hk changes slowly, backward Euler across transition
    V lr = (b.hk - 1.0) / (a.hk - 1.0);
    if (lr.v < 0) lr = -lr;
    V hd = (k == WakeFlow ? 1.0 : 5.0) / sq(b.hk), w = 1.0 - 0.5 * exp(-at_most(sq(log(lr)), 15.0) * hd);
    auto up = [&](const V& p, const V& q) { return p + w * (q - p); };
    auto mean = [](const V& p, const V& q) { return 0.5 * (p + q); };
    std::array<V, 3> r;

    if (k == Similarity) {
        r[0] = b.n;
    } else if (k == Laminar) {
        r[0] = b.n - a.n - mean_amplification(a, a.n, b.hk, b.t, b.rt, b.n, ncrit) * (b.x - a.x);
    } else {
        double ald = k == WakeFlow ? DLC : 1.0;
        V s = up(a.s, b.s), cq = up(a.cq, b.cq), cf = up(a.cf, b.cf), hk = up(a.hk, b.hk);
        V us = mean(a.us, b.us), de = mean(a.de, b.de), d = mean(a.d, b.d), hkc = hk - 1.0;
        if (k == Turbulent) {
            hkc = hkc - GC / mean(a.rt, b.rt);
            if (hkc.v < 0.01) hkc = 0.01;
        }
        V uq = (0.5 * cf - sq(hkc / (GA * ald * hk))) / (GB * d), dx = b.x - a.x;
        r[0] = SCC * 1.333 / (1.0 + us) * (cq - s * ald) * dx + 2.0 * de * (uq * dx - ul - log(b.s / a.s));
    }
    V ha = mean(a.h, b.h), hwa = 0.5 * (a.dw / a.t + b.dw / b.t), xa = a.x / a.t, xb = b.x / b.t;
    V cfm = skin_friction(k, mean(a.hk, b.hk), mean(a.rt, b.rt), mean(a.m, b.m));
    V cfx = 0.5 * cfm * (a.x + b.x) / (a.t + b.t) + 0.25 * (a.cf * xa + b.cf * xb);
    r[1] = tl + (ha + 2.0 - mean(a.m, b.m) + hwa) * ul - 0.5 * xl * cfx;
    r[2] = hl + (2.0 * (a.hc + b.hc) / (a.hs + b.hs) + 1.0 - ha - hwa) * ul + xl * (0.5 * up(a.cf * xa, b.cf * xb) - up(a.di * xa, b.di * xb));
    return r;
}

}  // namespace foiley::bl
