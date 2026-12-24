// Forward-mode automatic differentiation: a value and N partial derivatives.
#pragma once
#include <cmath>

namespace foiley {

template <int N>
struct Dual {
    double v = 0, d[N] = {};
    Dual() = default;
    Dual(double x) : v(x) {}
    static Dual var(double x, int slot) {
        Dual r(x);
        r.d[slot] = 1;
        return r;
    }
    /// f(this) given f and f' at the value.
    Dual chain(double f, double df) const {
        Dual r;
        r.v = f;
        for (int i = 0; i < N; i++) r.d[i] = df * d[i];
        return r;
    }
    Dual& operator+=(const Dual& b) { return *this = *this + b; }

    friend Dual operator+(const Dual& a, const Dual& b) {
        Dual r;
        r.v = a.v + b.v;
        for (int i = 0; i < N; i++) r.d[i] = a.d[i] + b.d[i];
        return r;
    }
    friend Dual operator-(const Dual& a, const Dual& b) {
        Dual r;
        r.v = a.v - b.v;
        for (int i = 0; i < N; i++) r.d[i] = a.d[i] - b.d[i];
        return r;
    }
    friend Dual operator*(const Dual& a, const Dual& b) {
        Dual r;
        r.v = a.v * b.v;
        for (int i = 0; i < N; i++) r.d[i] = a.d[i] * b.v + a.v * b.d[i];
        return r;
    }
    friend Dual operator/(const Dual& a, const Dual& b) {
        Dual r;
        double q = 1 / b.v;
        r.v = a.v * q;
        for (int i = 0; i < N; i++) r.d[i] = (a.d[i] - r.v * b.d[i]) * q;
        return r;
    }
    Dual operator-() const { return chain(-v, -1); }
    friend Dual operator+(const Dual& a, double b) {
        Dual r = a;
        r.v += b;
        return r;
    }
    friend Dual operator+(double a, const Dual& b) { return b + a; }
    friend Dual operator-(const Dual& a, double b) { return a + -b; }
    friend Dual operator-(double a, const Dual& b) { return b.chain(a - b.v, -1); }
    friend Dual operator*(const Dual& a, double b) { return a.chain(a.v * b, b); }
    friend Dual operator*(double a, const Dual& b) { return b * a; }
    friend Dual operator/(const Dual& a, double b) { return a.chain(a.v / b, 1 / b); }
    friend Dual operator/(double a, const Dual& b) { return b.chain(a / b.v, -a / (b.v * b.v)); }

    friend Dual sqrt(const Dual& a) {
        double s = std::sqrt(a.v);
        return a.chain(s, s > 0 ? 0.5 / s : 0);
    }
    friend Dual log(const Dual& a) { return a.chain(std::log(a.v), 1 / a.v); }
    friend Dual exp(const Dual& a) {
        double e = std::exp(a.v);
        return a.chain(e, e);
    }
    friend Dual tanh(const Dual& a) {
        double t = std::tanh(a.v);
        return a.chain(t, 1 - t * t);
    }
    friend Dual pow(const Dual& a, double p) {
        double f = std::pow(a.v, p);
        return a.chain(f, a.v != 0 ? p * f / a.v : 0);
    }
    /// b^e for a positive constant b.
    friend Dual pow(double b, const Dual& e) {
        double f = std::pow(b, e.v);
        return e.chain(f, f * std::log(b));
    }
};

template <class T>
T sq(const T& a) {
    return a * a;
}
/// Clamps the value but keeps the sensitivities, so Newton can leave the limit again.
template <int N>
Dual<N> at_least(Dual<N> a, double lo) {
    if (a.v < lo) a.v = lo;
    return a;
}
template <int N>
Dual<N> at_most(Dual<N> a, double hi) {
    if (a.v > hi) a.v = hi;
    return a;
}

}  // namespace foiley
