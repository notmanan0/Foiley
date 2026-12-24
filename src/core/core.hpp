// Shared basics: errors, 3-vectors, a thread pool, cancellable progress, interpolation, atmosphere.
#pragma once
#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <exception>
#include <functional>
#include <memory>
#include <mutex>
#include <numbers>
#include <optional>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace foiley {

using Vec = std::vector<double>;
using std::numbers::pi;
inline constexpr double rad = pi / 180.0;

struct Error : std::runtime_error {
    using std::runtime_error::runtime_error;
};
struct Cancelled : Error {
    Cancelled() : Error("cancelled") {}
};

std::string fmt(const char* f, ...)
#ifdef __GNUC__
    __attribute__((format(printf, 1, 2)))
#endif
    ;
std::string lower(std::string s);
std::string trim(std::string_view s);
std::vector<std::string> split(std::string_view s, std::string_view separators);
std::string read_file(const std::string& path);
/// Writes to a temporary file and renames it, so a crash never leaves half a file.
void write_file(const std::string& path, std::string_view text);

struct Vec3 {
    double x = 0, y = 0, z = 0;
    double& operator[](int i) { return i == 0 ? x : i == 1 ? y : z; }
    double operator[](int i) const { return i == 0 ? x : i == 1 ? y : z; }
    Vec3 operator+(Vec3 o) const { return {x + o.x, y + o.y, z + o.z}; }
    Vec3 operator-(Vec3 o) const { return {x - o.x, y - o.y, z - o.z}; }
    Vec3 operator-() const { return {-x, -y, -z}; }
    Vec3 operator*(double k) const { return {x * k, y * k, z * k}; }
    Vec3 operator/(double k) const { return *this * (1.0 / k); }
    Vec3& operator+=(Vec3 o) { return *this = *this + o; }
    Vec3& operator-=(Vec3 o) { return *this = *this - o; }
    double dot(Vec3 o) const { return x * o.x + y * o.y + z * o.z; }
    Vec3 cross(Vec3 o) const { return {y * o.z - z * o.y, z * o.x - x * o.z, x * o.y - y * o.x}; }
    double norm() const { return std::sqrt(dot(*this)); }
    Vec3 unit() const {
        double n = norm();
        return n > 0 ? *this / n : *this;
    }
    /// Rotated by `angle` radians about the unit vector `axis`.
    Vec3 rotated(Vec3 axis, double angle) const {
        double c = std::cos(angle), s = std::sin(angle);
        return *this * c + axis.cross(*this) * s + axis * (axis.dot(*this) * (1 - c));
    }
};
inline double sq2(double v) { return v * v; }
inline Vec3 operator*(double k, Vec3 v) { return v * k; }
inline Vec3 lerp(Vec3 a, Vec3 b, double t) { return a + (b - a) * t; }

/// Runs f(i) for i in [0, n) on the shared pool. Nested calls run inline; the first exception is rethrown.
void parallel_for(size_t n, const std::function<void(size_t)>& f, size_t grain = 1);
/// 0 restores the default (all logical cores but one).
void set_threads(int n);
int threads();

/// Progress and cancellation handle, copied by value into jobs.
class Progress {
    struct State {
        std::atomic<bool> cancel{false};
        std::atomic<double> fraction{0};
        std::mutex m;
        std::string stage;
        std::vector<std::string> log;
    };
    std::shared_ptr<State> s = std::make_shared<State>();

public:
    void cancel() const { s->cancel = true; }
    bool cancelled() const { return s->cancel.load(std::memory_order_relaxed); }
    void check() const {
        if (cancelled()) throw Cancelled();
    }
    void set(double f) const { s->fraction = f; }
    double fraction() const { return s->fraction; }
    void stage(std::string t) const {
        std::lock_guard g(s->m);
        s->stage = std::move(t);
    }
    std::string stage() const {
        std::lock_guard g(s->m);
        return s->stage;
    }
    void warn(std::string t) const {
        std::lock_guard g(s->m);
        if (s->log.size() < 1000) s->log.push_back(std::move(t));
    }
    std::vector<std::string> take_log() const {
        std::lock_guard g(s->m);
        return std::exchange(s->log, {});
    }
};

/// Piecewise-linear interpolation in ascending `xs`, clamped at the ends.
double interp(const Vec& xs, const Vec& ys, double x);
/// n + 1 stations over [0, 1].
enum class Spacing { Uniform, Cosine, Sine, InverseSine };
Vec distribution(Spacing s, int n);

struct Air {
    double rho = 1.225, nu = 1.4607e-5, a = 340.294;
};
/// International standard atmosphere up to 20 km.
Air atmosphere(double altitude_m, double delta_T = 0);

}  // namespace foiley
