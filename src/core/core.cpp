#include "core/core.hpp"

#include <condition_variable>
#include <cstdarg>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <sstream>
#include <thread>

namespace foiley {

static std::filesystem::path utf8(const std::string& p) { return std::u8string(p.begin(), p.end()); }

std::string fmt(const char* f, ...) {
    va_list a, b;
    va_start(a, f);
    va_copy(b, a);
    int n = std::vsnprintf(nullptr, 0, f, a);
    va_end(a);
    std::string s(n > 0 ? n : 0, '\0');
    if (n > 0) std::vsnprintf(s.data(), n + 1, f, b);
    va_end(b);
    return s;
}

std::string lower(std::string s) {
    for (char& c : s) c = char(std::tolower((unsigned char)c));
    return s;
}

std::string trim(std::string_view s) {
    size_t a = 0, b = s.size();
    while (a < b && std::isspace((unsigned char)s[a])) a++;
    while (b > a && std::isspace((unsigned char)s[b - 1])) b--;
    return std::string(s.substr(a, b - a));
}

std::vector<std::string> split(std::string_view s, std::string_view separators) {
    std::vector<std::string> out;
    size_t i = 0;
    while (i < s.size()) {
        size_t j = s.find_first_of(separators, i);
        if (j == std::string_view::npos) j = s.size();
        if (j > i) out.emplace_back(s.substr(i, j - i));
        i = j + 1;
    }
    return out;
}

std::string read_file(const std::string& path) {
    std::ifstream f(utf8(path), std::ios::binary);
    if (!f) throw Error("cannot open '" + path + "'");
    std::ostringstream s;
    s << f.rdbuf();
    return s.str();
}

void write_file(const std::string& path, std::string_view text) {
    namespace fs = std::filesystem;
    fs::path p = utf8(path), tmp = p;
    tmp += ".foiley.tmp";
    {
        std::ofstream f(tmp, std::ios::binary);
        f.write(text.data(), std::streamsize(text.size()));
        f.flush();
        if (!f) throw Error("cannot write '" + path + "'");
    }
    std::error_code e;
    fs::rename(tmp, p, e);
    if (e) {
        fs::remove(tmp);
        throw Error("cannot write '" + path + "': " + e.message());
    }
}

namespace {

struct Batch {
    const std::function<void(size_t)>* f;
    size_t n, grain;
    std::atomic<size_t> next{0};
    std::atomic<int> active{0};
    std::exception_ptr err;
    std::mutex m;
    void run() {
        for (;;) {
            size_t i = next.fetch_add(grain);
            if (i >= n) return;
            try {
                for (size_t k = i; k < std::min(n, i + grain); k++) (*f)(k);
            } catch (...) {
                std::lock_guard g(m);
                if (!err) err = std::current_exception();
                next = n;
            }
        }
    }
};

thread_local bool in_pool = false;
int default_threads() { return std::max(1, int(std::thread::hardware_concurrency()) - 1); }

struct Pool {
    std::mutex m;
    std::condition_variable wake, idle;
    std::vector<std::shared_ptr<Batch>> work;
    std::vector<std::thread> ts;
    bool stop = false;
    int size = default_threads();

    void start() {
        while (int(ts.size()) < size - 1)
            ts.emplace_back([this] {
                in_pool = true;
                std::unique_lock l(m);
                for (;;) {
                    wake.wait(l, [&] { return stop || !work.empty(); });
                    if (stop) return;
                    auto b = work.back();
                    if (b->next >= b->n) {
                        std::erase(work, b);
                        continue;
                    }
                    b->active++;
                    l.unlock();
                    b->run();
                    l.lock();
                    std::erase(work, b);
                    if (--b->active == 0) idle.notify_all();
                }
            });
    }
    void halt() {
        {
            std::lock_guard g(m);
            stop = true;
        }
        wake.notify_all();
        for (auto& t : ts) t.join();
        ts.clear();
        stop = false;
    }
    ~Pool() { halt(); }
};
Pool& pool() {
    static Pool p;
    return p;
}

}  // namespace

int threads() { return pool().size; }

void set_threads(int n) {
    Pool& p = pool();
    p.halt();
    p.size = n > 0 ? n : default_threads();
}

void parallel_for(size_t n, const std::function<void(size_t)>& f, size_t grain) {
    Pool& p = pool();
    if (n <= grain || in_pool || p.size == 1) {
        for (size_t i = 0; i < n; i++) f(i);
        return;
    }
    auto b = std::make_shared<Batch>();
    b->f = &f, b->n = n, b->grain = std::max<size_t>(1, grain);
    {
        std::lock_guard g(p.m);
        p.start();
        p.work.push_back(b);
    }
    p.wake.notify_all();
    in_pool = true;
    b->run();
    in_pool = false;
    std::unique_lock l(p.m);
    std::erase(p.work, b);
    p.idle.wait(l, [&] { return b->active == 0; });
    if (b->err) std::rethrow_exception(b->err);
}

double interp(const Vec& xs, const Vec& ys, double x) {
    if (xs.empty()) return 0;
    if (x <= xs.front()) return ys.front();
    if (x >= xs.back()) return ys.back();
    size_t i = std::upper_bound(xs.begin(), xs.end(), x) - xs.begin();
    double t = (x - xs[i - 1]) / (xs[i] - xs[i - 1]);
    return ys[i - 1] + t * (ys[i] - ys[i - 1]);
}

Vec distribution(Spacing s, int n) {
    Vec v(n + 1);
    for (int i = 0; i <= n; i++) {
        double t = double(i) / n;
        v[i] = s == Spacing::Cosine        ? 0.5 * (1 - std::cos(pi * t))
               : s == Spacing::Sine        ? 1 - std::cos(0.5 * pi * t)
               : s == Spacing::InverseSine ? std::sin(0.5 * pi * t)
                                           : t;
    }
    v[0] = 0, v[n] = 1;
    return v;
}

Air atmosphere(double h, double dT) {
    h = std::clamp(h, -2000.0, 20000.0);
    const double R = 287.053, g = 9.80665;
    double T = 288.15 - 0.0065 * std::min(h, 11000.0);
    double p = 101325 * std::pow(T / 288.15, g / (R * 0.0065));
    if (h > 11000) p *= std::exp(-g * (h - 11000) / (R * T));
    T += dT;
    Air a;
    a.rho = p / (R * T);
    a.a = std::sqrt(1.4 * R * T);
    a.nu = 1.458e-6 * std::pow(T, 1.5) / (T + 110.4) / a.rho;
    return a;
}

}  // namespace foiley
