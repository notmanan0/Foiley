#include "core/linalg.hpp"

#include <cstring>

namespace foiley {

static constexpr size_t NB = 48, MR = 12, NR = 4;

#ifdef __GNUC__
typedef double Four __attribute__((vector_size(32), aligned(8), may_alias));
#endif

/// t(r, q) = sum over p of a[p MR + r] u[p + q ldu], for full tiles in vectors that all stay in registers.
static void tile(const double* a, const double* u, size_t k, size_t ldu, double (*t)[MR]) {
#ifdef __GNUC__
    Four a0{}, a1{}, a2{}, b0{}, b1{}, b2{}, c0{}, c1{}, c2{}, d0{}, d1{}, d2{};  // by name: compilers keep an array in memory
    const double *u1 = u + ldu, *u2 = u1 + ldu, *u3 = u2 + ldu;
    for (size_t p = 0; p < k; p++, a += MR) {
        const Four x = *reinterpret_cast<const Four*>(a), y = *reinterpret_cast<const Four*>(a + 4), z = *reinterpret_cast<const Four*>(a + 8);
        a0 += x * u[p], a1 += y * u[p], a2 += z * u[p];
        b0 += x * u1[p], b1 += y * u1[p], b2 += z * u1[p];
        c0 += x * u2[p], c1 += y * u2[p], c2 += z * u2[p];
        d0 += x * u3[p], d1 += y * u3[p], d2 += z * u3[p];
    }
    const Four s[NR * 3] = {a0, a1, a2, b0, b1, b2, c0, c1, c2, d0, d1, d2};
    std::memcpy(t, s, sizeof s);
#else
    for (size_t q = 0; q < NR; q++) {
        double s[MR] = {};
        for (size_t p = 0; p < k; p++)
            for (size_t r = 0; r < MR; r++) s[r] += a[p * MR + r] * u[p + q * ldu];
        std::memcpy(t[q], s, sizeof s);
    }
#endif
}

template <class T>
void subtract_product(double* c, const T* l, const double* u, size_t rows, size_t cols, size_t inner, size_t ldc, size_t ldl, size_t ldu) {
    constexpr size_t strip = 192, depth = 256;
    if (cols == 0 || inner == 0) return;
    parallel_for((rows + strip - 1) / strip, [&](size_t s) {
        const size_t i0 = s * strip, m = std::min(strip, rows - i0);
        std::vector<double> pack((m + MR) * std::min(depth, inner));  // not thread_local: MinGW crashes when it destroys such objects
        for (size_t p0 = 0; p0 < inner; p0 += depth) {
            const size_t k = std::min(depth, inner - p0);
            for (size_t i = 0; i < m; i += MR)
                for (size_t p = 0; p < k; p++)
                    for (size_t r = 0; r < MR; r++) pack[i * k + p * MR + r] = i + r < m ? double(l[i0 + i + r + (p0 + p) * ldl]) : 0;
            for (size_t j = 0; j < cols; j += NR) {
                const size_t w = std::min(NR, cols - j);
                for (size_t i = 0; i < m; i += MR) {
                    const double* a = &pack[i * k];
                    double t[NR][MR] = {};
                    if (w == NR) {
                        tile(a, u + p0 + j * ldu, k, ldu, t);
                    } else {
                        for (size_t p = 0; p < k; p++, a += MR)
                            for (size_t q = 0; q < w; q++)
                                for (size_t r = 0; r < MR; r++) t[q][r] += a[r] * u[p0 + p + (j + q) * ldu];
                    }
                    const size_t h = std::min(MR, m - i);
                    for (size_t q = 0; q < w; q++)
                        for (size_t r = 0; r < h; r++) c[i0 + i + r + (j + q) * ldc] -= t[q][r];
                }
            }
        }
    });
}
template void subtract_product(double*, const double*, const double*, size_t, size_t, size_t, size_t, size_t, size_t);
template void subtract_product(double*, const float*, const double*, size_t, size_t, size_t, size_t, size_t, size_t);

template <class T>
double dot(const T* a, const double* b, size_t n) {
    double s[16] = {}, r = 0;
    size_t i = 0;
#ifdef __GNUC__
    auto four = [&](size_t k) { return Four{double(a[k]), double(a[k + 1]), double(a[k + 2]), double(a[k + 3])} * *reinterpret_cast<const Four*>(b + k); };
    Four w{}, x{}, y{}, z{};
    for (; i + 16 <= n; i += 16) w += four(i), x += four(i + 4), y += four(i + 8), z += four(i + 12);
    const Four all[4] = {w, x, y, z};
    std::memcpy(s, all, sizeof s);
#else
    for (; i + 16 <= n; i += 16)
        for (size_t k = 0; k < 16; k++) s[k] += double(a[i + k]) * b[i + k];
#endif
    for (; i < n; i++) r += double(a[i]) * b[i];
    for (double x : s) r += x;
    return r;
}
template double dot(const double*, const double*, size_t);
template double dot(const float*, const double*, size_t);

/// Solves with the unit lower triangle of an nb x nb block for one column.
static void forward(const double* l, double* x, size_t nb, size_t ld) {
    for (size_t j = 0; j < nb; j++)
        for (size_t i = j + 1; i < nb; i++) x[i] -= x[j] * l[i + j * ld];
}

Lu::Lu(Vec m, size_t size) : a(std::move(m)), n(size), pivot(size) {
    const size_t cols = n ? a.size() / n : 0;
    constexpr size_t IB = 8;
    double* A = a.data();
    for (size_t k = 0; k < n; k += NB) {
        const size_t e = std::min(k + NB, n);
        for (size_t g = k; g < e; g += IB) {  // the panel, itself in narrow blocks
            const size_t h = std::min(g + IB, e);
            for (size_t j = g; j < h; j++) {
                double* c = A + j * n;
                size_t p = j;
                for (size_t i = j + 1; i < n; i++)
                    if (std::abs(c[i]) > std::abs(c[p])) p = i;
                if (!(std::abs(c[p]) > 0)) throw Error("singular matrix");
                pivot[j] = p;
                if (p != j)
                    for (size_t q = k; q < e; q++) std::swap(A[j + q * n], A[p + q * n]);
                const double inv = 1 / c[j];
                for (size_t i = j + 1; i < n; i++) c[i] *= inv;
                for (size_t q = j + 1; q < h; q++) {
                    double *d = A + q * n, f = d[j];
                    for (size_t i = j + 1; i < n; i++) d[i] -= f * c[i];
                }
            }
            for (size_t q = h; q < e; q++) forward(A + g + g * n, A + g + q * n, h - g, n);
            subtract_product(A + h + h * n, A + h + g * n, A + g + h * n, n - h, e - h, h - g, n, n, n);
        }
        parallel_for(cols - (e - k), [&](size_t i) {
            const size_t q = i < k ? i : i + (e - k);
            double* d = A + q * n;
            for (size_t j = k; j < e; j++) std::swap(d[j], d[pivot[j]]);
            if (q >= e) forward(A + k + k * n, d + k, e - k, n);
        }, 32);
        subtract_product(A + e + e * n, A + e + k * n, A + k + e * n, n - e, cols - e, e - k, n, n, n);
    }
    if (cols == n) return;
    for (size_t e = n; e > 0;) {  // back substitution of the right-hand sides
        const size_t k = (e - 1) / NB * NB;
        for (size_t q = n; q < cols; q++) {
            double* d = A + q * n;
            for (size_t j = e; j-- > k;) {
                d[j] /= A[j + j * n];
                for (size_t i = k; i < j; i++) d[i] -= d[j] * A[i + j * n];
            }
        }
        subtract_product(A + n * n, A + k * n, A + k + n * n, k, cols - n, e - k, n, n, n);
        e = k;
    }
}

void Lu::solve(double* b) const {
    for (size_t j = 0; j < n; j++) std::swap(b[j], b[pivot[j]]);
    for (size_t j = 0; j < n; j++) {
        const double *c = &a[j * n], f = b[j];
        for (size_t i = j + 1; i < n; i++) b[i] -= f * c[i];
    }
    for (size_t j = n; j-- > 0;) {
        const double *c = &a[j * n], f = b[j] /= c[j];
        for (size_t i = 0; i < j; i++) b[i] -= f * c[i];
    }
}

void Lu::solve_transposed(double* b) const {
    for (size_t j = 0; j < n; j++) b[j] = (b[j] - dot(&a[j * n], b, j)) / a[j + j * n];
    for (size_t j = n; j-- > 0;) b[j] -= dot(&a[j * n + j + 1], b + j + 1, n - j - 1);
    for (size_t j = n; j-- > 0;) std::swap(b[j], b[pivot[j]]);
}

/// Solves a small complex system; a vanishing pivot is replaced by a tiny one, as inverse iteration wants.
static void solve_complex(std::vector<std::vector<Complex>> a, std::vector<Complex>& b, double tiny) {
    const size_t n = b.size();
    for (size_t k = 0; k < n; k++) {
        size_t p = k;
        for (size_t i = k + 1; i < n; i++)
            if (std::abs(a[i][k]) > std::abs(a[p][k])) p = i;
        std::swap(a[k], a[p]), std::swap(b[k], b[p]);
        if (std::abs(a[k][k]) < tiny) a[k][k] = tiny;
        for (size_t i = k + 1; i < n; i++) {
            Complex f = a[i][k] / a[k][k];
            for (size_t j = k; j < n; j++) a[i][j] -= f * a[k][j];
            b[i] -= f * b[k];
        }
    }
    for (size_t k = n; k-- > 0;) {
        for (size_t j = k + 1; j < n; j++) b[k] -= a[k][j] * b[j];
        b[k] /= a[k][k];
    }
}

std::vector<Eigen> eigen(const std::vector<Vec>& m) {
    // characteristic polynomial (Faddeev-LeVerrier), its roots (Durand-Kerner), then inverse iteration to polish both
    const size_t n = m.size();
    double size = 0;
    for (auto& r : m)
        for (double x : r) size = std::max(size, std::abs(x));
    if (size == 0) size = 1;
    std::vector<Vec> M(n, Vec(n));
    Vec c(n + 1);
    c[0] = 1;
    for (size_t k = 1; k <= n; k++) {
        std::vector<Vec> N(n, Vec(n));
        for (size_t i = 0; i < n; i++)
            for (size_t j = 0; j < n; j++) {
                for (size_t p = 0; p < n; p++) N[i][j] += m[i][p] / size * M[p][j];
                N[i][j] += c[k - 1] * m[i][j] / size;
            }
        // N = A (M + c I)
        double tr = 0;
        for (size_t i = 0; i < n; i++) tr += N[i][i];
        c[k] = -tr / double(k), M = N;
    }
    std::vector<Complex> z(n);
    for (size_t i = 0; i < n; i++) z[i] = std::pow(Complex(0.4, 0.9), double(i));
    for (int it = 0; it < 500; it++) {
        double move = 0;
        for (size_t i = 0; i < n; i++) {
            Complex f = 1, g = 1;
            for (size_t k = 1; k <= n; k++) f = f * z[i] + c[k];
            for (size_t j = 0; j < n; j++)
                if (j != i) g *= z[i] - z[j];
            if (std::abs(g) == 0) g = 1e-12;
            z[i] -= f / g, move = std::max(move, std::abs(f / g));
        }
        if (move < 1e-14) break;
    }
    std::vector<Eigen> out;
    for (Complex l : z) {
        l *= size;
        if (std::abs(l.imag()) < 1e-7 * size) l = l.real();
        std::vector<Complex> v(n, 1.0);
        for (size_t i = 0; i < n; i++) v[i] = 1.0 + 0.1 * double(i);
        for (int it = 0; it < 3; it++) {
            std::vector<std::vector<Complex>> a(n, std::vector<Complex>(n));
            for (size_t i = 0; i < n; i++)
                for (size_t j = 0; j < n; j++) a[i][j] = m[i][j] - (i == j ? l : 0.0);
            solve_complex(a, v, 1e-14 * size);
            double s = 0;
            for (auto& x : v) s += std::norm(x);
            for (auto& x : v) x /= std::sqrt(s);
        }
        out.push_back({l, v});
    }
    return out;
}

}  // namespace foiley
