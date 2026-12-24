#include "core/linalg.hpp"

#include <cstring>

namespace foiley {

static constexpr size_t NB = 48, MR = 8, NR = 4;

/// c -= l * u for column-major blocks (rows x cols, inner size k), in tiles of MR x NR that stay in registers.
static void subtract_product(double* c, const double* l, const double* u, size_t rows, size_t cols, size_t k, size_t ld) {
    constexpr size_t strip = 192;
    parallel_for((rows + strip - 1) / strip, [&](size_t s) {
        const size_t i0 = s * strip, m = std::min(strip, rows - i0);
        std::vector<double> pack((m + MR) * k);  // not thread_local: MinGW crashes when it destroys such objects
        for (size_t i = 0; i < m; i += MR)
            for (size_t p = 0; p < k; p++)
                for (size_t r = 0; r < MR; r++) pack[i * k + p * MR + r] = i + r < m ? l[i0 + i + r + p * ld] : 0;
        for (size_t j = 0; j < cols; j += NR) {
            const size_t w = std::min(NR, cols - j);
            for (size_t i = 0; i < m; i += MR) {
                const double* a = &pack[i * k];
                double t[NR][MR] = {};
                if (w == NR) {
                    const double *u0 = u + j * ld, *u1 = u0 + ld, *u2 = u1 + ld, *u3 = u2 + ld;
                    double t0[MR] = {}, t1[MR] = {}, t2[MR] = {}, t3[MR] = {};
                    for (size_t p = 0; p < k; p++, a += MR) {
                        for (size_t r = 0; r < MR; r++) t0[r] += a[r] * u0[p];
                        for (size_t r = 0; r < MR; r++) t1[r] += a[r] * u1[p];
                        for (size_t r = 0; r < MR; r++) t2[r] += a[r] * u2[p];
                        for (size_t r = 0; r < MR; r++) t3[r] += a[r] * u3[p];
                    }
                    std::memcpy(t[0], t0, sizeof t0), std::memcpy(t[1], t1, sizeof t1), std::memcpy(t[2], t2, sizeof t2), std::memcpy(t[3], t3, sizeof t3);
                } else {
                    for (size_t p = 0; p < k; p++, a += MR)
                        for (size_t q = 0; q < w; q++)
                            for (size_t r = 0; r < MR; r++) t[q][r] += a[r] * u[p + (j + q) * ld];
                }
                const size_t h = std::min(MR, m - i);
                for (size_t q = 0; q < w; q++)
                    for (size_t r = 0; r < h; r++) c[i0 + i + r + (j + q) * ld] -= t[q][r];
            }
        }
    });
}

Lu::Lu(Vec m, size_t size) : a(std::move(m)), n(size), pivot(size) {
    const size_t cols = n ? a.size() / n : 0;
    double* A = a.data();
    for (size_t k = 0; k < n; k += NB) {
        const size_t e = std::min(k + NB, n);
        for (size_t j = k; j < e; j++) {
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
            for (size_t q = j + 1; q < e; q++) {
                double *d = A + q * n, f = d[j];
                for (size_t i = j + 1; i < n; i++) d[i] -= f * c[i];
            }
        }
        for (size_t q = 0; q < cols; q++) {
            if (q >= k && q < e) continue;
            double* d = A + q * n;
            for (size_t j = k; j < e; j++) std::swap(d[j], d[pivot[j]]);
            if (q >= e)
                for (size_t j = k; j < e; j++)
                    for (size_t i = j + 1; i < e; i++) d[i] -= d[j] * A[i + j * n];
        }
        subtract_product(A + e + e * n, A + e + k * n, A + k + e * n, n - e, cols - e, e - k, n);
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
        subtract_product(A + n * n, A + k * n, A + k + n * n, k, cols - n, e - k, n);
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
