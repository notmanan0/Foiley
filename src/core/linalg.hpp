// Dense linear algebra: a cache-blocked LU factorisation and eigenvalues of small matrices.
#pragma once
#include "core/core.hpp"
#include <complex>

namespace foiley {

/// LU factorisation with partial pivoting of a column-major matrix.
class Lu {
public:
    Lu() = default;
    /// `a` holds n columns of the matrix and then any number of right-hand sides, which come back solved.
    Lu(Vec a, size_t n);
    void solve(double* b) const;
    /// Solves with the transposed matrix.
    void solve_transposed(double* b) const;
    const double* extra(size_t k) const { return &a[(n + k) * n]; }

private:
    Vec a;
    size_t n = 0;
    std::vector<size_t> pivot;
};

/// c -= l u for column-major blocks: c is rows x cols, `inner` the columns of l; the last three are the column strides.
template <class T>
void subtract_product(double* c, const T* l, const double* u, size_t rows, size_t cols, size_t inner, size_t ldc, size_t ldl, size_t ldu);
template <class T>
double dot(const T* a, const double* b, size_t n);

using Complex = std::complex<double>;
struct Eigen {
    Complex value;
    std::vector<Complex> vector;
};
/// Eigenvalues and eigenvectors of a small real matrix given by rows.
std::vector<Eigen> eigen(const std::vector<Vec>& a);

}  // namespace foiley
