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
    const double* extra(size_t k) const { return &a[(n + k) * n]; }

private:
    Vec a;
    size_t n = 0;
    std::vector<size_t> pivot;
};

using Complex = std::complex<double>;
struct Eigen {
    Complex value;
    std::vector<Complex> vector;
};
/// Eigenvalues and eigenvectors of a small real matrix given by rows.
std::vector<Eigen> eigen(const std::vector<Vec>& a);

}  // namespace foiley
