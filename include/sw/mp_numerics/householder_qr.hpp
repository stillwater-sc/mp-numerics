#pragma once
// mp-numerics -- Householder QR that recomputes each pivot, the form LAPACK's
// dgeqr2 and MTL5's qr_factor avoid.
//
// A reflector H = I - tau v v^T is built to map a column x onto beta e1, so
// the diagonal entry R(j,j) is known to be beta, and mtl::qr_factor stores it
// (since MTL5 5.23.0). Applying H to column j as well gives x0 - tau (v^T x)
// instead. In exact arithmetic the two agree, and in floating point they
// differ by a rounding. In fixed point the products v(i) x(i) of a column near
// the type's resolution round to zero, and the recomputed R(j,j) comes out 0
// although beta = -sign(x0) ||x|| is representable; qr_solve then divides by
// zero. The decompositions study (mp-numerics#14) measures that difference.
//
// The reflector is MTL5's, and the result is in qr_factor's packed layout, so
// mtl::qr_extract_Q, mtl::qr_extract_R and mtl::qr_solve read it unchanged.

#include <algorithm>
#include <cstddef>

#include <mtl/mat/dense2D.hpp>
#include <mtl/operation/householder.hpp>
#include <mtl/vec/dense_vector.hpp>

namespace sw::mp_numerics {

/// A (m x n) is overwritten with R on and above the diagonal and the
/// reflectors below it; tau(k) is reflector k's scalar.
template <typename T>
void qr_factor_recomputed_pivot(mtl::mat::dense2D<T>& A, mtl::vec::dense_vector<T>& tau) {
    const std::size_t m = A.num_rows(), n = A.num_cols(), k = std::min(m, n);
    tau.change_dim(k);
    for (std::size_t j = 0; j < k; ++j) {
        mtl::vec::dense_vector<T> col(m - j);
        for (std::size_t i = 0; i < m - j; ++i) col(i) = A(j + i, j);
        const auto [v, t] = mtl::householder(col);
        tau(j) = t;
        mtl::apply_householder_left(A, v, t, j, j);   // column j included
        for (std::size_t i = 1; i < m - j; ++i) A(j + i, j) = v(i);
    }
}

} // namespace sw::mp_numerics
