#pragma once
// mp-numerics -- QR of a matrix with many zeros, by Householder reflectors and by Givens
// rotations, for any real number type.
//
// Both factor a matrix in dense storage and skip the rows and columns that are zero, so that
// the two can be compared on banded and other structured matrices (the decompositions study,
// mp-numerics#14). Column by column:
//   Householder   one reflector over the rows that are nonzero in the column, applied to the
//                 columns that are nonzero in one of those rows
//   Givens        bottom up, each nonzero against the next nonzero row above it (or row j),
//                 the rotation applied to the columns that are nonzero in one of the two rows
// On a banded matrix the rotations are those of givens_qr, and the result is bit-identical.
//
// The reflectors and rotations are MTL5's. A reflector is applied as LAPACK's dlarf does, with
// w = tau (v^T x) formed once and v(0) = 1 not multiplied by: 4 k - 2 operations a column for k
// rows. A rotation takes 6.

#include <algorithm>
#include <cassert>
#include <cstddef>
#include <utility>
#include <vector>

#include <mtl/mat/dense2D.hpp>
#include <mtl/math/pow2_scaling.hpp>
#include <mtl/operation/householder.hpp>
#include <mtl/vec/dense_vector.hpp>

namespace sw::mp_numerics {

/// A = Q R with Q (m x m) orthogonal and R (m x n) upper triangular.
template <typename T>
struct structured_qr_result {
    mtl::mat::dense2D<T> Q, R;
};

namespace detail {

/// x(k) -= v(k) tau v^T x over the rows (or columns) in `at`, v(0) = 1.
template <typename T, typename Entry>
void reflect(const mtl::vec::dense_vector<T>& v, const T& tau, const std::vector<std::size_t>& at, Entry&& x) {
    const T zero(0);
    bool none = true;
    for (std::size_t k : at) none = none && x(k) == zero;
    if (none) return;
    T w = x(at[0]);
    for (std::size_t k = 1; k < at.size(); ++k) w = w + v(k) * x(at[k]);
    w = tau * w;
    x(at[0]) = x(at[0]) - w;
    for (std::size_t k = 1; k < at.size(); ++k) x(at[k]) = x(at[k]) - v(k) * w;
}

} // namespace detail

/// Reduce R (m x n, m >= n) to upper triangular form in place, by reflectors. After each,
/// carry(rows, v, tau) is called with the rows it acts on.
template <typename T, typename Carry>
void structured_householder(mtl::mat::dense2D<T>& R, Carry&& carry) {
    static_assert(!mtl::is_complex_v<T>, "structured_householder: the element type must be real");
    const std::size_t m = R.num_rows(), n = R.num_cols();
    assert(m >= n);
    const T zero(0);
    for (std::size_t j = 0; j < n; ++j) {
        std::vector<std::size_t> rows{j};
        for (std::size_t i = j + 1; i < m; ++i)
            if (!(R(i, j) == zero)) rows.push_back(i);
        if (rows.size() == 1) continue;
        mtl::vec::dense_vector<T> x(rows.size());
        for (std::size_t k = 0; k < rows.size(); ++k) x(k) = R(rows[k], j);
        const auto h = mtl::householder_reflector(x);
        R(j, j) = h.beta;
        for (std::size_t k = 1; k < rows.size(); ++k) R(rows[k], j) = zero;
        if (h.tau == zero) continue;   // the tail is negligible
        for (std::size_t c = j + 1; c < n; ++c)
            detail::reflect(h.v, h.tau, rows, [&R, c](std::size_t i) -> T& { return R(i, c); });
        carry(rows, h.v, h.tau);
    }
}

/// Reduce R (m x n, m >= n) to upper triangular form in place, by rotations. After each,
/// carry(i, k, c, s) is called: [c s; -s c] was applied to rows i and k.
template <typename T, typename Carry>
void structured_givens(mtl::mat::dense2D<T>& R, Carry&& carry) {
    static_assert(!mtl::is_complex_v<T>, "structured_givens: the element type must be real");
    const std::size_t m = R.num_rows(), n = R.num_cols();
    assert(m >= n);
    const T zero(0);
    for (std::size_t j = 0; j < n; ++j)
        for (std::size_t k = m; k-- > j + 1;) {
            if (R(k, j) == zero) continue;
            std::size_t i = k - 1;
            while (i > j && R(i, j) == zero) --i;
            const auto g = mtl::math::givens_rotation(R(i, j), R(k, j));
            R(i, j) = g.r;
            R(k, j) = zero;
            for (std::size_t col = j + 1; col < n; ++col) {
                const T x = R(i, col), y = R(k, col);
                if (x == zero && y == zero) continue;
                R(i, col) = g.c * x + g.s * y;
                R(k, col) = g.c * y - g.s * x;
            }
            carry(i, k, g.c, g.s);
        }
}

/// Q and R of A (m x n, m >= n) by structured_householder.
template <typename T>
structured_qr_result<T> structured_householder_qr(const mtl::mat::dense2D<T>& A) {
    const std::size_t m = A.num_rows();
    structured_qr_result<T> f{mtl::mat::dense2D<T>(m, m), mtl::mat::dense2D<T>(A)};
    for (std::size_t r = 0; r < m; ++r)
        for (std::size_t c = 0; c < m; ++c) f.Q(r, c) = T(r == c ? 1 : 0);
    structured_householder(f.R, [&](const std::vector<std::size_t>& at, const auto& v, const T& tau) {
        for (std::size_t r = 0; r < m; ++r)   // Q := Q H
            detail::reflect(v, tau, at, [&f, r](std::size_t c) -> T& { return f.Q(r, c); });
    });
    return f;
}

/// Q and R of A (m x n, m >= n) by structured_givens.
template <typename T>
structured_qr_result<T> structured_givens_qr(const mtl::mat::dense2D<T>& A) {
    const std::size_t m = A.num_rows();
    const T zero(0);
    structured_qr_result<T> f{mtl::mat::dense2D<T>(m, m), mtl::mat::dense2D<T>(A)};
    for (std::size_t r = 0; r < m; ++r)
        for (std::size_t c = 0; c < m; ++c) f.Q(r, c) = T(r == c ? 1 : 0);
    structured_givens(f.R, [&](std::size_t i, std::size_t k, const T& c, const T& s) {
        for (std::size_t r = 0; r < m; ++r) {   // Q := Q G^T
            const T x = f.Q(r, i), y = f.Q(r, k);
            if (x == zero && y == zero) continue;
            f.Q(r, i) = c * x + s * y;
            f.Q(r, k) = c * y - s * x;
        }
    });
    return f;
}

} // namespace sw::mp_numerics
