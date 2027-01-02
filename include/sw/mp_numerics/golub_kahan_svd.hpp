#pragma once
// mp-numerics -- SVD by bidiagonalization and implicit QR, for any number type.
//
// MTL5's generic svd is a one-sided Jacobi iteration (operation/svd.hpp). This is the
// classical alternative that LAPACK's gesvd is built on, which the decompositions study
// (mp-numerics#14) compares it with. The reflectors and rotations are MTL5's own, which
// scale their input, so a difference between the two is the method's and not that of its
// building blocks.
//
//   1. A = U B V^T with B upper bidiagonal, by reflectors applied alternately from the
//      left and the right (Golub & Van Loan, 4th ed., Alg. 5.4.2).
//   2. Implicit-shift QR sweeps on B (Alg. 8.6.1 and 8.6.2), the shift being the smaller
//      singular value of the trailing 2 x 2 block. It is zero while B has a negligible
//      diagonal entry, and that sweep then deflates the zero singular value.
//   3. Signs made positive, and the singular values sorted.
//
// A superdiagonal entry is negligible at 4 eps max_k (|d_k| + |e_k|), four times EISPACK's
// bound. At EISPACK's, some orthogonal matrices do not converge in lns<16,10> and in
// takums: the rounding errors of a sweep stay above it. The test is normwise backward
// stable. It gives no relative accuracy for small singular values, and the
// bidiagonalization has lost that already.

#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <utility>
#include <vector>

#include <mtl/mat/dense2D.hpp>
#include <mtl/math/pow2_scaling.hpp>
#include <mtl/operation/householder.hpp>
#include <mtl/vec/dense_vector.hpp>

namespace sw::mp_numerics {

/// A = U diag(s) V^T, U m x n and V n x n with orthonormal columns, s descending.
template <typename T>
struct svd_result {
    mtl::mat::dense2D<T> U;
    std::vector<T> s;
    mtl::mat::dense2D<T> V;
};

namespace detail {

/// The smaller singular value of [f g; 0 h], without overflow (LAPACK's dlas2).
template <typename T>
T smaller_singular_value(T f, T g, T h) {
    using std::abs;
    using std::sqrt;
    const T zero(0), one(1), two(2);
    f = abs(f);
    g = abs(g);
    h = abs(h);
    const T lo = std::min(f, h), hi = std::max(f, h);
    if (lo == zero) return zero;
    const T as = one + lo / hi, at = (hi - lo) / hi;
    if (g < hi) {
        const T au = (g / hi) * (g / hi);
        return lo * (two / (sqrt(as * as + au) + sqrt(at * at + au)));
    }
    const T au = hi / g;
    if (au == zero) return (lo * hi) / g;
    const T x = as * au, y = at * au;
    return two * ((lo * (one / (sqrt(one + x * x) + sqrt(one + y * y)))) * au);
}

/// Columns j and k of X times the rotation [c -s; s c].
template <typename T>
void rotate_columns(mtl::mat::dense2D<T>& X, std::size_t j, std::size_t k, const T& c, const T& s) {
    for (std::size_t i = 0; i < X.num_rows(); ++i) {
        const T x = X(i, j), y = X(i, k);
        X(i, j) = c * x + s * y;
        X(i, k) = c * y - s * x;
    }
}

/// One QR sweep on the block lo..hi of the bidiagonal matrix (d, e).
template <typename T>
void golub_kahan_step(std::vector<T>& d, std::vector<T>& e, std::size_t lo, std::size_t hi, const T& shift,
                      mtl::mat::dense2D<T>& U, mtl::mat::dense2D<T>& V) {
    using mtl::math::givens_rotation;
    const T zero(0);
    // The first column of B^T B - shift^2 I, divided by d(lo).
    T f = d[lo], g = e[lo];
    if (shift != zero) {
        const T sgn = d[lo] < zero ? T(-1) : T(1);
        f = (std::max(d[lo], T(-d[lo])) - shift) * (sgn + shift / d[lo]);
    }
    for (std::size_t k = lo; k < hi; ++k) {
        const auto right = givens_rotation(f, g);   // columns k, k+1
        if (k > lo) e[k - 1] = right.r;
        f = right.c * d[k] + right.s * e[k];
        e[k] = right.c * e[k] - right.s * d[k];
        g = right.s * d[k + 1];
        d[k + 1] = right.c * d[k + 1];
        rotate_columns(V, k, k + 1, right.c, right.s);

        const auto left = givens_rotation(f, g);    // rows k, k+1
        d[k] = left.r;
        f = left.c * e[k] + left.s * d[k + 1];
        d[k + 1] = left.c * d[k + 1] - left.s * e[k];
        if (k + 1 < hi) {
            g = left.s * e[k + 1];
            e[k + 1] = left.c * e[k + 1];
        }
        rotate_columns(U, k, k + 1, left.c, left.s);
    }
    e[hi - 1] = f;
}

} // namespace detail

/// The SVD of A (m x n, m >= n). Throws std::runtime_error when the QR iteration takes
/// more than 60 sweeps for a singular value.
template <typename T>
svd_result<T> golub_kahan_svd(const mtl::mat::dense2D<T>& A) {
    using std::abs;
    const std::size_t m = A.num_rows(), n = A.num_cols();
    assert(m >= n);
    const T zero(0), one(1), eps = std::numeric_limits<T>::epsilon();

    svd_result<T> r{mtl::mat::dense2D<T>(m, n), std::vector<T>(n, zero), mtl::mat::dense2D<T>(n, n)};
    if (n == 0) return r;
    mtl::mat::dense2D<T>&U = r.U, &V = r.V;
    std::vector<T>& d = r.s;
    std::vector<T> e(n, zero);   // e(n-1) is not used

    // 1. Bidiagonalize, keeping the reflectors to form U and V from.
    mtl::mat::dense2D<T> B(A);
    std::vector<mtl::vec::dense_vector<T>> left(n), right(n);
    std::vector<T> tau_left(n, zero), tau_right(n, zero);
    for (std::size_t k = 0; k < n; ++k) {
        mtl::vec::dense_vector<T> x(m - k);
        for (std::size_t i = k; i < m; ++i) x(i - k) = B(i, k);
        const auto h = mtl::householder_reflector(x);
        left[k] = h.v;
        tau_left[k] = h.tau;
        d[k] = h.beta;
        mtl::apply_householder_left(B, h.v, h.tau, k, k + 1);
        if (k + 1 < n) {
            mtl::vec::dense_vector<T> y(n - k - 1);
            for (std::size_t j = k + 1; j < n; ++j) y(j - k - 1) = B(k, j);
            const auto g = mtl::householder_reflector(y);
            right[k] = g.v;
            tau_right[k] = g.tau;
            e[k] = g.beta;
            mtl::apply_householder_right(B, g.v, g.tau, k + 1, k + 1);
        }
    }
    for (std::size_t j = 0; j < n; ++j) {
        for (std::size_t i = 0; i < m; ++i) U(i, j) = i == j ? one : zero;
        for (std::size_t i = 0; i < n; ++i) V(i, j) = i == j ? one : zero;
    }
    for (std::size_t k = n; k-- > 0;) {
        mtl::apply_householder_left(U, left[k], tau_left[k], k, k);
        if (k + 1 < n) mtl::apply_householder_left(V, right[k], tau_right[k], k + 1, k + 1);
    }

    // 2. Diagonalize. The bound is formed from halves, as |d_k| + |e_k| can overflow.
    T half_norm = zero;
    for (std::size_t k = 0; k < n; ++k) half_norm = std::max(half_norm, T(abs(d[k]) / T(2) + abs(e[k]) / T(2)));
    const T tiny = T(8) * eps * half_norm;
    std::size_t hi = n - 1, sweeps = 0;
    while (hi > 0) {
        if (!(abs(e[hi - 1]) > tiny)) {
            e[hi - 1] = zero;
            --hi;
            sweeps = 0;
            continue;
        }
        if (++sweeps > 60) throw std::runtime_error("golub_kahan_svd: the QR iteration did not converge");
        std::size_t lo = hi - 1;
        while (lo > 0 && abs(e[lo - 1]) > tiny) --lo;
        if (lo > 0) e[lo - 1] = zero;
        bool singular = false;
        for (std::size_t k = lo; k <= hi; ++k) singular = singular || !(abs(d[k]) > tiny);
        const T shift = singular ? zero : detail::smaller_singular_value(d[hi - 1], e[hi - 1], d[hi]);
        detail::golub_kahan_step(d, e, lo, hi, shift, U, V);
    }

    // 3. Signs and order.
    for (std::size_t j = 0; j < n; ++j)
        if (d[j] < zero) {
            d[j] = -d[j];
            for (std::size_t i = 0; i < n; ++i) V(i, j) = -V(i, j);
        }
    for (std::size_t j = 0; j + 1 < n; ++j) {
        const std::size_t k = std::size_t(std::max_element(d.begin() + std::ptrdiff_t(j), d.end()) - d.begin());
        if (k == j) continue;
        std::swap(d[j], d[k]);
        for (std::size_t i = 0; i < m; ++i) std::swap(U(i, j), U(i, k));
        for (std::size_t i = 0; i < n; ++i) std::swap(V(i, j), V(i, k));
    }
    return r;
}

} // namespace sw::mp_numerics
