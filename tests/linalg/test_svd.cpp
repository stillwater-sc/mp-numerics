// test_svd: mtl::svd and sw::mp_numerics::golub_kahan_svd across number types. Up to MTL5
// 5.30 mtl::svd returned U = I in 8-bit types, lost the orthogonality of U in posits, and
// did not converge for some matrices in fixed point (mtl5#1236), and lost V in 8-bit types
// (mtl5#1239). Returns non-zero on failure.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <exception>
#include <iostream>
#include <limits>
#include <random>
#include <string>
#include <vector>

#include <mtl/mat/dense2D.hpp>
#include <mtl/operation/qr.hpp>
#include <mtl/operation/svd.hpp>
#include <mtl/vec/dense_vector.hpp>

#include <sw/mp_numerics/exact.hpp>
#include <sw/mp_numerics/golub_kahan_svd.hpp>

#include <universal/number/cfloat/cfloat.hpp>
#include <universal/number/fixpnt/fixpnt.hpp>
#include <universal/number/posit/posit.hpp>

namespace {

using sw::mp_numerics::exact;
using sw::mp_numerics::to_exact;
using matrix = mtl::mat::dense2D<double>;

int failures = 0;

void report(bool ok, const std::string& what) {
    (ok ? std::cout << "ok:   " : std::cerr << "FAIL: ") << what << '\n';
    if (!ok) ++failures;
}

/// The larger of two errors, or NaN if either is one. std::fmax would drop the NaN.
double worse(double a, double b) { return std::isnan(a) || a > b ? a : b; }

matrix random_orthogonal(std::size_t n, std::mt19937_64& g) {
    matrix F(n, n);
    for (std::size_t i = 0; i < n; ++i)
        for (std::size_t j = 0; j < n; ++j) F(i, j) = double(g() >> 11) * 0x1.0p-53 - 0.5;
    mtl::vec::dense_vector<double> tau(n);
    mtl::qr_factor(F, tau);
    return mtl::qr_extract_Q(F, tau);
}

/// X diag(s) Y^T with X (m x m) and Y (n x n) random orthogonal, m >= n = s.size().
matrix with_singular_values(std::size_t m, const std::vector<double>& s, unsigned seed) {
    std::mt19937_64 g(seed);
    const std::size_t n = s.size();
    const matrix X = random_orthogonal(m, g), Y = random_orthogonal(n, g);
    matrix A(m, n);
    for (std::size_t i = 0; i < m; ++i)
        for (std::size_t j = 0; j < n; ++j) {
            double sum = 0;
            for (std::size_t k = 0; k < n; ++k) sum += X(i, k) * s[k] * Y(j, k);
            A(i, j) = sum;
        }
    return A;
}

std::vector<double> geometric(std::size_t n, double decades) {
    std::vector<double> s(n);
    for (std::size_t i = 0; i < n; ++i) s[i] = std::pow(10.0, -decades * double(i) / double(n - 1));
    return s;
}

template <typename T>
mtl::mat::dense2D<T> rounded(const matrix& G) {
    mtl::mat::dense2D<T> A(G.num_rows(), G.num_cols());
    for (std::size_t i = 0; i < G.num_rows(); ++i)
        for (std::size_t j = 0; j < G.num_cols(); ++j) A(i, j) = T(G(i, j));
    return A;
}

/// ||X^T X - I||_F over the first n columns of X.
template <typename T>
double orthogonality(const mtl::mat::dense2D<T>& X, std::size_t n) {
    double sum = 0;
    for (std::size_t i = 0; i < n; ++i)
        for (std::size_t j = 0; j < n; ++j) {
            exact o(i == j ? -1.0 : 0.0);
            for (std::size_t k = 0; k < X.num_rows(); ++k) o += to_exact(X(k, i)) * to_exact(X(k, j));
            sum += double(o) * double(o);
        }
    return std::sqrt(sum);
}

/// The worst errors of one method over several matrices, in eps.
struct errors {
    double bwd = 0, u = 0, v = 0;
    int thrown = 0, unsorted = 0;
};

template <typename T>
void accumulate(errors& w, const mtl::mat::dense2D<T>& A, const mtl::mat::dense2D<T>& U, const std::vector<T>& s,
                const mtl::mat::dense2D<T>& V) {
    const double eps = double(std::numeric_limits<T>::epsilon());
    const std::size_t m = A.num_rows(), n = A.num_cols();
    double e2 = 0, a2 = 0;
    for (std::size_t i = 0; i < m; ++i)
        for (std::size_t j = 0; j < n; ++j) {
            exact e(0.0);
            for (std::size_t k = 0; k < n; ++k) e += to_exact(A(i, k)) * to_exact(V(k, j));
            e -= to_exact(U(i, j)) * to_exact(s[j]);
            e2 += double(e) * double(e);
            a2 += double(A(i, j)) * double(A(i, j));
        }
    w.bwd = worse(w.bwd, a2 > 0 ? std::sqrt(e2 / a2) / eps : std::sqrt(e2));
    w.u = worse(w.u, orthogonality(U, n) / eps);
    w.v = worse(w.v, orthogonality(V, n) / eps);
    for (std::size_t j = 0; j < n; ++j)
        if (s[j] < T(0) || (j > 0 && s[j] > s[j - 1])) { ++w.unsorted; break; }
}

void judge(const std::string& name, const errors& w, double bwd_bound, double orth_bound) {
    report(w.thrown == 0 && w.unsorted == 0 && w.bwd <= bwd_bound && w.u <= orth_bound && w.v <= orth_bound,
           name + ": backward " + std::to_string(w.bwd) + " eps, U " + std::to_string(w.u) + " eps, V " +
               std::to_string(w.v) + " eps, " + std::to_string(w.thrown) + " not converged, " +
               std::to_string(w.unsorted) + " unsorted");
}

template <typename T>
void run(errors& jacobi, errors& gk, const mtl::mat::dense2D<T>& A) {
    try {
        mtl::mat::dense2D<T> U, S, V;
        mtl::svd(A, U, S, V);
        std::vector<T> s;
        for (std::size_t j = 0; j < A.num_cols(); ++j) s.push_back(S(j, j));
        accumulate(jacobi, A, U, s, V);
    } catch (const std::exception&) {
        ++jacobi.thrown;
    }
    try {
        const auto r = sw::mp_numerics::golub_kahan_svd(A);
        accumulate(gk, A, r.U, r.s, r.V);
    } catch (const std::exception&) {
        ++gk.thrown;
    }
}

/// Both methods on eight 16 x 16 matrices. The bounds are in eps.
template <typename T>
void check(const std::string& name, double decades, double bwd_bound, double orth_bound) {
    errors jacobi, gk;
    for (unsigned seed = 1; seed <= 8; ++seed)
        run(jacobi, gk, rounded<T>(with_singular_values(16, geometric(16, decades), seed)));
    const std::string what = name + ", condition number 1e" + std::to_string(int(decades));
    judge("jacobi, " + what, jacobi, bwd_bound, orth_bound);
    judge("golub_kahan, " + what, gk, bwd_bound, orth_bound);
}

} // namespace

int main() {
    using namespace sw::universal;

    check<double>("double", 0, 30, 150);
    check<double>("double", 12, 30, 150);
    check<cfloat<16, 5, std::uint16_t, true, false, false>>("cfloat<16,5>", 2, 30, 150);
    check<cfloat<8, 4, std::uint8_t, true, false, false>>("cfloat<8,4>", 0, 10, 40);
    check<posit<8, 2>>("posit<8,2>", 0, 10, 40);
    // Here rounding alone keeps the sweeps rotating (mtl5#1239).
    check<cfloat<8, 4, std::uint8_t, true, false, false>>("cfloat<8,4>", 3, 10, 150);
    check<posit<32, 2>>("posit<32,2>", 8, 30, 150);
    check<posit<64, 2>>("posit<64,2>", 8, 40, 180);

    // Fixed point: mtl::svd must converge. The reference does not for every matrix.
    {
        errors jacobi, unused;
        for (unsigned seed = 1; seed <= 8; ++seed)
            run(jacobi, unused, rounded<fixpnt<32, 16, Saturate, std::uint32_t>>(
                                    with_singular_values(16, geometric(16, 6), seed)));
        judge("jacobi, fixpnt<32,16,sat>, condition number 1e6", jacobi, 250, 1000);
    }

    // The reference: a tall matrix, zero singular values, a zero matrix, and one column.
    errors unused;
    for (const auto& [what, A] : {std::pair<std::string, matrix>{"tall", with_singular_values(20, geometric(7, 3), 1)},
                                  {"rank 3 of 6", with_singular_values(6, {1, 0.5, 0.1, 0, 0, 0}, 2)},
                                  {"one column", with_singular_values(5, {2}, 3)}}) {
        errors gk;
        run(unused, gk, A);
        judge("golub_kahan, double, " + what, gk, 30, 60);
    }
    matrix Z(4, 4), D(4, 4);
    for (std::size_t i = 0; i < 4; ++i)
        for (std::size_t j = 0; j < 4; ++j) {
            Z(i, j) = 0;
            // Upper bidiagonal with a zero in the middle of its diagonal.
            D(i, j) = i == j ? (i == 1 ? 0.0 : 1.0 + double(i)) : (j == i + 1 ? 1.0 : 0.0);
        }
    for (const auto* A : {&Z, &D}) {
        errors gk;
        run(unused, gk, *A);
        judge(A == &Z ? "golub_kahan, double, zero" : "golub_kahan, double, zero on the diagonal", gk, 30, 60);
    }

    // Known singular values.
    const auto r = sw::mp_numerics::golub_kahan_svd(with_singular_values(8, {5, 4, 3, 2, 1, 0.5, 0.25, 0.125}, 4));
    double worst = 0;
    const double expected[] = {5, 4, 3, 2, 1, 0.5, 0.25, 0.125};
    for (std::size_t i = 0; i < 8; ++i) worst = worse(worst, std::abs(r.s[i] - expected[i]));
    report(worst < 1e-13, "golub_kahan, double: known singular values, error " + std::to_string(worst));

    // Entries near the largest double: the sum of two of them overflows.
    for (const double scale : {1.0, 1e308}) {
        matrix B(2, 2);
        B(0, 0) = B(0, 1) = B(1, 1) = scale;
        B(1, 0) = 0;
        const auto g = sw::mp_numerics::golub_kahan_svd(B);
        const double phi = (1 + std::sqrt(5.0)) / 2;
        const double error = worse(std::abs(g.s[0] / scale - phi), std::abs(g.s[1] / scale - (phi - 1)));
        report(error < 1e-15 * 8, std::string("golub_kahan, double: [1 1; 0 1] times ") + (scale == 1 ? "1" : "1e308"));
    }

    return failures == 0 ? 0 : 1;
}
