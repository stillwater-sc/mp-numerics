// test_structured_qr: QR of banded and other structured matrices, by reflectors and by
// rotations that skip zeros: accuracy across types, fill-in, and operation counts. Returns
// non-zero on failure.
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <iostream>
#include <limits>
#include <random>
#include <string>
#include <vector>

#include <mtl/mat/dense2D.hpp>

#include <sw/mp_numerics/counted.hpp>
#include <sw/mp_numerics/exact.hpp>
#include <sw/mp_numerics/givens_qr.hpp>
#include <sw/mp_numerics/structured_qr.hpp>

#include <universal/number/cfloat/cfloat.hpp>
#include <universal/number/fixpnt/fixpnt.hpp>
#include <universal/number/posit/posit.hpp>

namespace {

using namespace sw::mp_numerics;
template <typename T>
using matrix = mtl::mat::dense2D<T>;

int failures = 0;

void report(bool ok, const std::string& what) {
    (ok ? std::cout << "ok:   " : std::cerr << "FAIL: ") << what << '\n';
    if (!ok) ++failures;
}

using pattern = std::function<bool(std::size_t, std::size_t)>;

pattern banded(std::size_t p, std::size_t q) {
    return [=](std::size_t i, std::size_t j) { return i <= j + p && j <= i + q; };
}
bool arrow(std::size_t i, std::size_t j) { return i == j || i == 0 || j == 0; }

/// Random entries of magnitude 1/4 to 1 where the pattern holds, zero elsewhere.
template <typename T>
matrix<T> with_pattern(std::size_t m, std::size_t n, const pattern& in, unsigned seed) {
    std::mt19937_64 g(seed);
    matrix<T> A(m, n);
    for (std::size_t i = 0; i < m; ++i)
        for (std::size_t j = 0; j < n; ++j) {
            const double u = double(g() >> 11) * 0x1.0p-53;
            A(i, j) = T(in(i, j) ? (u < 0.5 ? -1 : 1) * (0.25 + 0.75 * std::fabs(2 * u - 1)) : 0.0);
        }
    return A;
}

template <typename T>
std::size_t nonzeros(const matrix<T>& A) {
    std::size_t k = 0;
    for (std::size_t i = 0; i < A.num_rows(); ++i)
        for (std::size_t j = 0; j < A.num_cols(); ++j) k += A(i, j) == T(0) ? 0 : 1;
    return k;
}

/// ||A - Q R||_F / ||A||_F and ||Q^T Q - I||_F in eps, formed exactly, against a bound, and R
/// upper triangular.
template <typename T>
void judge(const std::string& name, const matrix<T>& A, const structured_qr_result<T>& f, double bound) {
    const std::size_t m = A.num_rows(), n = A.num_cols();
    double e2 = 0, a2 = 0, o2 = 0;
    bool upper = true;
    for (std::size_t i = 0; i < m; ++i) {
        for (std::size_t j = 0; j < n; ++j) {
            exact e = to_exact(A(i, j));
            for (std::size_t k = 0; k < m; ++k) e -= to_exact(f.Q(i, k)) * to_exact(f.R(k, j));
            e2 += double(e) * double(e);
            a2 += double(A(i, j)) * double(A(i, j));
            upper = upper && (i <= j || f.R(i, j) == T(0));
        }
        for (std::size_t j = 0; j < m; ++j) {
            exact e(i == j ? -1.0 : 0.0);
            for (std::size_t k = 0; k < m; ++k) e += to_exact(f.Q(k, i)) * to_exact(f.Q(k, j));
            o2 += double(e) * double(e);
        }
    }
    const double eps = double(std::numeric_limits<T>::epsilon());
    const double bwd = std::sqrt(e2 / a2) / eps, orth = std::sqrt(o2) / eps;
    report(upper && bwd <= bound && orth <= bound,
           name + ": backward " + std::to_string(bwd) + " eps, orthogonality " + std::to_string(orth) + " eps");
}

template <typename T>
void check(const std::string& type, double bound) {
    const std::pair<const char*, pattern> shapes[] = {
        {"tridiagonal", banded(1, 1)}, {"band 2,1", banded(2, 1)}, {"Hessenberg", banded(1, 12)}, {"arrow", arrow}};
    for (const auto& [name, in] : shapes) {
        const auto A = with_pattern<T>(12, 12, in, 7);
        judge("householder, " + type + ", " + name, A, structured_householder_qr(A), bound);
        judge("givens, " + type + ", " + name, A, structured_givens_qr(A), bound);
    }
    const auto A = with_pattern<T>(14, 9, banded(3, 2), 8);
    judge("householder, " + type + ", 14 x 9 band", A, structured_householder_qr(A), bound);
    judge("givens, " + type + ", 14 x 9 band", A, structured_givens_qr(A), bound);
}

/// Operations and the most nonzeros at any time.
struct cost {
    std::uint64_t operations;
    std::size_t peak, r;
};

cost householder_cost(const matrix<counted>& A) {
    matrix<counted> R(A);
    std::size_t peak = nonzeros(A);
    counted::operations() = 0;
    structured_householder(R, [&](const auto&, const auto&, const counted&) { peak = std::max(peak, nonzeros(R)); });
    return {counted::operations(), peak, nonzeros(R)};
}

cost givens_cost(const matrix<counted>& A) {
    matrix<counted> R(A);
    std::size_t peak = nonzeros(A);
    counted::operations() = 0;
    structured_givens(R, [&](std::size_t, std::size_t, const counted&, const counted&) {
        peak = std::max(peak, nonzeros(R));
    });
    return {counted::operations(), peak, nonzeros(R)};
}

} // namespace

int main() {
    using namespace sw::universal;

    check<double>("double", 20);
    check<cfloat<16, 5, std::uint16_t, true, false, false>>("cfloat<16,5>", 20);
    check<posit<32, 2>>("posit<32,2>", 20);
    check<fixpnt<32, 16, Saturate, std::uint32_t>>("fixpnt<32,16>", 200);

    // On a band the rotations are givens_qr's, bit for bit.
    {
        const auto A = with_pattern<double>(20, 20, banded(3, 2), 3);
        const auto f = structured_givens_qr(A);
        const auto g = givens_qr(A);
        bool same = true;
        for (std::size_t i = 0; i < 20; ++i)
            for (std::size_t j = 0; j < 20; ++j) same = same && f.Q(i, j) == g.Q(i, j) && f.R(i, j) == g.R(i, j);
        report(same, "givens on a band is givens_qr, bit for bit");
    }

    // counted: the value is double's, and every operation counts once.
    {
        counted::operations() = 0;
        const counted x(3.0), y(4.0);
        const counted r = sqrt(x * x + y * y) / counted(2) - counted(0.5);
        report(double(r) == 2.0 && counted::operations() == 6, "counted: value and number of operations");
    }

    // A count does not depend on what was counted before. MTL5's generic scaling builds a table
    // on first use, and counted does not take that path.
    {
        const auto A = with_pattern<counted>(8, 8, banded(1, 1), 9);
        const cost first = householder_cost(A), second = householder_cost(A);
        report(first.operations == second.operations,
               "counted: the same count twice, " + std::to_string(first.operations));
    }

    // R of a band (p, q) has bandwidth p + q with either method.
    {
        const auto A = with_pattern<counted>(30, 30, banded(3, 2), 4);
        const cost h = householder_cost(A), g = givens_cost(A);
        std::size_t full = 0;
        for (std::size_t i = 0; i < 30; ++i) full += std::min<std::size_t>(6, 30 - i);
        report(h.r == full && g.r == full, "band: R has bandwidth p + q with both methods");
    }

    // A tridiagonal step: a reflector of two rows costs as much to apply as a rotation.
    // Givens forms a rotation in 6 operations; 2 columns are updated, and 1 at the last step.
    {
        const std::size_t n = 40;
        const cost g = givens_cost(with_pattern<counted>(n, n, banded(1, 1), 5));
        report(g.operations == (n - 1) * 6 + 6 * (2 * (n - 1) - 1),
               "tridiagonal: " + std::to_string(g.operations) + " operations by rotations");
    }

    // Arrow with a dense first row and column: the first reflector fills the matrix, and
    // rotations keep it Hessenberg.
    {
        const std::size_t n = 30;
        const auto A = with_pattern<counted>(n, n, arrow, 6);
        const cost h = householder_cost(A), g = givens_cost(A);
        report(h.peak == n * n - (n - 1), "arrow: a reflector fills the matrix, " + std::to_string(h.peak));
        report(g.peak < n * (n + 1) / 2 + n, "arrow: rotations keep it nearly triangular, " + std::to_string(g.peak));
        report(5 * g.operations < h.operations, "arrow: rotations take less than a fifth of the operations");
    }

    return failures == 0 ? 0 : 1;
}
