// test_householder_qr: qr_factor_recomputed_pivot (householder_qr.hpp), the
// Householder QR that applies each reflector to its own column, against MTL5's
// qr_factor, which stores the reflector's beta. Returns non-zero on failure.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <limits>
#include <random>

#include <mtl/mat/dense2D.hpp>
#include <mtl/operation/householder.hpp>
#include <mtl/operation/qr.hpp>
#include <mtl/vec/dense_vector.hpp>

#include <sw/mp_numerics/householder_qr.hpp>

#include <universal/number/fixpnt/fixpnt.hpp>
#include <universal/number/posit/posit.hpp>

namespace {

using namespace sw::mp_numerics;

int failures = 0;

void check(bool ok, const char* what) {
    if (!ok) { std::cerr << "FAIL: " << what << '\n'; ++failures; }
    else std::cout << "ok:   " << what << '\n';
}

} // namespace

int main() {
    // A fixed-point column at resolution: x = (0, u, u, u, u), u = 2^-8, so
    // ||x|| = 2u is representable. The products v(i) x(i) = u/2 round to 0,
    // so recomputing R(0,0) as x0 - tau (v^T x) gives 0; beta is -2u. Every
    // other part of the two factorizations agrees.
    {
        using F = sw::universal::fixpnt<16, 8, sw::universal::Saturate, std::uint16_t>;
        const F u(std::ldexp(1.0, -8));
        mtl::mat::dense2D<F> A(5, 1);
        A(0, 0) = F(0);
        for (std::size_t i = 1; i < 5; ++i) A(i, 0) = u;
        mtl::mat::dense2D<F> B(A);
        mtl::vec::dense_vector<F> tau(1), tb(1);
        mtl::qr_factor(A, tau);
        qr_factor_recomputed_pivot(B, tb);
        std::cout << "      fixpnt<16,8> (0, u, u, u, u): qr_factor R(0,0) = " << double(A(0, 0))
                  << ", recomputed = " << double(B(0, 0)) << '\n';
        check(A(0, 0) == F(-2.0 * double(u)), "fixpnt<16,8>: qr_factor's pivot is beta = -2u");
        check(B(0, 0) == F(0), "fixpnt<16,8>: the recomputed pivot is 0");
        bool same = tau(0) == tb(0);
        for (std::size_t i = 1; i < 5; ++i) same = same && A(i, 0) == B(i, 0);
        check(same, "fixpnt<16,8>: the reflector itself is qr_factor's");
    }

    // In double the two differ only by the rounding of the diagonal: the rest
    // of R, and Q, follow from it.
    {
        std::mt19937_64 g(31);
        const std::size_t m = 12, n = 8;
        mtl::mat::dense2D<double> A(m, n);
        for (std::size_t i = 0; i < m; ++i)
            for (std::size_t j = 0; j < n; ++j) A(i, j) = double(g() >> 11) * 0x1.0p-53 - 0.5;
        mtl::mat::dense2D<double> F(A), G(A);
        mtl::vec::dense_vector<double> tf(n), tg(n);
        mtl::qr_factor(F, tf);
        qr_factor_recomputed_pivot(G, tg);
        const auto Rf = mtl::qr_extract_R(F), Rg = mtl::qr_extract_R(G);
        const auto Qg = mtl::qr_extract_Q(G, tg);
        double dr = 0, res = 0;
        for (std::size_t i = 0; i < m; ++i)
            for (std::size_t j = 0; j < n; ++j) {
                dr = std::max(dr, std::abs(Rf(i, j) - Rg(i, j)));
                double s = A(i, j);
                for (std::size_t k = 0; k < m; ++k) s -= Qg(i, k) * Rg(k, j);
                res = std::max(res, std::abs(s));
            }
        const double eps = std::numeric_limits<double>::epsilon();
        std::cout << "      double 12x8: max |R - R_recomputed| = " << dr / eps << " eps, max |A - QR| = " << res / eps
                  << " eps\n";
        check(dr <= 16 * eps, "double: R agrees with qr_factor's to rounding");
        check(res <= 16 * eps, "double: the packed result reads back through qr_extract_Q");
    }

    return failures == 0 ? 0 : 1;
}
