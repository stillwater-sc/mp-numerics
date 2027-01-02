// test_schur: mtl::schur in Universal's posits, takum and 16-bit floats. Up to
// MTL5 5.30 it lost the orthogonality of Q in posits, and did not converge for
// some matrices in 16-bit types (mtl5#1231). Returns non-zero on failure.
#include <cmath>
#include <cstdint>
#include <exception>
#include <iostream>
#include <limits>
#include <random>

#include <mtl/mat/dense2D.hpp>
#include <mtl/operation/qr.hpp>
#include <mtl/operation/schur.hpp>
#include <mtl/vec/dense_vector.hpp>

#include <sw/mp_numerics/exact.hpp>

#include <universal/number/cfloat/cfloat.hpp>
#include <universal/number/posit/posit.hpp>
#include <universal/number/takum/takum.hpp>

namespace {

using sw::mp_numerics::exact;
using sw::mp_numerics::to_exact;
using matrix = mtl::mat::dense2D<double>;

int failures = 0;

/// An orthogonal matrix times diag(10^(-decades j / (n-1))).
matrix graded(std::size_t n, unsigned seed, double decades) {
    std::mt19937_64 g(seed);
    matrix F(n, n);
    for (std::size_t i = 0; i < n; ++i)
        for (std::size_t j = 0; j < n; ++j) F(i, j) = double(g() >> 11) * 0x1.0p-53 - 0.5;
    mtl::vec::dense_vector<double> tau(n);
    mtl::qr_factor(F, tau);
    matrix Q = mtl::qr_extract_Q(F, tau);
    for (std::size_t j = 0; j < n; ++j)
        for (std::size_t i = 0; i < n; ++i) Q(i, j) *= std::pow(10.0, -decades * double(j) / double(n - 1));
    return Q;
}

/// The larger of two errors, or NaN if either is one. std::fmax would drop the NaN.
double worse(double a, double b) { return std::isnan(a) || a > b ? a : b; }

/// T is zero below its subdiagonal, and no two entries on the subdiagonal are
/// adjacent: its diagonal blocks are 1x1 or 2x2.
template <typename T>
bool quasi_triangular(const mtl::mat::dense2D<T>& A) {
    const std::size_t n = A.num_rows();
    for (std::size_t i = 2; i < n; ++i) {
        for (std::size_t j = 0; j + 1 < i; ++j)
            if (A(i, j) != T(0)) return false;
        if (A(i, i - 1) != T(0) && A(i - 1, i - 2) != T(0)) return false;
    }
    return true;
}

/// Runs schur on eight matrices, and checks that it converges to a real Schur
/// form with
/// ||A Q - Q T|| / ||A|| and ||Q^T Q - I|| below the two bounds, in eps.
template <typename T>
void check(const char* name, double decades, double bwd_bound, double orth_bound) {
    const std::size_t n = 16;
    const double eps = double(std::numeric_limits<T>::epsilon());
    double bwd = 0, orth = 0;
    int thrown = 0, unreduced = 0;
    for (unsigned seed = 1; seed <= 8; ++seed) {
        const matrix G = graded(n, seed, decades);
        mtl::mat::dense2D<T> A(n, n);
        for (std::size_t i = 0; i < n; ++i)
            for (std::size_t j = 0; j < n; ++j) A(i, j) = T(G(i, j));
        try {
            const auto r = mtl::schur(A);
            if (!quasi_triangular(r.T)) ++unreduced;
            double e2 = 0, a2 = 0, o2 = 0;
            for (std::size_t i = 0; i < n; ++i)
                for (std::size_t j = 0; j < n; ++j) {
                    exact e(0.0), o(i == j ? -1.0 : 0.0);
                    for (std::size_t k = 0; k < n; ++k) {
                        e += to_exact(A(i, k)) * to_exact(r.Q(k, j));
                        e -= to_exact(r.Q(i, k)) * to_exact(r.T(k, j));
                        o += to_exact(r.Q(k, i)) * to_exact(r.Q(k, j));
                    }
                    e2 += double(e) * double(e);
                    o2 += double(o) * double(o);
                    a2 += double(A(i, j)) * double(A(i, j));
                }
            bwd = worse(bwd, std::sqrt(e2 / a2) / eps);
            orth = worse(orth, std::sqrt(o2) / eps);
        } catch (const std::exception&) {
            ++thrown;
        }
    }
    const bool ok = thrown == 0 && unreduced == 0 && bwd <= bwd_bound && orth <= orth_bound;
    (ok ? std::cout << "ok:   " : std::cerr << "FAIL: ")
        << name << ", " << decades << " decades: backward " << bwd << " eps, orthogonality " << orth
        << " eps, " << thrown << " of 8 not converged, " << unreduced
        << " not in Schur form\n";
    if (!ok) ++failures;
}

} // namespace

int main() {
    using namespace sw::universal;
    using half = cfloat<16, 5, std::uint16_t, true, false, false>;

    check<double>("double", 0, 30, 80);
    check<posit<32, 2>>("posit<32,2>", 0, 30, 80);
    check<posit<64, 2>>("posit<64,2>", 0, 30, 80);
    check<takum<64>>("takum<64>", 0, 40, 100);

    // Graded until most eigenvalues are near the bottom of the range.
    check<half>("cfloat<16,5>", 6, 30, 200);
    check<half>("cfloat<16,5>", 7, 30, 200);
    check<posit<16, 1>>("posit<16,1>", 6, 30, 300);
    check<posit<16, 1>>("posit<16,1>", 7, 30, 300);

    return failures == 0 ? 0 : 1;
}
