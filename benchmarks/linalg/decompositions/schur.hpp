#pragma once
// decompositions study: the orthogonal similarity reductions of a square A.
//   hessenberg  mtl::hessenberg_factor: A = Q H Q^T, n-2 Householder reflectors
//               applied from both sides
//   schur       mtl::schur: A = Q T Q^T, the same reduction on A scaled to
//               max |a_ij| in [1/2, 1], then the Francis double-shift QR
//               iteration, which gives up after 100 sweeps on one eigenvalue
//
// The matrices are the QR study's square ones, and
//   cyclic      the permutation matrix e_j -> e_(j+1). A QR step without an
//               exceptional shift leaves it unchanged.
#include <exception>
#include <string>
#include <utility>
#include <vector>

#include <mtl/operation/hessenberg.hpp>
#include <mtl/operation/schur.hpp>

#include "study.hpp"

namespace study {

/// The errors of A = Q B Q^T, each formed exactly and rounded once. The
/// backward error is taken as ||A Q - Q B||, which differs from
/// ||A - Q B Q^T|| by a term of the order of ||Q^T Q - I|| ||A||.
struct similarity_error {
    double bwd;    ///< ||A Q - Q B||_F / ||A||_F
    double orth;   ///< ||Q^T Q - I||_F
};

/// B(i, j) must be zero for i > j + 1.
template <typename T>
similarity_error measure_similarity(const matrix<T>& A, const matrix<T>& Q, const matrix<T>& B) {
    using sw::mp_numerics::exact;
    using sw::mp_numerics::to_exact;
    const std::size_t n = A.num_rows();
    std::vector<exact> XA(n * n), XQ(n * n), XB(n * n);
    try {
        for (std::size_t i = 0; i < n; ++i)
            for (std::size_t j = 0; j < n; ++j) {
                XA[i * n + j] = to_exact(A(i, j));
                XQ[i * n + j] = to_exact(Q(i, j));
                XB[i * n + j] = to_exact(B(i, j));
            }
    } catch (const sw::mp_numerics::unreadable_value&) {
        return {HUGE_VAL, HUGE_VAL};
    }
    double err = 0, norm_a = 0, orth = 0;
    for (std::size_t i = 0; i < n; ++i)
        for (std::size_t j = 0; j < n; ++j) {
            exact e(0.0);
            for (std::size_t k = 0; k < n; ++k) e += XA[i * n + k] * XQ[k * n + j];
            for (std::size_t k = 0; k <= std::min(j + 1, n - 1); ++k) e -= XQ[i * n + k] * XB[k * n + j];
            const double d = double(e), a = double(XA[i * n + j]);
            err += d * d;
            norm_a += a * a;
        }
    for (std::size_t i = 0; i < n; ++i)
        for (std::size_t j = i; j < n; ++j) {
            exact e(i == j ? -1.0 : 0.0);
            for (std::size_t k = 0; k < n; ++k) e += XQ[k * n + i] * XQ[k * n + j];
            const double d = double(e);
            orth += (i == j ? 1.0 : 2.0) * d * d;
        }
    return {std::sqrt(err / norm_a), std::sqrt(orth)};
}

inline constexpr const char* all_similarity[] = {"hessenberg", "schur"};

/// Q and B of A = Q B Q^T by the method of that name.
template <typename T>
std::pair<matrix<T>, matrix<T>> reduce(const std::string& method, const matrix<T>& A) {
    if (method == "schur") {
        auto r = mtl::schur(A);
        return {std::move(r.Q), std::move(r.T)};
    }
    matrix<T> F(A);
    vector<T> tau;
    mtl::hessenberg_factor(F, tau);
    return {mtl::hessenberg_extract_Q(F, tau), mtl::hessenberg_extract_H(F)};
}

template <typename T>
void run_schur(const type_desc& t, const problems& P, const config& cfg, results& out) {
    const double eps = double(std::numeric_limits<T>::epsilon());
    for (const qr_group& g : P.schur) {
        if (!in_reach(g.cls, g.param, eps, cfg)) continue;
        std::vector<schur_row> rows;
        for (const char* m : all_similarity) rows.push_back({t, eps, m, g.cls, g.n, g.param, g.kappa});
        for (const matrix<qd>& Aq : g.A) {
            const matrix<T> A = round_matrix<T>(Aq);
            for (schur_row& w : rows) {
                ++w.samples;
                try {
                    const auto [Q, B] = reduce(w.method, A);
                    bool fin = true;
                    for (std::size_t i = 0; i < g.n; ++i)
                        for (std::size_t j = 0; j < g.n; ++j) fin = fin && finite(Q(i, j)) && finite(B(i, j));
                    if (!fin) { ++w.nonfinite; continue; }
                    const similarity_error e = measure_similarity(A, Q, B);
                    w.bwd.push_back(e.bwd);
                    w.orth.push_back(e.orth);
                } catch (const std::exception& e) {
                    // "mtl::schur: QR iteration failed to converge"
                    if (std::string(e.what()).find("converge") != std::string::npos) ++w.unconverged;
                    else ++w.thrown;
                }
            }
        }
        for (schur_row& w : rows) out.schur.push_back(std::move(w));
    }
}

} // namespace study
