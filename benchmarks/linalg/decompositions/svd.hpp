#pragma once
// decompositions study: the singular value decomposition A = U S V^T of a square A.
//   jacobi         mtl::svd: one-sided Jacobi rotations applied to the columns of A
//                  until every pair is orthogonal, or further sweeps gain
//                  nothing; it gives up after 60 sweeps
//   golub_kahan    sw::mp_numerics::golub_kahan_svd: reduction to bidiagonal form by
//                  reflectors, then the implicit QR iteration; it gives up after 60
//                  sweeps for one singular value
//
// Each singular value is compared with that of the matrix the type stores, from a
// one-sided Jacobi iteration in qd. qd resolves a singular value down to about
// 1e-60 sigma_1. Below 1e-50 sigma_1 the stored matrix counts as singular, and
// contributes no relative error.
#include <exception>
#include <string>
#include <utility>
#include <vector>

#include <mtl/operation/svd.hpp>

#include <sw/mp_numerics/golub_kahan_svd.hpp>

#include "study.hpp"

namespace study {

/// The errors of one computed U, s and V, each formed exactly and rounded once.
struct svd_error {
    double bwd;      ///< ||A V - U S||_F / ||A||_F
    double orth_u;   ///< ||U^T U - I||_F
    double orth_v;   ///< ||V^T V - I||_F
};

template <typename T>
struct svd_factors {
    matrix<T> U;
    std::vector<T> s;
    matrix<T> V;
};

inline constexpr const char* all_svd[] = {"jacobi", "golub_kahan"};

template <typename T>
svd_factors<T> decompose(const std::string& method, const matrix<T>& A) {
    if (method == "golub_kahan") {
        auto r = sw::mp_numerics::golub_kahan_svd(A);
        return {std::move(r.U), std::move(r.s), std::move(r.V)};
    }
    svd_factors<T> f;
    matrix<T> S;
    mtl::svd(A, f.U, S, f.V);
    for (std::size_t i = 0; i < A.num_cols(); ++i) f.s.push_back(S(i, i));
    return f;
}

template <typename T>
svd_error measure_svd(const matrix<T>& A, const svd_factors<T>& f) {
    using sw::mp_numerics::exact;
    using sw::mp_numerics::to_exact;
    const std::size_t n = A.num_rows();
    std::vector<exact> XA(n * n), XU(n * n), XV(n * n), XS(n);
    try {
        for (std::size_t i = 0; i < n; ++i) {
            XS[i] = to_exact(f.s[i]);
            for (std::size_t j = 0; j < n; ++j) {
                XA[i * n + j] = to_exact(A(i, j));
                XU[i * n + j] = to_exact(f.U(i, j));
                XV[i * n + j] = to_exact(f.V(i, j));
            }
        }
    } catch (const sw::mp_numerics::unreadable_value&) {
        return {HUGE_VAL, HUGE_VAL, HUGE_VAL};
    }
    double err = 0, norm_a = 0;
    for (std::size_t i = 0; i < n; ++i)
        for (std::size_t j = 0; j < n; ++j) {
            exact e(0.0);
            for (std::size_t k = 0; k < n; ++k) e += XA[i * n + k] * XV[k * n + j];
            e -= XU[i * n + j] * XS[j];
            const double d = double(e), a = double(XA[i * n + j]);
            err += d * d;
            norm_a += a * a;
        }
    auto orthogonality = [n](const std::vector<exact>& X) {
        double sum = 0;
        for (std::size_t i = 0; i < n; ++i)
            for (std::size_t j = i; j < n; ++j) {
                exact e(i == j ? -1.0 : 0.0);
                for (std::size_t k = 0; k < n; ++k) e += X[k * n + i] * X[k * n + j];
                const double d = double(e);
                sum += (i == j ? 1.0 : 2.0) * d * d;
            }
        return std::sqrt(sum);
    };
    return {std::sqrt(err / norm_a), orthogonality(XU), orthogonality(XV)};
}

template <typename T>
void run_svd(const type_desc& t, const problems& P, const config& cfg, results& out) {
    const double eps = double(std::numeric_limits<T>::epsilon());
    for (const qr_group& g : P.svd) {
        if (!in_reach(g.cls, g.param, eps, cfg)) continue;
        std::vector<svd_row> rows;
        for (const char* m : all_svd) rows.push_back({t, eps, m, g.cls, g.n, g.param, g.kappa});
        for (const matrix<qd>& Aq : g.A) {
            const matrix<T> A = round_matrix<T>(Aq);
            matrix<qd> Uq, Sq, Vq;
            if constexpr (qd_is_a_reference<T>) mtl::svd(exact_matrix(A), Uq, Sq, Vq);
            for (svd_row& w : rows) {
                ++w.samples;
                try {
                    const svd_factors<T> f = decompose(w.method, A);
                    bool fin = true;
                    for (std::size_t i = 0; i < g.n; ++i) {
                        fin = fin && finite(f.s[i]);
                        for (std::size_t j = 0; j < g.n; ++j) fin = fin && finite(f.U(i, j)) && finite(f.V(i, j));
                    }
                    if (!fin) { ++w.nonfinite; continue; }
                    const svd_error e = measure_svd(A, f);
                    w.bwd.push_back(e.bwd);
                    w.orth_u.push_back(e.orth_u);
                    w.orth_v.push_back(e.orth_v);
                    if constexpr (qd_is_a_reference<T>) {
                        const qd top = Sq(0, 0);
                        double worst = 0, worst_rel = 0, last = 0;
                        for (std::size_t i = 0; i < g.n; ++i) {
                            const qd d = abs(to_qd(f.s[i]) - Sq(i, i));
                            worst = std::max(worst, double(d / top));
                            if (Sq(i, i) > qd(1e-50) * top) {
                                last = double(d / Sq(i, i));
                                worst_rel = std::max(worst_rel, last);
                            }
                        }
                        w.sigma_abs.push_back(worst);
                        if (Sq(g.n - 1, g.n - 1) > qd(1e-50) * top) {
                            w.sigma_rel.push_back(worst_rel);
                            w.sigma_min.push_back(last);
                        } else ++w.singular;
                    }
                } catch (const std::exception& e) {
                    if (std::string(e.what()).find("converge") != std::string::npos) ++w.unconverged;
                    else ++w.thrown;
                }
            }
        }
        for (svd_row& w : rows) out.svd.push_back(std::move(w));
    }
}

} // namespace study
