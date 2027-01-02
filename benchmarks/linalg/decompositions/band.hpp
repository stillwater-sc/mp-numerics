#pragma once
// decompositions study: QR of structured square matrices, where most entries are zero.
//   householder   sw::mp_numerics::structured_householder_qr
//   givens        sw::mp_numerics::structured_givens_qr
// Both skip the rows and columns that are zero (structured_qr.hpp).
//
// The structures, with random entries of magnitude 1/4 to 1:
//   tridiagonal   one diagonal below and one above the main one
//   band          p below and p above, p = 4 in the accuracy study
//   hessenberg    one below, and a full upper triangle
//   periodic      tridiagonal, with entries in the two far corners
//   arrow         the first row, the first column and the diagonal
// The accuracy study scales column j by 10^(-d j / (n - 1)), for d = 0 up to 16 decades.
// The cost study counts operations and nonzeros in double, and does not depend on a type.
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <string>
#include <vector>

#include <sw/mp_numerics/counted.hpp>
#include <sw/mp_numerics/structured_qr.hpp>

#include "study.hpp"

namespace study {

inline constexpr const char* all_band[] = {"householder", "givens"};
inline constexpr const char* structures[] = {"tridiagonal", "band", "hessenberg", "periodic", "arrow"};

inline bool in_structure(const std::string& s, std::size_t n, std::size_t p, std::size_t i, std::size_t j) {
    if (s == "arrow") return i == j || i == 0 || j == 0;
    if (s == "hessenberg") return i <= j + 1;
    if (s == "periodic" && ((i == 0 && j == n - 1) || (j == 0 && i == n - 1))) return true;
    const std::size_t w = s == "band" ? p : 1;
    return i <= j + w && j <= i + w;
}

/// The entries are doubles, and the grading is applied in qd.
inline matrix<qd> make_structured(const std::string& s, std::size_t n, std::size_t p, double decades, int sample) {
    seeded r("band/" + s + "/" + std::to_string(n) + "/" + std::to_string(p) + "/" + std::to_string(sample));
    const auto scale = geometric(n, decades);
    matrix<qd> A(n, n);
    for (std::size_t i = 0; i < n; ++i)
        for (std::size_t j = 0; j < n; ++j) {
            const double u = 2 * r.uniform() - 1;
            const double x = u < 0 ? -0.25 + 0.75 * u : 0.25 + 0.75 * u;
            A(i, j) = in_structure(s, n, p, i, j) ? qd(x) * scale[j] : qd(0);
        }
    return A;
}

inline std::vector<qr_group> make_band_problems(const config& cfg) {
    std::vector<qr_group> out;
    for (const char* s : structures)
        for (double d : cfg.band_decades) {
            qr_group g{s, cfg.band_n, cfg.band_n, d, 0, {}};
            for (int i = 0; i < cfg.samples; ++i) g.A.push_back(make_structured(s, cfg.band_n, 4, d, i));
            out.push_back(std::move(g));
        }
    return out;
}

template <typename T>
void run_band(const type_desc& t, const problems& P, const config& cfg, results& out) {
    const double eps = double(std::numeric_limits<T>::epsilon());
    for (const qr_group& g : P.band) {
        if (!in_reach("graded", g.param, eps, cfg)) continue;
        for (const std::string method : all_band) {
            band_row w{t, eps, method, g.cls, g.n, g.param};
            for (const matrix<qd>& Aq : g.A) {
                const matrix<T> A = round_matrix<T>(Aq);
                ++w.samples;
                try {
                    auto f = method == "givens" ? sw::mp_numerics::structured_givens_qr(A)
                                                : sw::mp_numerics::structured_householder_qr(A);
                    bool fin = true;
                    for (std::size_t i = 0; i < g.n; ++i)
                        for (std::size_t j = 0; j < g.n; ++j) fin = fin && finite(f.Q(i, j)) && finite(f.R(i, j));
                    if (!fin) { ++w.nonfinite; continue; }
                    const qr_error e = measure(A, factors<T>{std::move(f.Q), std::move(f.R)});
                    w.bwd.push_back(e.bwd);
                    w.bwd_col.push_back(e.bwd_col);
                    w.orth.push_back(e.orth);
                } catch (const std::exception&) {
                    ++w.thrown;
                }
            }
            out.band.push_back(std::move(w));
        }
    }
}

/// What one method takes to reduce one matrix to R. Q is not formed.
struct cost_row {
    std::string matrix;
    std::size_t n, p;   // p: diagonals below the main one, and above it
    std::string method;
    std::uint64_t operations = 0;
    std::size_t nonzeros_a = 0, nonzeros_peak = 0, nonzeros_r = 0;
    std::size_t stored = 0;   // numbers that represent Q: v and tau, or c and s
};

/// The cost of both methods, and of mtl::qr_factor, which treats every entry as nonzero.
inline std::vector<cost_row> band_costs(const config& cfg) {
    using sw::mp_numerics::counted;
    auto nonzeros = [](const matrix<counted>& A) {
        std::size_t k = 0;
        for (std::size_t i = 0; i < A.num_rows(); ++i)
            for (std::size_t j = 0; j < A.num_cols(); ++j) k += A(i, j) == counted(0) ? 0 : 1;
        return k;
    };
    std::vector<cost_row> out;
    auto add = [&](const std::string& s, std::size_t n, std::size_t p) {
        const matrix<qd> Aq = make_structured(s, n, p, 0, 0);
        matrix<counted> A(n, n);
        for (std::size_t i = 0; i < n; ++i)
            for (std::size_t j = 0; j < n; ++j) A(i, j) = counted(double(Aq(i, j)));
        {
            cost_row w{s, n, p, "householder"};
            matrix<counted> R(A);
            w.nonzeros_a = w.nonzeros_peak = nonzeros(A);
            counted::operations() = 0;
            sw::mp_numerics::structured_householder(R, [&](const auto& rows, const auto&, const counted&) {
                w.nonzeros_peak = std::max(w.nonzeros_peak, nonzeros(R));
                w.stored += rows.size();   // v without v(0) = 1, and tau
            });
            w.operations = counted::operations();
            w.nonzeros_r = nonzeros(R);
            out.push_back(w);
        }
        {
            cost_row w{s, n, p, "givens"};
            matrix<counted> R(A);
            w.nonzeros_a = w.nonzeros_peak = nonzeros(A);
            counted::operations() = 0;
            sw::mp_numerics::structured_givens(R, [&](std::size_t, std::size_t, const counted&, const counted&) {
                w.nonzeros_peak = std::max(w.nonzeros_peak, nonzeros(R));
                w.stored += 2;
            });
            w.operations = counted::operations();
            w.nonzeros_r = nonzeros(R);
            out.push_back(w);
        }
        {
            cost_row w{s, n, p, "householder_mtl5"};   // its storage is dense
            matrix<counted> F(A);
            vector<counted> tau(n);
            counted::operations() = 0;
            mtl::qr_factor(F, tau);
            w.operations = counted::operations();
            w.nonzeros_a = nonzeros(A);
            w.nonzeros_peak = n * n;
            w.nonzeros_r = nonzeros(mtl::qr_extract_R(F));
            w.stored = n * (n + 1) / 2;
            out.push_back(w);
        }
    };
    for (std::size_t n : cfg.cost_sizes)
        for (const char* s : structures) add(s, n, std::string(s) == "band" ? 4 : 1);
    // The bandwidth, from tridiagonal to dense.
    const std::size_t n = cfg.cost_sizes.back();
    for (std::size_t p = 1; p < n; p *= 2)
        if (p != 4) add("band", n, p);
    add("band", n, n - 1);
    return out;
}

} // namespace study
