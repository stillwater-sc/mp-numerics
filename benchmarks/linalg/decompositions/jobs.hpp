#pragma once
// decompositions study: the jobs, one for each number type. Each family of
// types has a translation unit of its own; cfloat has three.
#include <functional>
#include <vector>

#include "band.hpp"
#include "schur.hpp"
#include "study.hpp"
#include "svd.hpp"

namespace study {

/// One type's share of the study. Jobs are independent and write to results of
/// their own, so they can run in any order and on several threads.
using job = std::function<void(const problems&, const config&, results&)>;

template <typename T>
void add(std::vector<job>& jobs, const type_desc& t) {
    jobs.push_back([t](const problems& P, const config& cfg, results& out) {
        if (cfg.qr) {
            run_qr<T>(t, P, cfg, out);
            if constexpr (qd_is_a_reference<T>) run_ls<T>(t, P, cfg, out);
        }
        if (cfg.schur) run_schur<T>(t, P, cfg, out);
        if (cfg.svd) run_svd<T>(t, P, cfg, out);
        if (cfg.band) run_band<T>(t, P, cfg, out);
    });
}

// One function per family, each in its own translation unit; cfloat is in three.
void add_ieee(std::vector<job>&);
void add_cfloat_narrow(std::vector<job>&);
void add_cfloat_mid(std::vector<job>&);
void add_cfloat_wide(std::vector<job>&);
void add_posit(std::vector<job>&);
void add_lns(std::vector<job>&);
void add_fixpnt(std::vector<job>&);
void add_takum(std::vector<job>&);
void add_dd(std::vector<job>&);
void add_qd(std::vector<job>&);

} // namespace study
