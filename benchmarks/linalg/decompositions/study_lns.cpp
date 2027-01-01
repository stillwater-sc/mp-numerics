// decompositions study: logarithmic number systems with the ranges of binary16
// and binary32. Products and quotients are exact in lns; sums are rounded. lns
// values are not dyadic, so the measures read them through double (exact.hpp),
// which rounds 2^-29 below lns<32,23>'s own resolution.
#include "study.hpp"

#include <universal/number/lns/lns.hpp>

namespace study {

void add_lns(std::vector<job>& jobs) {
    using sw::universal::lns;
    add<lns<16, 10, std::uint16_t>>(jobs, {"lns<16,10>", "lns", "rbits10", 16});
    add<lns<32, 23, std::uint32_t>>(jobs, {"lns<32,23>", "lns", "rbits23", 32});
}

} // namespace study
