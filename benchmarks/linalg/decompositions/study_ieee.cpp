// decompositions study: the hardware IEEE types.
#include "study.hpp"

namespace study {

void add_ieee(std::vector<job>& jobs) {
    add<float>(jobs, {"float", "ieee", "binary32", 32});
    add<double>(jobs, {"double", "ieee", "binary64", 64});
    // x87 80-bit on x86-64, binary128 on aarch64 Linux, double on MSVC and
    // Apple: the bits column records which one ran.
    constexpr int ld_bits = std::numeric_limits<long double>::digits == 64 ? 80
                          : std::numeric_limits<long double>::digits == 113 ? 128 : 64;
    add<long double>(jobs, {"long double", "ieee", "long double", ld_bits});
}

} // namespace study
