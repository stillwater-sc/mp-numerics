// decompositions study: cfloat from 40 to 64 bits, all with double's 11-bit exponent.
#include "cfloat_variants.hpp"

namespace study {

void add_cfloat_mid(std::vector<job>& jobs) {
    add_cfloat<40, 11, std::uint32_t>(jobs);
    add_cfloat<44, 11, std::uint32_t>(jobs);
    add_cfloat<48, 11, std::uint32_t>(jobs);
    add_cfloat<52, 11, std::uint32_t>(jobs);
    add_cfloat<56, 11, std::uint32_t>(jobs);
    add_cfloat<60, 11, std::uint32_t>(jobs);
    add_cfloat<64, 11, std::uint32_t>(jobs);
}

} // namespace study
