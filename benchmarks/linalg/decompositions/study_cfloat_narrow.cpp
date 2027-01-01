// decompositions study: cfloat from 8 to 32 bits.
#include "cfloat_variants.hpp"

namespace study {

void add_cfloat_narrow(std::vector<job>& jobs) {
    add_cfloat<8, 4, std::uint8_t>(jobs);
    add_cfloat<16, 5, std::uint16_t>(jobs);
    add_cfloat<24, 8, std::uint32_t>(jobs);
    add_cfloat<32, 8, std::uint32_t>(jobs);
}

} // namespace study
