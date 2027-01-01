// decompositions study: cfloat wider than double, in range as well as precision.
#include "cfloat_variants.hpp"

namespace study {

void add_cfloat_wide(std::vector<job>& jobs) {
    add_cfloat<80, 15, std::uint32_t>(jobs);
    add_cfloat<128, 15, std::uint32_t>(jobs);
    add_cfloat<256, 19, std::uint32_t>(jobs);
}

} // namespace study
