// decompositions study: linear takums (base 2), with the specified three
// regime bits.
#include "study.hpp"

#include <universal/number/takum/takum.hpp>

namespace study {

void add_takum(std::vector<job>& jobs) {
    using sw::universal::takum;
    add<takum<16>>(jobs, {"takum<16>", "takum", "linear", 16});
    add<takum<32>>(jobs, {"takum<32>", "takum", "linear", 32});
    add<takum<64>>(jobs, {"takum<64>", "takum", "linear", 64});
}

} // namespace study
