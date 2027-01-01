// decompositions study: posits, es = 2 as the 2022 standard fixes it, plus
// posit<16,1> for comparison with earlier results.
#include "study.hpp"

#include <universal/number/posit/posit.hpp>

namespace study {

void add_posit(std::vector<job>& jobs) {
    using sw::universal::posit;
    add<posit<8, 2>>(jobs, {"posit<8,2>", "posit", "es2", 8});
    add<posit<16, 2>>(jobs, {"posit<16,2>", "posit", "es2", 16});
    add<posit<32, 2>>(jobs, {"posit<32,2>", "posit", "es2", 32});
    add<posit<64, 2>>(jobs, {"posit<64,2>", "posit", "es2", 64});
    add<posit<16, 1>>(jobs, {"posit<16,1>", "posit", "es1", 16});
}

} // namespace study
