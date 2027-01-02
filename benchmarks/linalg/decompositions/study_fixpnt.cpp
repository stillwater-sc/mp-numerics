// decompositions study: fixed point, with the binary point in the middle,
// wrapping (modulo) and saturating on overflow.
//
// A fixpnt division by zero otherwise prints a message and returns 0 (modulo)
// or maxpos (saturate), which no later test can tell from a result. Thrown,
// it is counted in the CSVs' thrown column. Only this translation unit
// instantiates fixpnt, so the setting is the same wherever fixpnt is used.
#define FIXPNT_THROW_ARITHMETIC_EXCEPTION 1
#include "study.hpp"

#include <universal/number/fixpnt/fixpnt.hpp>

namespace study {

void add_fixpnt(std::vector<job>& jobs) {
    using sw::universal::fixpnt;
    using sw::universal::Modulo;
    using sw::universal::Saturate;
    add<fixpnt<16, 8, Modulo, std::uint16_t>>(jobs, {"fixpnt<16,8,mod>", "fixpnt", "modulo", 16});
    add<fixpnt<16, 8, Saturate, std::uint16_t>>(jobs, {"fixpnt<16,8,sat>", "fixpnt", "saturate", 16});
    add<fixpnt<32, 16, Modulo, std::uint32_t>>(jobs, {"fixpnt<32,16,mod>", "fixpnt", "modulo", 32});
    add<fixpnt<32, 16, Saturate, std::uint32_t>>(jobs, {"fixpnt<32,16,sat>", "fixpnt", "saturate", 32});
}

} // namespace study
