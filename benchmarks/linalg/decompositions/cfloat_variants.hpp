#pragma once
// decompositions study: one cfloat size in three variants. Exponent sizes are
// the givens_householder study's: IEEE 754's where it defines the size, and
// those of the next larger IEEE format elsewhere.
//   ieee    gradual underflow, overflow to infinity (IEEE 754 behaviour)
//   nosub   no subnormals: the smallest value is min(), as in many ML formats
//   sat     gradual underflow, overflow saturates to max()
#include <string>

#include "study.hpp"

#include <universal/number/cfloat/cfloat.hpp>

namespace study {

template <unsigned nbits, unsigned es, typename bt>
void add_cfloat(std::vector<job>& jobs) {
    using sw::universal::cfloat;
    const std::string n = "cfloat<" + std::to_string(nbits) + "," + std::to_string(es);
    add<cfloat<nbits, es, bt, true, false, false>>(jobs, {n + ">", "cfloat", "ieee", int(nbits)});
    add<cfloat<nbits, es, bt, false, false, false>>(jobs, {n + ",nosub>", "cfloat", "nosub", int(nbits)});
    add<cfloat<nbits, es, bt, true, false, true>>(jobs, {n + ",sat>", "cfloat", "sat", int(nbits)});
}

} // namespace study
