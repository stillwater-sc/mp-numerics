// decompositions study: double-double and quad-double, whose range is double's
// and whose precision is two and four times its. The problems are generated in
// qd, so qd factors them as they are, and it has no least-squares rows.
#include "study.hpp"

#include <universal/number/dd/dd.hpp>

namespace study {

void add_dd(std::vector<job>& jobs) {
    add<sw::universal::dd>(jobs, {"dd", "dd", "double-double", 128});
}

void add_qd(std::vector<job>& jobs) {
    add<sw::universal::qd>(jobs, {"qd", "qd", "quad-double", 256});
}

} // namespace study
