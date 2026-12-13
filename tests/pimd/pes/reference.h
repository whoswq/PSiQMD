// Shared by the migrated single-molecule tests. All comparisons run in Release.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <iomanip>
#include <limits>
#include <numeric>
#include <sstream>

#include "../check.h"
#include "model/molecular_pes/SmallMoleculeModel.h"

namespace {
using namespace psiqmd::pimd;
void near(Real actual, Real expected, Real bound, const char* what) {
    if (!(std::abs(actual - expected) <= bound)) {
        std::ostringstream message;
        message << std::setprecision(17) << what << " got " << actual << ", expected " << expected << " +/- " << bound;
        throw std::runtime_error(message.str());
    }
}

template <std::size_t N>
std::array<Real, N> fixed(const Array& values) {
    check(values.size() == N, "species coordinate count");
    std::array<Real, N> a;
    std::copy(values.begin(), values.end(), a.begin());
    return a;
}

template <std::size_t N>
struct Result {
    Real                    energy = std::numeric_limits<Real>::quiet_NaN();
    std::array<Real, N>     gradient{};
    std::array<Real, N * N> hessian{};
};

template <std::size_t N>
Result<N> evaluate(AbstractModel& pes, const std::array<Real, N>& x, int order = 1) {
    Result<N> result;
    pes.evaluate({x, {}}, {result.energy,
                           order >= 1 ? View(result.gradient) : View{},
                           order == 2 ? View(result.hessian) : View{},
                           {},
                           {}});
    return result;
}
}  // namespace
