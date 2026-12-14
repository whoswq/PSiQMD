// Ewald self interaction shared by direct summation and PME.
#pragma once

#include <cmath>

#include "core/math/constants.h"
#include "types.h"

namespace psiqmd::pimd::electrostatics {

// Return -coulomb * alpha/sqrt(pi) * sum_i q_i^2 in Hartree. If supplied,
// charge_gradient[sites.size] accumulates the self contribution to dU/dq.
inline Real self_energy(SitesView sites, Real alpha, Real coulomb, Real* charge_gradient = nullptr) {
    Real       sumq2     = 0;
    const Real prefactor = -coulomb * alpha / std::sqrt(psiqmd::pimd::units::pi);
    for (std::size_t i = 0; i < sites.size; ++i) {
        sumq2 += sites.charges[i] * sites.charges[i];
        if (charge_gradient) { charge_gradient[i] += 2 * prefactor * sites.charges[i]; }
    }
    return prefactor * sumq2;
}

}  // namespace psiqmd::pimd::electrostatics
