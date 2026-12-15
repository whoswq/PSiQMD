#pragma once

/**
 * @file SilveraGoldmanModel.h
 * @brief One isotropic site per hydrogen molecule with a fixed 16 bohr cutoff.
 */

#include <algorithm>
#include <cmath>

#include "PairEvaluation.h"
#include "core/math/constants.h"

namespace psiqmd::pimd {
namespace pair {

/// The short-distance damping multiplies only the inverse powers. The
/// positive C9 term is the effective three-body contribution in this pair law.
class SilveraGoldman {
   public:
    static constexpr bool skip_coincident = false;
    static constexpr Real default_mass    = 2 * units::mass_h;
    SilveraGoldman(const input::Json& section, Parameters& params);
    static Array lattice(int count, const Matrix3& cell);

    RadialValue operator()(Real r2) const {
        const Real r          = std::sqrt(r2);
        const Real inv        = 1 / r;
        const Real repulsion  = std::exp(1.713 - 1.5671 * r - 0.00993 * r2);
        const Real derivative = -(1.5671 + 2 * 0.00993 * r) * repulsion;
        // Below 0.2 bohr the damping exponential underflows. Bound the
        // inverse powers there so a vanishing damping factor multiplies a finite value.
        const Real a  = std::min(inv, Real(5));
        const Real a2 = a * a;
        const Real a6 = a2 * a2 * a2;
        // Dispersion is a^6 p(a), with q(a) = -6 p(a) - a p'(a).
        const Real p      = -c6 + a2 * (-215.2 + a * (143.1 - 4813.9 * a));
        const Real q      = 6 * c6 + a2 * (8 * 215.2 + a * (10 * 4813.9 * a - 9 * 143.1));
        const Real z      = std::max(damping_radius * a - 1, Real(0));
        const Real damped = a6 * std::exp(-z * z);
        const Real slope  = damped * (q + 2 * z * damping_radius * a * p) * a;
        return {repulsion + damped * p, (derivative + slope) * inv};
    }

   private:
    static constexpr Real c6             = 12.14;  ///< Hartree bohr^6
    static constexpr Real damping_radius = 8.32;   ///< Bohr
};

}  // namespace pair

using SilveraGoldmanModel = pair::PairModel<pair::SilveraGoldman>;

}  // namespace psiqmd::pimd
