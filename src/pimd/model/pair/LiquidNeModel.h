#pragma once

/**
 * @file LiquidNeModel.h
 * @brief Historical Ne pair fit in its original length units for a 216-site periodic fluid.
 */

#include <cmath>

#include "PairEvaluation.h"
#include "core/math/constants.h"

namespace psiqmd::pimd {
namespace pair {

/// Evaluate A exp(-B x) + C12/x^12 - C10/x^10 - C8/x^8 - C6/x^6 in hartree,
/// where x is the coordinate distance in the fit's historical bohr.
class LiquidNe {
   public:
    static constexpr bool skip_coincident = true;  ///< Original LiquidNe convention
    LiquidNe(const input::Json& section, Parameters& params);
    static Array lattice(int count, const Matrix3& cell);

    RadialValue operator()(Real r2) const {
        constexpr Real a          = 1.48735474e2;
        constexpr Real b          = 2.3520917;
        constexpr Real c12        = 3.749754e4;
        constexpr Real c10        = 5.160348e3;
        constexpr Real c8         = 8.3724779;
        constexpr Real c6         = 6.8028878;
        const Real     x          = std::sqrt(r2 * scale * scale);
        const Real     inv        = 1 / x;
        const Real     u          = inv * inv;
        const Real     u3         = u * u * u;
        const Real     repulsion  = a * std::exp(-b * x);
        const Real     polynomial = ((c12 * u - c10) * u - c8) * u - c6;
        const Real     slope      = ((-12 * c12 * u + 10 * c10) * u + 8 * c8) * u + 6 * c6;
        // (dU/dr)/r = scale^2 (dU/dx)/x, including the radial projection.
        const Real gradient = -b * repulsion * inv + u3 * u * slope;
        return {repulsion + u3 * polynomial, gradient * scale * scale};
    }

   private:
    static constexpr Real fit_bohr = 5.29177e-11;  ///< m
    static constexpr Real scale    = units::au_2_m / fit_bohr;
};

}  // namespace pair

using LiquidNeModel = pair::PairModel<pair::LiquidNe>;

}  // namespace psiqmd::pimd
