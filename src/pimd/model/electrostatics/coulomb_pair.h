// Real-space Coulomb pair energies and radial gradients shared by the force fields.
#pragma once

#include <cmath>

#include "core/math/constants.h"
#include "core/types/scalar.h"

namespace psiqmd::pimd::electrostatics {

// Each mode multiplies qq/r by erfc(alpha*r), 1 or -erf(alpha*r), respectively.
// The last term cancels the reciprocal contribution of an excluded pair.

enum class Coulomb { Screened, Full, ExcludedCorrection };

// Multiply gradient_over_r by (r_i - r_j) to obtain the energy gradient at site i.
template <class Real>
struct PairValue {
    Real energy;           // Hartree
    Real gradient_over_r;  // (dU/dr)/r in Hartree/bohr^2
};

// Use the caller's samples of erfc(alpha*r) and its derivative with respect
// to r, which may come from a Hermite interpolant.
template <class Real>
inline PairValue<Real> screened_samples(Real invr, Real qq, Real erfc_value, Real derivative) {
    const Real inv2 = invr * invr;
    return {qq * erfc_value * invr, -qq * inv2 * (erfc_value * invr - derivative)};
}

// r is in bohr, alpha in bohr^-1 and qq includes the Coulomb prefactor.
// Only the exclusion correction has a finite r = 0 limit for nonzero qq.
inline PairValue<Real> coulomb_pair(Real r, Real qq, Real alpha, Coulomb mode) {
    if (qq == 0) { return {0, 0}; }

    if (mode == Coulomb::ExcludedCorrection) {
        const Real z = alpha * r;
        if (std::abs(z) < 1e-3) {
            // Expand erf(z)/z and its radial gradient to avoid cancellation near zero.
            const Real z2        = z * z;
            const Real prefactor = -2 * qq * alpha / std::sqrt(psiqmd::pimd::units::pi);
            const Real energy = prefactor * (1 - z2 / 3 + z2 * z2 / 10 - z2 * z2 * z2 / 42 + z2 * z2 * z2 * z2 / 216);
            const Real gradient_over_r =
                prefactor * alpha * alpha * (-2.0 / 3 + 2 * z2 / 5 - z2 * z2 / 7 + z2 * z2 * z2 / 27);
            return {energy, gradient_over_r};
        }

        const Real invr           = 1 / r;
        const Real inv2           = invr * invr;
        const Real erf_value      = std::erf(z);
        const Real erf_derivative = 2 * alpha / std::sqrt(psiqmd::pimd::units::pi) * std::exp(-z * z);
        return {-qq * erf_value * invr, -qq * (erf_derivative * inv2 - erf_value * inv2 * invr)};
    }

    const Real invr = 1 / r;
    const Real inv2 = invr * invr;
    if (mode == Coulomb::Full || alpha == 0) { return {qq * invr, -qq * inv2 * invr}; }

    const Real erfc_value     = std::erfc(alpha * r);
    const Real erf_derivative = 2 * alpha / std::sqrt(psiqmd::pimd::units::pi) * std::exp(-alpha * alpha * r * r);
    return {qq * erfc_value * invr, -qq * (erfc_value * inv2 * invr + erf_derivative * inv2)};
}

// Accumulate into the caller's pair energy and radial gradient coefficient.
inline void coulomb_term(Real r, Real qq, Real alpha, Coulomb mode, Real& energy, Real& gradient_over_r) {
    const auto pair = coulomb_pair(r, qq, alpha, mode);
    energy += pair.energy;
    gradient_over_r += pair.gradient_over_r;
}

}  // namespace psiqmd::pimd::electrostatics
