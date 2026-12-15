#pragma once

/**
 * @file LennardJonesModel.h
 * @brief Three-dimensional Lennard-Jones fluid with a hard or cubic switching cutoff.
 */

#include <cmath>

#include "PairEvaluation.h"

namespace psiqmd::pimd {
namespace pair {

/// Switched attraction integrated from the onset to infinity, times volume.
Real switched_tail(Real n, Real epsilon, Real sigma, Real start, Real cutoff);

/// For an in-range pair include the switch gradient on the open switching interval.
inline RadialValue switched_lj(Real r2, Real epsilon, Real sigma2, Real start, Real start2, Real width) {
    const auto raw = lj(r2, epsilon, sigma2);
    if (r2 <= start2) { return raw; }
    const Real r  = std::sqrt(r2);
    const Real t  = (r - start) / width;
    const Real a  = 1 - t;
    const Real sw = a * a * (1 + 2 * t);
    return {raw.energy * sw, raw.gradient_over_r * sw - raw.energy * (6 * t * a) / (r * width)};
}

/// Single-component LJ with a hard cutoff or a smooth switching interval.
class LennardJones {
   public:
    static constexpr bool skip_coincident = false;
    static constexpr Real default_mass    = 0;  ///< Require an explicit mass
    LennardJones(const input::Json& section, Parameters& params);
    static Array lattice(int count, const Matrix3& cell);

    RadialValue operator()(Real r2) const { return switched_lj(r2, epsilon_, sigma2_, start_, start2_, width_); }

   private:
    Real epsilon_;  ///< Well depth, hartree
    Real sigma2_;   ///< Squared zero crossing, bohr^2
    Real start_;    ///< Switch onset in bohr, equal to cutoff for hard truncation
    Real start2_;   ///< Squared switch onset, bohr^2
    Real width_;    ///< Switch width in bohr, zero for hard truncation
};

}  // namespace pair

using LennardJonesModel = pair::PairModel<pair::LennardJones>;

}  // namespace psiqmd::pimd
