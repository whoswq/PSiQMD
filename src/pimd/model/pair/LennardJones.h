#pragma once

/**
 * @file LennardJones.h
 * @brief Common 12-6 pair and homogeneous tail for LJ particles and oxygen sites in atomic units.
 */

#include "core/math/constants.h"

namespace psiqmd::pimd::pair {

/// Multiply gradient_over_r by the minimum-image displacement to obtain the positive gradient.
struct RadialValue {
    Real energy;           ///< Pair energy, hartree
    Real gradient_over_r;  ///< Radial derivative divided by distance, hartree/bohr^2
};

/// Unswitched pair. The caller checks overlap and applies the physical cutoff.
inline RadialValue lj(Real r2, Real epsilon, Real sigma2) {
    const Real x  = sigma2 / r2;
    const Real x6 = x * x * x;
    return {4 * epsilon * x6 * (x6 - 1), 24 * epsilon * x6 * (1 - 2 * x6) / r2};
}

/// Fixed physical cutoff and site count. Both coefficients are in hartree bohr^3.
struct Tail {
    Real energy;    ///< Volume times homogeneous tail energy
    Real pressure;  ///< V (U6 + 3 U12) for the extra mechanical pressure at a hard cutoff
};

/// Integrate the omitted pair potential with unit radial distribution and density squared.
inline Tail hard_tail(Real n, Real epsilon, Real sigma, Real cutoff, bool repulsive = true) {
    const Real x          = sigma / cutoff;
    const Real x3         = x * x * x;
    const Real scale      = 8 * units::pi * n * n * epsilon * sigma * sigma * sigma;
    const Real attraction = -scale * x3 / 3;
    const Real repulsion  = repulsive ? scale * x3 * x3 * x3 / 9 : 0;
    return {attraction + repulsion, attraction + 3 * repulsion};
}

}  // namespace psiqmd::pimd::pair
