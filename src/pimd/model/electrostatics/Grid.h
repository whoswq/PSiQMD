#pragma once

/**
 * @file Grid.h
 * @brief Choose a compressed PME grid for an initial lattice edge in bohr.
 */

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

#include "core/math/constants.h"

namespace psiqmd::pimd::electrostatics {

// Match the original mesh convention. Fix the mesh at setup so a probe
// with a different cell cannot change the resolution of subsequent calls.
inline int grid_size(int requested, Real edge, int kmax, int order) {
    const int minimum = std::max(2 * kmax + 1, order);
    // helPME switches to a full FFT if any mesh dimension equals the number
    // of retained modes. Keep the compressed reciprocal range on all axes.
    if (requested > 0) { return std::max({requested, 2 * kmax + 2, order}); }
    const Real length = std::ceil(edge * units::au_2_ang);
    if (length >= std::numeric_limits<int>::max()) { throw std::invalid_argument("PME grid length overflow"); }
    for (int n = std::max(minimum + order, static_cast<int>(length)); n < std::numeric_limits<int>::max(); ++n) {
        int m = n;
        for (int factor : {2, 3, 5, 7}) {
            while (m % factor == 0) { m /= factor; }
        }
        if (m == 1) { return n; }
    }
    throw std::invalid_argument("PME grid length overflow");
}

}  // namespace psiqmd::pimd::electrostatics
