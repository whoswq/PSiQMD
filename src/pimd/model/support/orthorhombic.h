// Minimum images and bin coordinates for a positive orthorhombic box.
#pragma once
#include <cmath>

#include "core/types/scalar.h"

namespace psiqmd::pimd::forcefield::geometry {
// Minimum image with ties to the even multiple, including displacements beyond one cell.
inline Real wrap_orthorhombic_delta(Real delta, Real length) {
    const Real half_length = 0.5 * length;
    if (delta <= half_length && delta >= -half_length) { return delta; }
    if (delta > half_length && delta < length + half_length) { return delta - length; }
    if (delta < -half_length && delta > -length - half_length) { return delta + length; }
    return std::remainder(delta, length);
}

// Cell binning and minimum-image displacements share the remainder convention.
inline Real wrap_orthorhombic_coordinate(Real coordinate, Real length) {
    if (coordinate >= 0.0 && coordinate < length) { return coordinate; }
    Real wrapped = std::remainder(coordinate, length);
    if (wrapped < 0.0) { wrapped += length; }
    // Adding length to a tiny negative remainder may round to the upper edge.
    if (wrapped >= length) { wrapped = 0.0; }
    return wrapped;
}
}  // namespace psiqmd::pimd::forcefield::geometry
