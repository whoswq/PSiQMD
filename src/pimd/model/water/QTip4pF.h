#pragma once

/**
 * @file QTip4pF.h
 * @brief Fourth-order Morse expansion for q-TIP4P/F.
 */

#include "WaterGeometry.h"

namespace psiqmd::pimd::water {
inline Bond quartic_stretch(const Parameters& p, Real r) {
    const Real x = p.range * (r - p.r0);
    return {p.depth * x * x * (1 - x + 7 * x * x / 12), p.depth * p.range * x * (2 - 3 * x + 7 * x * x / 3)};
}
}  // namespace psiqmd::pimd::water
