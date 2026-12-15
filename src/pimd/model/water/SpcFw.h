#pragma once

/**
 * @file SpcFw.h
 * @brief Harmonic O-H potential of SPC/Fw and q-SPC/Fw.
 */

#include "WaterGeometry.h"

namespace psiqmd::pimd::water {
inline Bond harmonic_stretch(const Parameters& p, Real r) {
    const Real delta = r - p.r0;
    return {0.5 * p.stretch * delta * delta, p.stretch * delta};
}
}  // namespace psiqmd::pimd::water
