#pragma once

/**
 * @file vec3.h
 * @brief Minimal 3-vector helpers (au) shared by the bonded and nonbonded
 *        general-force-field kernels.
 */

#include <cmath>

#include "core/types/scalar.h"

namespace psiqmd::pimd::generalff {

inline Real dot3(const Real a[3], const Real b[3]) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }
inline void cross3(const Real a[3], const Real b[3], Real o[3]) {
    o[0] = a[1] * b[2] - a[2] * b[1];
    o[1] = a[2] * b[0] - a[0] * b[2];
    o[2] = a[0] * b[1] - a[1] * b[0];
}
inline Real norm3(const Real a[3]) { return std::sqrt(dot3(a, a)); }

}  // namespace psiqmd::pimd::generalff
