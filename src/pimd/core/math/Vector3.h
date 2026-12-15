#pragma once

/**
 * @file Vector3.h
 * @brief Three-component vectors in xyz order for geometry and propagation kernels.
 */

#include <array>
#include <cmath>

#include "core/types/scalar.h"

namespace psiqmd::pimd {

using Vector3 = std::array<Real, 3>;

namespace vector3 {

/// Copy three consecutive components from a buffer validated by the caller.
constexpr Vector3 load(const Real* x) { return {x[0], x[1], x[2]}; }

constexpr Real dot(const Vector3& a, const Vector3& b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }

constexpr Vector3 cross(const Vector3& a, const Vector3& b) {
    return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]};
}

constexpr Real squared_norm(const Vector3& x) { return dot(x, x); }

inline Real norm(const Vector3& x) { return std::sqrt(squared_norm(x)); }

}  // namespace vector3

}  // namespace psiqmd::pimd
