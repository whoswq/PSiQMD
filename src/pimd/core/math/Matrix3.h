#pragma once

/**
 * @file Matrix3.h
 * @brief Row-major 3 by 3 matrices for cell geometry and constant-rate propagation.
 */

#include <array>

#include "core/math/Vector3.h"
#include "core/types/array.h"
#include "core/types/scalar.h"

namespace psiqmd::pimd {

using Matrix3 = std::array<Real, 9>;  ///< Entry (i,j) is stored at 3*i + j.

namespace matrix3 {

/// Copy exactly nine row-major entries into independent storage.
Matrix3 from_view(ConstView values);
Real    determinant(const Matrix3& a);
Matrix3 inverse(const Matrix3& a);
Matrix3 transpose(const Matrix3& a);
Matrix3 multiply(const Matrix3& a, const Matrix3& b);

constexpr Real trace(const Matrix3& a) { return a[0] + a[4] + a[8]; }

/// Multiply A by the column vector x.
constexpr Vector3 transform(const Matrix3& a, const Vector3& x) {
    return {vector3::dot(vector3::load(a.data()), x), vector3::dot(vector3::load(a.data() + 3), x),
            vector3::dot(vector3::load(a.data() + 6), x)};
}

/// For Z = dt A, the flow of x' = A x + b is exp(Z) x + dt phi1(Z) b.
struct Evolution {
    Matrix3 exponential;  ///< [3,3] exp(Z)
    Matrix3 phi1;         ///< [3,3] integral of exp(s Z) for s in [0,1]
};

/// Evaluate both matrix functions, including for singular and defective generators.
Evolution evolution(const Matrix3& z);

}  // namespace matrix3

}  // namespace psiqmd::pimd
