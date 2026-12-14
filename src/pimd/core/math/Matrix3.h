// Row-major 3 by 3 arithmetic for cell geometry and constant-rate propagation.
#pragma once

#include <array>

#include "core/math/Vector3.h"
#include "core/types/array.h"

namespace psiqmd::pimd {

using Matrix3 = std::array<Real, 9>;

// Copy a complete matrix. The result does not retain the caller's storage.
Matrix3 matrix3(ConstView values);
Real    determinant(const Matrix3& a);
Matrix3 inverse(const Matrix3& a);
Matrix3 transpose(const Matrix3& a);
Matrix3 multiply(const Matrix3& a, const Matrix3& b);

constexpr Real trace(const Matrix3& a) { return a[0] + a[4] + a[8]; }

constexpr Vector3 transform(const Matrix3& a, const Vector3& x) {
    return {dot(load_vector3(a.data()), x), dot(load_vector3(a.data() + 3), x), dot(load_vector3(a.data() + 6), x)};
}

// Entire functions of Z = dt A. Together they map x' = A x + b to
// exp(Z) x + dt phi1(Z) b, also for singular and defective matrices.
struct MatrixEvolution {
    Matrix3 exponential;  // [3,3] exp(Z)
    Matrix3 phi1;         // [3,3] integral of exp(s Z) for s in [0,1]
};

MatrixEvolution matrix_evolution(const Matrix3& z);

}  // namespace psiqmd::pimd
