#include "core/math/Matrix3.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>

#include "core/types/NumericalFailure.h"

namespace psiqmd::pimd::matrix3 {

namespace {
constexpr Matrix3 identity{1, 0, 0, 0, 1, 0, 0, 0, 1};

void require_finite(const Matrix3& a) {
    for (Real x : a) {
        if (!std::isfinite(x)) { throw InvalidNumericalState("nonfinite 3 by 3 matrix"); }
    }
}
}  // namespace

Matrix3 from_view(ConstView values) {
    if (values.size() != 9) { throw std::invalid_argument("expected a 3 by 3 matrix"); }
    Matrix3 result;
    std::copy_n(values.data(), 9, result.data());
    return result;
}

Real determinant(const Matrix3& a) {
    return a[0] * (a[4] * a[8] - a[5] * a[7]) - a[1] * (a[3] * a[8] - a[5] * a[6]) + a[2] * (a[3] * a[7] - a[4] * a[6]);
}

Matrix3 inverse(const Matrix3& a) {
    const Real det = determinant(a);
    if (!std::isfinite(det)) { throw InvalidNumericalState("singular or nonfinite cell matrix"); }
    if (det == 0) { throw std::invalid_argument("singular or nonfinite cell matrix"); }
    Matrix3 result{a[4] * a[8] - a[5] * a[7], a[2] * a[7] - a[1] * a[8], a[1] * a[5] - a[2] * a[4],
                   a[5] * a[6] - a[3] * a[8], a[0] * a[8] - a[2] * a[6], a[2] * a[3] - a[0] * a[5],
                   a[3] * a[7] - a[4] * a[6], a[1] * a[6] - a[0] * a[7], a[0] * a[4] - a[1] * a[3]};
    for (auto& x : result) { x /= det; }
    require_finite(result);
    return result;
}

Matrix3 transpose(const Matrix3& a) { return {a[0], a[3], a[6], a[1], a[4], a[7], a[2], a[5], a[8]}; }

Matrix3 multiply(const Matrix3& a, const Matrix3& b) {
    Matrix3 result;
    for (int i = 0; i < 9; i += 3) {
        for (int j = 0; j < 3; ++j) { result[i + j] = a[i] * b[j] + a[i + 1] * b[3 + j] + a[i + 2] * b[6 + j]; }
    }
    return result;
}

Evolution evolution(const Matrix3& z) {
    require_finite(z);
    Real largest = 0;
    for (Real x : z) { largest = std::max(largest, std::abs(x)); }
    if (largest == 0) { return {identity, identity}; }

    // Bound the infinity norm by 1/4. The order-12 phi1 series then has
    // remainder <= exp(1/4) (1/4)^13 / 14!, even at repeated eigenvalues.
    Matrix3 a        = z;
    int     halvings = 0;
    while (largest > 1. / 12) {
        largest *= .5;
        ++halvings;
    }
    if (halvings) {
        for (Real& x : a) { x = std::ldexp(x, -halvings); }
    }
    Matrix3 phi = identity;
    for (int k = 13; k >= 2; --k) {
        const auto product = multiply(a, phi);
        for (int i = 0; i < 9; ++i) { phi[i] = identity[i] + product[i] / k; }
    }
    Matrix3 exponential = multiply(a, phi);
    for (int i : {0, 4, 8}) { exponential[i] += 1; }

    // Doubling the integration interval gives phi1(2A) = (I + exp(A)) phi1(A) / 2.
    const bool triangular = z[3] == 0 && z[6] == 0 && z[7] == 0;
    for (int j = 0; j < halvings; ++j) {
        // Large shears can make the scaled diagonal exponential round to one.
        // For an upper triangular rate its diagonal is known at every doubling.
        if (triangular) {
            for (int i : {0, 4, 8}) { exponential[i] = std::exp(std::ldexp(z[i], j - halvings)); }
        }
        const auto shifted = multiply(exponential, phi);
        for (int i = 0; i < 9; ++i) { phi[i] = .5 * (phi[i] + shifted[i]); }
        exponential = multiply(exponential, exponential);
    }
    require_finite(exponential);
    require_finite(phi);
    return {exponential, phi};
}

}  // namespace psiqmd::pimd::matrix3
