#include "solver/barostat/CellUpdate.h"

#include <algorithm>
#include <cmath>

namespace psiqmd::pimd {

namespace {
/// For du/dt = a u + b with constant a and b over a substep of duration dt,
/// u(dt) = exp(z) u(0) + dt phi1(z) b, where z = a dt is dimensionless.
/// With x = z/2, phi1(z) = (exp(z) - 1)/z = exp(x) sinh(x)/x.
Real phi1(Real z) {
    if (std::abs(z) <= 1e-2) {
        // Horner evaluation through z^6/7! gives phi1(0) = 1 exactly and avoids
        // rounding the quotient near zero. The absolute Taylor remainder is below 2.5e-19.
        Real value = 1.0 / 5040;
        value      = 1.0 / 720 + z * value;
        value      = 1.0 / 120 + z * value;
        value      = 1.0 / 24 + z * value;
        value      = 1.0 / 6 + z * value;
        value      = 0.5 + z * value;
        return 1 + z * value;
    }
    return std::expm1(z) / z;
}

void isotropic_scale(View values, Real z) {
    const Real factor = std::exp(z);
    for (Real& x : values) { x *= factor; }
}

void isotropic_drift(View position, ConstView momentum, ConstView mass, Real z, Real dt) {
    // A uses z = eta dt and b = p/m, with eta = p_epsilon/W fixed during this drift.
    const Real scale           = std::exp(z);
    const Real travel          = dt * phi1(z);
    Real* __restrict__ r       = position.data();
    const Real* __restrict__ p = momentum.data();
    for (std::size_t i = 0; i < mass.size(); ++i) { r[i] = scale * r[i] + travel * p[i] / mass[i]; }
}

void isotropic_kick(View momentum, ConstView gradient, Real z, Real dt) {
    // B for Ek uses z = -(1 + 1/N) eta dt for N atoms and b = -grad U.
    const Real scale           = std::exp(z);
    const Real impulse         = dt * phi1(z);
    Real* __restrict__ p       = momentum.data();
    const Real* __restrict__ g = gradient.data();
    for (std::size_t i = 0; i < momentum.size(); ++i) { p[i] = scale * p[i] - impulse * g[i]; }
}

// Exact maps for diagonal and upper triangular cells at fixed piston momentum.
matrix3::Evolution position_evolution(ConstView snapshot, Real dt_over_mass) {
    auto z = matrix3::from_view(snapshot);
    for (Real& x : z) { x *= dt_over_mass; }
    return matrix3::evolution(z);
}

matrix3::Evolution momentum_evolution(ConstView snapshot, Real dt_over_mass, std::size_t ndof) {
    auto       z           = matrix3::from_view(snapshot);
    const Real trace_shift = matrix3::trace(z) / ndof;
    for (int i : {0, 4, 8}) { z[i] += trace_shift; }
    for (Real& x : z) { x *= -dt_over_mass; }
    return matrix3::evolution(z);
}

void flexible_scale(View values, const Matrix3& map) {
    for (std::size_t i = 0; i < values.size(); i += 3) {
        const auto result = matrix3::transform(map, vector3::load(values.data() + i));
        std::copy(result.begin(), result.end(), values.data() + i);
    }
}

void flexible_drift(View position, ConstView momentum, ConstView mass, const matrix3::Evolution& map, Real dt) {
    Real* __restrict__ r       = position.data();
    const Real* __restrict__ p = momentum.data();
    for (std::size_t i = 0; i < mass.size(); i += 3) {
        const auto scaled = matrix3::transform(map.exponential, vector3::load(r + i));
        const auto travel = matrix3::transform(map.phi1, vector3::load(p + i));
        const Real factor = dt / mass[i];
        for (int j = 0; j < 3; ++j) { r[i + j] = scaled[j] + factor * travel[j]; }
    }
}

void flexible_kick(View momentum, ConstView gradient, const matrix3::Evolution& map, Real dt) {
    Real* __restrict__ p       = momentum.data();
    const Real* __restrict__ g = gradient.data();
    for (std::size_t i = 0; i < momentum.size(); i += 3) {
        const auto scaled  = matrix3::transform(map.exponential, vector3::load(p + i));
        const auto impulse = matrix3::transform(map.phi1, vector3::load(g + i));
        for (int j = 0; j < 3; ++j) { p[i + j] = scaled[j] - dt * impulse[j]; }
    }
}

}  // namespace

void wrap_positions(ConstView cell, View position) {
    const auto h          = matrix3::from_view(cell);
    const auto reciprocal = matrix3::inverse(h);
    for (std::size_t i = 0; i < position.size(); i += 3) {
        auto fractional = matrix3::transform(reciprocal, vector3::load(position.data() + i));
        for (Real& x : fractional) { x -= std::round(x); }
        const auto wrapped = matrix3::transform(h, fractional);
        std::copy(wrapped.begin(), wrapped.end(), position.data() + i);
    }
}

Real CellUpdate::position_exponent(Real dt) const { return dt * state_.propagation_piston[0] / params_.mass; }

Real CellUpdate::momentum_exponent() const { return -(1 + 3. / coupled_) * position_exponent(half_dt_); }

const matrix3::Evolution& CellUpdate::position_map(Real duration) {
    if (!position_map_ || map_duration_ != duration) {
        position_map_ = position_evolution(state_.propagation_piston, duration / params_.mass);
        map_duration_ = duration;
    }
    return *position_map_;
}

matrix3::Evolution CellUpdate::momentum_map() const {
    return momentum_evolution(state_.propagation_piston, half_dt_ / params_.mass, coupled_);
}

void CellUpdate::kick(View momentum, ConstView gradient) const {
    if (params_.pin_type == PressureDrive::kT) {
        for (std::size_t i = 0; i < coupled_; ++i) { momentum[i] -= gradient[i] * half_dt_; }
    } else if (params_.mode == CellMode::Isotropic) {
        isotropic_kick(momentum, gradient, momentum_exponent(), half_dt_);
    } else {
        flexible_kick(momentum, gradient, momentum_map(), half_dt_);
    }
}

void CellUpdate::drift(View position, ConstView momentum, ConstView mass, Real duration) {
    if (params_.mode == CellMode::Isotropic) {
        isotropic_drift(position, momentum, mass, position_exponent(duration), duration);
    } else {
        flexible_drift(position, momentum, mass, position_map(duration), duration);
    }
}

void CellUpdate::advance_cell(View cell) {
    if (params_.mode == CellMode::Isotropic) {
        isotropic_scale(cell, position_exponent(half_dt_));
    } else {
        const auto changed = matrix3::multiply(position_map(half_dt_).exponential, matrix3::from_view(cell));
        std::copy(changed.begin(), changed.end(), cell.begin());
    }
    state_.volume = validated_volume(params_.mode, cell);
}

void CellUpdate::scale_momentum(View momentum) const {
    if (params_.pin_type == PressureDrive::kT) { return; }
    if (params_.mode == CellMode::Isotropic) {
        isotropic_scale(momentum, momentum_exponent());
    } else {
        flexible_scale(momentum, momentum_map().exponential);
    }
}

void CellUpdate::scale_position(View position) {
    if (params_.mode == CellMode::Isotropic) {
        isotropic_scale(position, position_exponent(half_dt_));
    } else {
        flexible_scale(position, position_map(half_dt_).exponential);
    }
}
}  // namespace psiqmd::pimd
