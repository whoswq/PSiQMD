#include "solver/barostat/Flexible.h"

#include <algorithm>

namespace psiqmd::pimd {

MatrixEvolution position_evolution(ConstView snapshot, Real dt_over_mass) {
    auto z = matrix3(snapshot);
    for (Real& x : z) { x *= dt_over_mass; }
    return matrix_evolution(z);
}

MatrixEvolution momentum_evolution(ConstView snapshot, Real dt_over_mass, std::size_t ndof) {
    auto       z           = matrix3(snapshot);
    const Real trace_shift = trace(z) / ndof;
    for (int i : {0, 4, 8}) { z[i] += trace_shift; }
    for (Real& x : z) { x *= -dt_over_mass; }
    return matrix_evolution(z);
}

void flexible_scale(View values, const Matrix3& map) {
    for (std::size_t i = 0; i < values.size(); i += 3) {
        const auto result = transform(map, load_vector3(values.data() + i));
        std::copy(result.begin(), result.end(), values.data() + i);
    }
}

void flexible_drift(ParticleState& particles, ConstView mass, const MatrixEvolution& map, Real dt) {
    Real* __restrict__ r       = particles.position.data();
    const Real* __restrict__ p = particles.momentum.data();
    for (std::size_t i = 0; i < mass.size(); i += 3) {
        const auto scaled = transform(map.exponential, load_vector3(r + i));
        const auto travel = transform(map.phi1, load_vector3(p + i));
        const Real factor = dt / mass[i];
        for (int j = 0; j < 3; ++j) { r[i + j] = scaled[j] + factor * travel[j]; }
    }
}

void flexible_kick(View momentum, ConstView gradient, const MatrixEvolution& map, Real dt) {
    Real* __restrict__ p       = momentum.data();
    const Real* __restrict__ g = gradient.data();
    for (std::size_t i = 0; i < momentum.size(); i += 3) {
        const auto scaled  = transform(map.exponential, load_vector3(p + i));
        const auto impulse = transform(map.phi1, load_vector3(g + i));
        for (int j = 0; j < 3; ++j) { p[i + j] = scaled[j] - dt * impulse[j]; }
    }
}

}  // namespace psiqmd::pimd
