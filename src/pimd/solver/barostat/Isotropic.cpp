#include "solver/barostat/Isotropic.h"

#include <cmath>

namespace psiqmd::pimd {

namespace {
Real phi1(Real z) { return z == 0 ? 1 : std::expm1(z) / z; }
}  // namespace

void isotropic_scale(View values, Real z) {
    const Real factor = std::exp(z);
    for (Real& x : values) { x *= factor; }
}

void isotropic_drift(ParticleState& particles, ConstView mass, Real z, Real dt) {
    const Real scale           = std::exp(z);
    const Real travel          = dt * phi1(z);
    Real* __restrict__ r       = particles.position.data();
    const Real* __restrict__ p = particles.momentum.data();
    for (std::size_t i = 0; i < mass.size(); ++i) { r[i] = scale * r[i] + travel * p[i] / mass[i]; }
}

void isotropic_kick(View momentum, ConstView gradient, Real z, Real dt) {
    const Real scale           = std::exp(z);
    const Real impulse         = dt * phi1(z);
    Real* __restrict__ p       = momentum.data();
    const Real* __restrict__ g = gradient.data();
    for (std::size_t i = 0; i < momentum.size(); ++i) { p[i] = scale * p[i] - impulse * g[i]; }
}

}  // namespace psiqmd::pimd
