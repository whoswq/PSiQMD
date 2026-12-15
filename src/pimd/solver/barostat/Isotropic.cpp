#include "solver/barostat/Isotropic.h"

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
}  // namespace

void isotropic_scale(View values, Real z) {
    const Real factor = std::exp(z);
    for (Real& x : values) { x *= factor; }
}

void isotropic_drift(ParticleState& particles, ConstView mass, Real z, Real dt) {
    // A uses z = eta dt and b = p/m, with eta = p_epsilon/W fixed during this drift.
    const Real scale           = std::exp(z);
    const Real travel          = dt * phi1(z);
    Real* __restrict__ r       = particles.position.data();
    const Real* __restrict__ p = particles.momentum.data();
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

}  // namespace psiqmd::pimd
