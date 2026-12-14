// Shape-preserving affine subflows at constant log-length rate eta = p_epsilon/W.
#pragma once

#include "solver/barostat/Barostat.h"

namespace psiqmd::pimd {

// Apply exp(z) in place. z = dt eta for coordinates and cell,
// z = -dt (1 + 1/N) eta for Ek momentum.
void isotropic_scale(View values, Real z);

// Add the exactly integrated constant velocity or physical force during scaling.
void isotropic_drift(ParticleState& particles, ConstView mass, Real z, Real dt);
void isotropic_kick(View momentum, ConstView gradient, Real z, Real dt);

}  // namespace psiqmd::pimd
