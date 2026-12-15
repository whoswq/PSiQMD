// Internal pressure and piston impulse from a single Cartesian configuration.
#pragma once

#include "solver/barostat/Barostat.h"

namespace psiqmd::pimd {

/// Compute P from the current momenta, volume and latest affine derivative D and cutoff impulse.
/// The solver validates the piston storage and checks the resulting NPT state.
/// At dt = 0 initialize pressure and the propagation snapshot without a piston impulse.
void update_piston(const BarostatParameters& params, ConstView mass, ConstView momentum, NptState& state, Real dt);

}  // namespace psiqmd::pimd
