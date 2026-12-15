// Internal pressure and piston impulse from the coordinates coupled to the cell.
#pragma once

#include "solver/barostat/Barostat.h"

namespace psiqmd::pimd {

/// Compute P from the current momenta, volume and latest affine derivative D and cutoff impulse.
/// Pass masses and momenta of only the coupled modes. path_virial is the extra
/// derivative (hartree) from springs or partial coordinate scaling. The MTK
/// kinetic correction uses the coupled flux alone.
/// The solver validates the piston storage and checks the resulting NPT state.
/// At dt = 0 initialize pressure and the propagation snapshot without a piston impulse.
void update_piston(const BarostatParameters& params, ConstView mass, ConstView momentum, NptState& state, Real dt,
                   const Matrix3& path_virial = {});

}  // namespace psiqmd::pimd
