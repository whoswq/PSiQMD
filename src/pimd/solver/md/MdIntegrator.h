// Cartesian velocity Verlet and Langevin BAOAB in atomic units.
#pragma once

#include <functional>

#include "solver/md/MdSolver.h"

namespace psiqmd::pimd {

// Check storage once after initialization or replacement. During propagation only values change.
void validate_md_state(std::size_t ndof, const MdState& state);
void validate_md_values(const MdState& state);

// One complete step from a validated endpoint. After the two half drifts, refresh must
// overwrite U and its positive gradient at the new position in place. Discard failed updates.
void integrate_md_step(const MdParameters& params, MdTrajectory& trajectory, const std::function<void()>& refresh);

// Sum p_i^2/(2m_i) over all unconstrained coordinates.
Real kinetic_energy(const MdParameters& params, const MdState& state);

}  // namespace psiqmd::pimd
