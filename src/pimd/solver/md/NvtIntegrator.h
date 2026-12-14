#pragma once

/**
 * @file NvtIntegrator.h
 * @brief Fixed-cell Cartesian steps for Langevin NVT and bath-free NVE.
 *
 * The caller supplies validated storage and the initial positive gradient.
 * After the final drift, refresh overwrites the potential and gradient in place.
 * Discard the trajectory if an update fails.
 */

#include <functional>
#include <string>

#include "solver/md/MdSolverState.h"

namespace psiqmd::pimd {

/// Resolve a canonical name once. The returned descriptor has static lifetime.
const MdParameters::NvtSplit& select_nvt_split(const std::string& name);

/// Velocity Verlet advances only the physical state and needs no random stream.
void integrate_nve_step(const MdParameters& params, MdState& state, const std::function<void()>& refresh);

/// BAOAB applies one full bath at the midpoint. OBABO draws independent half baths at both ends.
void integrate_nvt_step(const MdParameters& params, MdTrajectory& trajectory, const std::function<void()>& refresh);

}  // namespace psiqmd::pimd
