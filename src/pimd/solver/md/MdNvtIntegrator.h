#pragma once

/**
 * @file MdNvtIntegrator.h
 * @brief Fixed-cell Cartesian steps for Langevin NVT and bath-free NVE.
 *
 * The caller supplies validated storage and the initial positive gradient.
 * After the final drift, evaluation overwrites the potential and gradient in place.
 * Discard the trajectory if an update fails.
 */

#include <string>

#include "core/evaluation/Evaluation.h"
#include "solver/md/MdSolverState.h"

namespace psiqmd::pimd {

/// Cartesian particle operations on one prepared, fixed-cell trajectory.
struct NvtOperations {
    static constexpr bool has_springs = false;
    const MdParameters&   params;      ///< Borrowed step settings and prepared baths
    MdTrajectory&         trajectory;  ///< Live particle state and random stream
    Evaluation&           evaluation;  ///< Bound to the current particle state

    Real dt() const;
    Real half_dt() const;
    void kick();
    void drift(Real duration);
    void particle_bath();
    void force();
};

/// Resolve a canonical name once. The returned descriptor has static lifetime.
const MdParameters::NvtSplit& select_nvt_split(const std::string& name);

/// Velocity Verlet advances only the physical state and needs no random stream.
void integrate_nve_step(const MdParameters& params, MdState& state, Evaluation& evaluation);

/// BAOAB applies one full bath at the midpoint. OBABO draws independent half baths at both ends.
void integrate_nvt_step(const MdParameters& params, MdTrajectory& trajectory, Evaluation& evaluation);

}  // namespace psiqmd::pimd
