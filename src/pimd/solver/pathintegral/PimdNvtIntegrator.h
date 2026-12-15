#pragma once

/**
 * @file PimdNvtIntegrator.h
 * @brief Complete Langevin steps on a closed, fixed-cell path.
 */

#include <string>

#include "core/evaluation/Evaluation.h"
#include "solver/pathintegral/PimdSolverState.h"

namespace psiqmd::pimd::pathintegral {

/// Fixed-cell path operations. The A splits apply the physical and spring
/// impulses separately to preserve the original floating-point order.
struct NvtOperations {
    static constexpr bool has_springs = true;
    const PimdParameters& params;      ///< Borrowed step settings and prepared baths
    PimdTrajectory&       trajectory;  ///< Live particle state and random stream
    Evaluation&           primary;     ///< Bound to the physical bead coordinates
    Evaluation&           probes;      ///< Separate force probes for the action

    Real dt() const;
    Real half_dt() const;

    void fixed_kick();
    void kick();
    void drift(Real duration);
    void cayley_half();
    void particle_bath();
    void force();
};

/// Resolve the fixed-cell sequence and bath duration once per run.
const NvtSplit& select_nvt_split(const std::string& name);

/// Fixed-cell substeps shared with the NPT sequences. Apply the square root
/// of the full-step free-path Cayley map to the propagation coordinates.
void cayley_half(const PimdParameters& params, PimdState& state);

/// Apply scheduled baths in row order using the trajectory random stream.
void particle_bath(const PimdParameters& params, PimdTrajectory& trajectory);

/// Advance one complete step and refresh the force after the last position update.
void integrate_nvt(const PimdParameters& params, PimdTrajectory& trajectory, Evaluation& primary, Evaluation& probes);
}  // namespace psiqmd::pimd::pathintegral
