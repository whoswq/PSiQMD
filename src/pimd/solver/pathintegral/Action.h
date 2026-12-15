#pragma once

/**
 * @file Action.h
 * @brief Closed-path imaginary-time mesh, spring action and propagation gradients in atomic units.
 */

#include "core/evaluation/Evaluation.h"
#include "core/types/array.h"
#include "solver/pathintegral/PimdSolverState.h"

namespace psiqmd::pimd::pathintegral {

/// Validate the mesh and return the interval ending at each bead in units of beta/P.
/// Momentum import uses the source mesh independently of the target action.
Array make_links(const Settings& settings);

/// Write dimensionless potential and squared-gradient weights into disjoint [P] arrays.
void prepare_action(const Settings& settings, View weights, View coefficients);

/// Spring part of the sampling Hamiltonian at q, in hartree.
Real spring_energy(const PimdParameters& params, const PimdState& state);

/// Overwrite state.work.spring with the positive gradient in propagation coordinates.
void spring_gradient(const PimdParameters& params, PimdState& state);

/// Refresh Cartesian beads, energies and positive gradients at the current q.
/// Primary is bound to this state. Probes overwrite only workspace arrays.
/// For NPT, store the affine derivative and force cell at the given stage.
void refresh_force(const PimdParameters& params, PimdState& state, Evaluation& primary, Evaluation& probes, Step stage);

}  // namespace psiqmd::pimd::pathintegral
