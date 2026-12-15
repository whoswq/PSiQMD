#pragma once

/**
 * @file Estimator.h
 * @brief Closed-path observables in the field order shared by input and publication.
 */

#include <array>

#include "core/evaluation/Evaluation.h"
#include "solver/pathintegral/PimdSolverState.h"

namespace psiqmd::pimd::pathintegral {

/// The first four entries are energies in hartree. The rest hold PPI or action contractions.
using Sample          = std::array<Real, 8>;
using EstimatorFields = std::array<const char*, 8>;

inline constexpr std::array<const char*, 4> energies = {"potential_energy", "kinetic_energy_primitive",
                                                        "kinetic_energy_centroid_virial", "kinetic_energy_raw"};

/// Return the four selectable energy names and any mandatory contractions.
/// Unused slots are null. All names have static lifetime.
EstimatorFields estimator_fields(const PimdParameters& params);

/// Read the retained propagation stage and use the current cell for measurement probes.
/// Only state.work is mutable scratch. A failed probe leaves the propagation stage intact.
Sample estimate(const PimdParameters& params, PimdState& state, Evaluation& measurements);

}  // namespace psiqmd::pimd::pathintegral
