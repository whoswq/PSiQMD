#pragma once

/**
 * @file PimdInput.h
 * @brief Parse a closed path and select output fields before trajectories begin.
 */

#include "solver/Initialization.h"
#include "solver/pathintegral/Estimator.h"

namespace psiqmd::pimd::pathintegral {

/// Action and basis readers shared with the version 5 importer.
Action         read_action(const std::string& name);
Representation read_basis(const std::string& name);
/// One input shared by all trajectories on this rank.
struct PimdInput {
    PimdInput(const input::Json& root, const System& system, const AbstractModel& model);
    PimdParameters           parameters;
    Schedule                 schedule;
    Initialization           start;
    Array                    reference_cell;
    input::Json              definition;  ///< Normalized file header, completed by the writer
    EstimatorFields          selected{};  ///< Dataset names by sample index, null if disabled
    std::vector<std::string> frames;      ///< [P,D] fields selected on the frame grid
};
}  // namespace psiqmd::pimd::pathintegral
