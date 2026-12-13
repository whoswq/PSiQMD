// Dispatch a validated structured input once on each participating rank.
#pragma once

#include "core/control/calculation.h"

namespace psiqmd::pimd {

PreparedCalculation select_solver(const std::string& snapshot, const std::string& directory,
                                  const SolverRegistry& solvers);
PreparedCalculation prepare_solver(const std::string& snapshot, const std::string& directory);

}  // namespace psiqmd::pimd
