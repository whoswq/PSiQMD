// Rank-local calculation prepared before splitting WORLD and invoked once after setup.
#pragma once

#include <functional>
#include <map>
#include <string>

#include "core/io/input.h"

namespace psiqmd::pimd {

class TrajectoryGroups;
struct PreparedCalculation {
    std::function<bool(const TrajectoryGroups&)> run;
    std::string                                  completion_message;
};
using PrepareCalculation = PreparedCalculation (*)(const std::string& snapshot, const std::string& directory);

// Factories consume the parsed input at setup and return an owning calculation.
using SolverFactory  = PreparedCalculation (*)(const input::Json& root, const LayoutCounts& layout,
                                               const std::string& directory);
using SolverRegistry = std::map<std::string, SolverFactory>;

}  // namespace psiqmd::pimd
