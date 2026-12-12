// Trajectory-group service for complete, independently scheduled leader updates.
#pragma once

#include "core/evaluation/local.h"
#include "core/parallel/runtime.h"

namespace psiqmd::pimd {

// Leader-only borrowed call. Valid only during the active trajectory. All B beads
// share a cell. The caller must discard results on an exception.
using EvaluateBeads = std::function<void(ConstView position, ConstView cell, ResultsView results)>;
using RunLeader     = std::function<void(int trajectory, const EvaluateBeads& evaluate)>;

// Collective on WORLD. Every rank supplies its local potential and a matching layout
// within the group. Workers serve repeated requests until released by their leader.
// A failed batch returns false on all ranks and suppresses subsequent batches.
bool run_trajectories(const TrajectoryGroups& groups, int beads, const EvaluationLayout& layout,
                      const Potential& potential, const RunLeader& run_leader);

}  // namespace psiqmd::pimd
