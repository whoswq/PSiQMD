// Trajectory-group service for complete, independently scheduled leader updates.
#pragma once

#include "core/evaluation/local.h"
#include "core/parallel/runtime.h"

namespace psiqmd::pimd {

class EvaluationService;

// Leader-only borrowed call. Valid only during the active trajectory. All B beads
// share a cell. The caller must discard results on an exception.
class EvaluateBeads {
   public:
    // New spans on each call require fresh storage validation.
    void operator()(ConstView position, ConstView cell, ResultsView results) const;

    // Borrow fixed storage until the last call within this trajectory. Rebind after any
    // resize, swap or replacement. Input values and model results are checked on every call.
    std::function<void()> bind(ConstView position, ConstView cell, ResultsView results) const;

   private:
    friend class EvaluationService;
    explicit EvaluateBeads(EvaluationService& service) : service_(service) {}
    EvaluationService& service_;
};

using RunLeader = std::function<void(int trajectory, const EvaluateBeads& evaluate)>;

// Collective on WORLD. Every rank supplies its local potential and a matching layout
// within the group. Workers serve repeated requests until released by their leader.
// A failed batch returns false on all ranks and suppresses subsequent batches.
bool run_trajectories(const TrajectoryGroups& groups, int beads, const EvaluationLayout& layout,
                      const Potential& potential, const RunLeader& run_leader);

}  // namespace psiqmd::pimd
