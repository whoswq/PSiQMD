// Batch execution is collective on WORLD. Only leaders enter the time loop.
#pragma once

#include "core/control/AbstractSolver.h"
#include "core/evaluation/GroupEvaluator.h"

namespace psiqmd::pimd {

// Schedule independent global trajectory IDs and synchronize the outcome of each batch.
class TrajectoryExecutor {
   public:
    // Every rank returns false on a failed batch. The solver and evaluator must then be discarded.
    static bool execute(const TrajectoryGroups& groups, int beads, GroupEvaluator& evaluator, AbstractSolver& solver);
};

}  // namespace psiqmd::pimd
