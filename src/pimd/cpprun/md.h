// Rank-local MD assembly. Only group leaders open files and own mutable trajectories.
#pragma once

#include <filesystem>

#include "core/evaluation/group.h"
#include "core/io/input.h"
#include "solver/md/dynamics.h"

namespace psiqmd::pimd {

class MdCalculation {
   public:
    MdCalculation(RunInput input, std::filesystem::path directory);
    // All WORLD ranks call after root has prepared a new directory.
    bool run(const TrajectoryGroups& groups) const;

   private:
    void propagate(std::uint64_t id, const EvaluateBeads& evaluate) const;

    RunInput              input_;
    std::filesystem::path directory_;
    MdParameters          params_;
    Potential             potential_;
    EvaluationLayout      layout_;
    MdAdvance             advance_;
};

}  // namespace psiqmd::pimd
