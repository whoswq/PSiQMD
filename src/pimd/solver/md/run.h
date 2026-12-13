// Rank-local MD assembly. Only group leaders open files and own mutable trajectories.
#pragma once

#include <filesystem>

#include "core/control/calculation.h"
#include "core/evaluation/group.h"
#include "solver/md/dynamics.h"
#include "solver/md/input.h"

namespace psiqmd::pimd {

class MdCalculation {
   public:
    MdCalculation(MdInput input, std::filesystem::path directory);
    // All WORLD ranks call after root has prepared a new directory.
    bool run(const TrajectoryGroups& groups) const;

   private:
    void propagate(std::uint64_t id, const EvaluateBeads& evaluate) const;

    MdInput               input_;
    std::filesystem::path directory_;
    MdParameters          params_;
    Potential             potential_;
    EvaluationLayout      layout_;
    MdAdvance             advance_;
};
PreparedCalculation prepare_md(const input::Json& root, const LayoutCounts& layout, const std::string& directory);

}  // namespace psiqmd::pimd
