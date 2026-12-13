// Complete MD restart state, including the last observations committed to the trajectory.
#pragma once

#include <filesystem>

#include "solver/md/dynamics.h"
#include "solver/md/input.h"

namespace psiqmd::pimd::md_io {

using MdTrajectory = Trajectory<MdState>;
// Store actual boundary observations to distinguish histories with identical settings
// but different initial conditions, including checkpoints between output events.
struct HistoryEnd {
    Array energies;  // [estimators] last energy sample in requested order, or empty
    Array frame;     // [K,D] selected fields in canonical order of last valid frame, or empty
};

struct MdCheckpoint : Checkpoint<MdDefinition, MdState> {
    HistoryEnd history;
};

MdCheckpoint read_checkpoint(const std::filesystem::path& path);

}  // namespace psiqmd::pimd::md_io
