// Per-trajectory MD output and recovery on the group leader. All scientific quantities are atomic units.
#pragma once

#include <filesystem>
#include <memory>

#include "core/io/restart.h"
#include "solver/md/dynamics.h"

namespace psiqmd::pimd {

using MdTrajectory = Trajectory<MdState>;
// Store actual boundary observations to distinguish histories with identical settings
// but different initial conditions, including checkpoints between output events.
struct HistoryEnd {
    Array energies;  // [estimators] last energy sample in requested order, or empty
    Array frame;     // [3,D] position, momentum, gradient of last valid frame, or empty
};

struct MdCheckpoint : Checkpoint<MdState> {
    HistoryEnd history;
};

std::filesystem::path trajectory_path(const std::filesystem::path& directory, std::uint64_t id);
std::filesystem::path checkpoint_path(const std::filesystem::path& directory, std::uint64_t id);

// Exclusively creates a new trajectory file. An optional checkpoint supplies a verified
// prefix from its sibling trajectory file. Borrow the definition for the writer's lifetime.
class TrajectoryWriter {
   public:
    TrajectoryWriter(const std::filesystem::path& directory, const RunDefinition& definition, std::uint64_t id);
    ~TrajectoryWriter();
    void         record(Step step, const MdState& state, Real kinetic);
    MdTrajectory restore(const std::filesystem::path& checkpoint);
    void         checkpoint(const MdTrajectory& trajectory);
    void         close();

   private:
    struct Impl;
    std::unique_ptr<Impl> impl_;
};

// A directory selects the same global ID. A single file may seed a new trajectory ID on import.
InitialConfiguration read_initial(const RestartInput& selection, const RunDefinition& definition, std::uint64_t id);
MdCheckpoint         read_checkpoint(const std::filesystem::path& path);
void                 write_checkpoint(const std::filesystem::path& path, const RunDefinition& definition,
                                      const MdTrajectory& trajectory, const HistoryEnd& history);

}  // namespace psiqmd::pimd
