// Per-trajectory MD output and recovery on the group leader. All scientific quantities are atomic units.
#pragma once

#include <filesystem>
#include <memory>

#include "solver/md/io/checkpoint.h"

namespace psiqmd::pimd::md_io {

std::filesystem::path trajectory_path(const std::filesystem::path& directory, std::uint64_t id);
std::filesystem::path checkpoint_path(const std::filesystem::path& directory, std::uint64_t id);

// Exclusively creates a new trajectory file. An optional checkpoint supplies a verified
// prefix from its sibling trajectory file. Borrow the definition for the writer's lifetime.
class TrajectoryWriter {
   public:
    TrajectoryWriter(const std::filesystem::path& directory, const MdDefinition& definition, std::uint64_t id);
    ~TrajectoryWriter();
    // Record an endpoint in the fixed layout validated when the trajectory was initialized.
    void         record(Step step, const MdState& state, Real kinetic);
    MdTrajectory restore(const std::filesystem::path& checkpoint);
    void         checkpoint(const MdTrajectory& trajectory);
    void         close();

   private:
    static void write_checkpoint(const std::filesystem::path& path, const MdDefinition& definition,
                                 const std::string& encoded, const MdTrajectory& trajectory, const HistoryEnd& history);
    struct Impl;
    std::unique_ptr<Impl> impl_;
};

// A directory selects the same global ID. A single file may seed a new trajectory ID on import.
InitialConfiguration read_initial(const RestartInput& selection, const MdDefinition& definition, std::uint64_t id);

}  // namespace psiqmd::pimd::md_io
