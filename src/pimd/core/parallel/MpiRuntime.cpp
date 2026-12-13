#include "core/parallel/MpiRuntime.h"

#include <limits>
#include <stdexcept>
#include <string>

namespace psiqmd::pimd {

int checked_group_count(int world_size, int ranks_per_trajectory, int ntraj) {
    if (world_size < 1) { throw std::invalid_argument("MPI process count must be positive"); }
    if (ranks_per_trajectory < 1) { throw std::invalid_argument("ranks_per_trajectory must be positive"); }
    if (world_size % ranks_per_trajectory != 0) {
        throw std::invalid_argument("ranks_per_trajectory must divide the MPI process count");
    }
    const int groups = world_size / ranks_per_trajectory;
    if (ntraj < groups) {
        throw std::invalid_argument("ntraj must be at least the trajectory group count (" + std::to_string(groups) +
                                    ")");
    }
    return groups;
}

BeadPartition::BeadPartition(int beads, int ranks, int components) {
    if (beads < 1 || ranks < 1 || components < 1) {
        throw std::invalid_argument("beads, ranks and components must be positive");
    }
    if (beads > std::numeric_limits<int>::max() / components) {
        throw std::overflow_error("bead buffer exceeds MPI int indexing");
    }

    counts.resize(ranks);
    offsets.resize(ranks);
    int offset = 0;
    for (int rank = 0; rank < ranks; ++rank) {
        const int local = beads / ranks + (rank < beads % ranks);
        counts[rank]    = local * components;
        offsets[rank]   = offset;
        offset += counts[rank];
    }
}

std::pair<int, int> BeadPartition::range(int rank) const {
    const int begin = offsets.at(rank);
    return {begin, begin + counts.at(rank)};
}

MpiSession::MpiSession(int& argc, char**& argv) {
    int finalized;
    MPI_Finalized(&finalized);
    if (finalized) { throw std::logic_error("MPI has already been finalized"); }
    int initialized;
    MPI_Initialized(&initialized);
    owner_ = !initialized;
    if (owner_ && MPI_Init(&argc, &argv) != MPI_SUCCESS) { throw std::runtime_error("MPI_Init failed"); }
    MPI_Comm_rank(MPI_COMM_WORLD, &rank_);
    MPI_Comm_size(MPI_COMM_WORLD, &size_);
}

MpiSession::~MpiSession() {
    if (owner_) { MPI_Finalize(); }
}

TrajectoryGroups::TrajectoryGroups(const MpiSession& session, int ranks_per_trajectory, int trajectories)
    : groups_(checked_group_count(session.size(), ranks_per_trajectory, trajectories)), trajectories_(trajectories) {
    batches_   = 1 + (trajectories - 1) / groups_;
    group_     = session.rank() / ranks_per_trajectory;
    bead_rank_ = session.rank() % ranks_per_trajectory;

    // All ranks enter both splits. Leader ranks follow the trajectory group order.
    MPI_Comm_split(MPI_COMM_WORLD, group_, bead_rank_, &bead_comm_);
    MPI_Comm_split(MPI_COMM_WORLD, is_leader() ? 0 : MPI_UNDEFINED, group_, &leaders_comm_);
}

TrajectoryGroups::~TrajectoryGroups() {
    if (leaders_comm_ != MPI_COMM_NULL) { MPI_Comm_free(&leaders_comm_); }
    MPI_Comm_free(&bead_comm_);
}

std::optional<int> TrajectoryGroups::trajectory(int batch) const {
    if (batch < 0 || batch >= batches_) { throw std::out_of_range("trajectory batch outside the schedule"); }
    // Test against the remaining count before adding the group, even for ntraj == INT_MAX.
    const int first = batch * groups_;
    if (group_ >= trajectories_ - first) { return std::nullopt; }
    return first + group_;
}

}  // namespace psiqmd::pimd
