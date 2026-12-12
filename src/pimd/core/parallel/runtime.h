// PIMD trajectory groups, contiguous bead partitions and collective setup operations.
#pragma once

#include <mpi.h>

#include <cstdio>
#include <exception>
#include <optional>
#include <utility>
#include <vector>

namespace psiqmd::pimd {

// Check the layout without MPI calls. Every group must have work in the first batch.
int checked_group_count(int world_size, int ranks_per_trajectory, int ntraj);

// Counts and offsets in MPI datatype elements, indexed by rank within a trajectory.
// Components belonging to the same bead are contiguous.
struct BeadPartition {
    BeadPartition(int beads, int ranks, int components = 1);

    // Half-open interval of elements on a member rank. Empty intervals are valid.
    std::pair<int, int> range(int rank) const;

    std::vector<int> counts;   // [ranks] local lengths
    std::vector<int> offsets;  // [ranks] displacements from the start of the group buffer
};

// Borrows WORLD and finalizes MPI only if this instance initialized it.
// All derived communicators must be destroyed before the owning session.
class MpiSession {
   public:
    MpiSession(int& argc, char**& argv);
    ~MpiSession();
    MpiSession(const MpiSession&)            = delete;
    MpiSession& operator=(const MpiSession&) = delete;

    int rank() const { return rank_; }
    int size() const { return size_; }

   private:
    bool owner_;
    int  rank_;
    int  size_;
};

// All WORLD ranks construct this object with the same validated counts.
// Communicator handles are borrowed by callers for the lifetime of the group.
class TrajectoryGroups {
   public:
    TrajectoryGroups(const MpiSession& session, int ranks_per_trajectory, int trajectories);
    ~TrajectoryGroups();
    TrajectoryGroups(const TrajectoryGroups&)            = delete;
    TrajectoryGroups& operator=(const TrajectoryGroups&) = delete;

    int      group() const { return group_; }
    int      bead_rank() const { return bead_rank_; }
    int      groups() const { return groups_; }
    int      batches() const { return batches_; }
    bool     is_leader() const { return bead_rank_ == 0; }
    MPI_Comm bead_comm() const { return bead_comm_; }
    MPI_Comm leaders_comm() const { return leaders_comm_; }  // MPI_COMM_NULL on workers

    // Idle groups in the final batch still participate in WORLD and leader operations.
    std::optional<int> trajectory(int batch) const;

   private:
    int      group_;
    int      bead_rank_;
    int      groups_;
    int      batches_;
    int      trajectories_;
    MPI_Comm bead_comm_    = MPI_COMM_NULL;
    MPI_Comm leaders_comm_ = MPI_COMM_NULL;
};

namespace detail {
inline void report_error(const char* stage, const char* message) {
    int rank;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    std::fprintf(stderr, "psipimd %s failed on WORLD rank %d: %s\n", stage, rank, message);
}

// The callback performs local work only. Even allocation failures must reach the next collective.
template <class Operation>
bool attempt(const char* stage, Operation& operation) {
    try {
        operation();
        return true;
    } catch (const std::exception& error) { report_error(stage, error.what()); } catch (...) {
        report_error(stage, "unknown exception");
    }
    return false;
}
}  // namespace detail

// Every member calls these functions in the same order on a non-null communicator.
// Only rank zero of comm runs the root callback. All members receive the same outcome.
template <class Operation>
bool on_root(MPI_Comm comm, const char* stage, Operation&& operation) {
    int rank;
    MPI_Comm_rank(comm, &rank);
    int success = rank == 0 && detail::attempt(stage, operation);
    MPI_Bcast(&success, 1, MPI_INT, 0, comm);
    return success != 0;
}

inline bool all_succeeded(MPI_Comm comm, bool local_success) {
    int local = local_success;
    int success;
    MPI_Allreduce(&local, &success, 1, MPI_INT, MPI_MIN, comm);
    return success != 0;
}

template <class Operation>
bool on_each_rank(MPI_Comm comm, const char* stage, Operation&& operation) {
    return all_succeeded(comm, detail::attempt(stage, operation));
}

}  // namespace psiqmd::pimd
