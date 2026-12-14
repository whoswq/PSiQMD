// Exercise the real communicator handles, including zero-count workers and idle groups.
#include <algorithm>
#include <cstdio>
#include <limits>
#include <stdexcept>
#include <string_view>
#include <vector>

#include "core/parallel/MpiRuntime.h"

bool check_evaluation(const psiqmd::pimd::TrajectoryGroups& groups, int beads, int trajectories, int expected_local);
bool check_evaluation_errors(const psiqmd::pimd::TrajectoryGroups& groups);

namespace {
using namespace psiqmd::pimd;

// Expected WORLD size, schedule and bead counts from the migration matrix.
struct Case {
    const char*      name;
    int              size;
    int              ntraj;
    int              nbead;
    int              groups;
    int              batches;
    int              last_active;
    std::vector<int> counts;  // [ranks per trajectory] scalar bead counts
};

const Case cases[] = {
    {"no_para",      1, 3,  8, 1, 3, 1, {8}         },
    {"traj_para",    4, 10, 8, 4, 3, 2, {8}         },
    {"calc_para",    3, 2,  7, 1, 2, 1, {3, 2, 2}   },
    {"calc_empty",   4, 1,  3, 1, 1, 1, {1, 1, 1, 0}},
    {"hybrid_empty", 4, 3,  1, 2, 2, 1, {1, 0}      },
    {"hybrid_para",  8, 5,  7, 4, 2, 1, {4, 3}      },
};

// Accumulate failures without abandoning a collective that other ranks will enter.
int  failures = 0;
void check(bool condition, const char* what) {
    if (!condition) {
        int rank;
        MPI_Comm_rank(MPI_COMM_WORLD, &rank);
        std::fprintf(stderr, "WORLD rank %d failed: %s\n", rank, what);
        ++failures;
    }
}

void check_comm(MPI_Comm comm, int rank, int size) {
    int actual_rank;
    int actual_size;
    MPI_Comm_rank(comm, &actual_rank);
    MPI_Comm_size(comm, &actual_size);
    check(actual_rank == rank && actual_size == size, "communicator rank or size");
}

int value(int trajectory, int bead, int component) { return 1000 * trajectory + 10 * bead + component; }

void round_trip(const Case& test, const TrajectoryGroups& group, int trajectory, int components) {
    const BeadPartition partition(test.nbead, test.counts.size(), components);
    std::vector<int>    source;  // [nbead, components], component contiguous, leader only
    std::vector<int>    result;  // gathered values in the same order
    if (group.is_leader()) {
        for (int bead = 0; bead < test.nbead; ++bead) {
            for (int i = 0; i < components; ++i) { source.push_back(value(trajectory, bead, i)); }
        }
        result.resize(source.size());
    }

    const int        rank  = group.bead_rank();
    const int        count = test.counts[rank] * components;
    std::vector<int> local(count);  // [expected local beads, components]
    MPI_Scatterv(source.data(), partition.counts.data(), partition.offsets.data(), MPI_INT, local.data(), count,
                 MPI_INT, 0, group.bead_comm());
    int first = 0;
    for (int i = 0; i < rank; ++i) { first += test.counts[i]; }
    for (int i = 0; i < count; ++i) {
        check(local[i] == value(trajectory, first + i / components, i % components), "local scatter value");
    }
    MPI_Gatherv(local.data(), count, MPI_INT, result.data(), partition.counts.data(), partition.offsets.data(), MPI_INT,
                0, group.bead_comm());
    if (group.is_leader()) { check(result == source, "group gather"); }
}

// Use the same four-rank inputs and diagnostics as the executable startup test.
void reject_layout(const MpiSession& session, int ranks, int ntraj, std::string_view diagnostic) {
    try {
        const TrajectoryGroups invalid(session, ranks, ntraj);
        check(false, "invalid trajectory layout accepted");
    } catch (const std::invalid_argument& error) {
        check(error.what() == diagnostic, "unexpected trajectory layout diagnostic");
    }
}

void check_layout(const Case& test, const MpiSession& session) {
    if (session.size() == 4) {
        reject_layout(session, 3, 1, "ranks_per_trajectory must divide the MPI process count");
        reject_layout(session, 2, 1, "ntraj must be at least the trajectory group count (2)");
    }
    const int              ranks = test.counts.size();
    const TrajectoryGroups group(session, ranks, test.ntraj);
    check(checked_group_count(session.size(), ranks, test.ntraj) == test.groups, "checked group count");
    const int id    = session.rank() / ranks;
    const int local = session.rank() % ranks;
    check(group.group() == id && group.bead_rank() == local, "group identity");
    check(group.groups() == test.groups && group.batches() == test.batches, "schedule");
    check_comm(group.bead_comm(), local, ranks);
    check(group.is_leader() == (local == 0), "leader membership");
    if (local == 0) {
        check_comm(group.leaders_comm(), id, test.groups);
    } else {
        check(group.leaders_comm() == MPI_COMM_NULL, "worker joined leaders");
    }

    check(check_evaluation(group, test.nbead, test.ntraj, test.counts[local]), "group evaluation and random streams");

    std::vector<int> seen;  // trajectory IDs gathered once per active group
    for (int batch = 0; batch < test.batches; ++batch) {
        const auto trajectory = group.trajectory(batch);
        const bool active     = batch < test.batches - 1 || id < test.last_active;
        check(trajectory.has_value() == active, "active trajectory group");
        if (trajectory) {
            check(*trajectory == batch * test.groups + id, "trajectory ID");
            round_trip(test, group, *trajectory, 1);
            round_trip(test, group, *trajectory, 3);
        }
        if (local == 0) {
            const int        report = trajectory.value_or(-1);
            std::vector<int> ids(test.groups);  // one report per group, including idle leaders
            MPI_Allgather(&report, 1, MPI_INT, ids.data(), 1, MPI_INT, group.leaders_comm());
            for (int item : ids) {
                if (item >= 0) { seen.push_back(item); }
            }
        }
        check(all_succeeded(MPI_COMM_WORLD, true), "batch synchronization");
    }
    if (local == 0) {
        std::sort(seen.begin(), seen.end());
        check(static_cast<int>(seen.size()) == test.ntraj, "trajectory count");
        for (std::size_t i = 0; i < seen.size(); ++i) {
            check(seen[i] == static_cast<int>(i), "missing or duplicate trajectory");
        }
    }
}

void check_failures(const MpiSession& session) {
    // Six trajectories leave groups 2 and 3 idle. Group 1 still has a non-WORLD root.
    const TrajectoryGroups group(session, 2, 6);
    check(check_evaluation_errors(group), "worker service shutdown or batch status");
    const bool active = group.trajectory(1).has_value();
    const bool ready  = on_each_rank(MPI_COMM_WORLD, "worker test", [&] {
        if (active && session.rank() == 3) { throw std::runtime_error("injected worker error"); }
    });
    check(!ready, "worker error did not reach WORLD");

    bool called = false;
    bool ok     = true;
    if (active) {
        ok = on_root(group.bead_comm(), "group root test", [&] {
            called = true;
            if (session.rank() == 2) { throw std::runtime_error("injected group error"); }
        });
    }
    check(called == (active && group.is_leader()), "group root callback membership");
    check(ok == (group.group() != 1), "group-local error propagation");
    check(!all_succeeded(MPI_COMM_WORLD, ok), "idle group missed the failed batch");

    const TrajectoryGroups large(session, 2, std::numeric_limits<int>::max());
    check(large.trajectory(large.batches() - 1).has_value() == (group.group() < 3), "batch integer overflow");
}
}  // namespace

int main(int argc, char* argv[]) {
    using namespace psiqmd::pimd;
    {
        const MpiSession owner(argc, argv);
        {
            const MpiSession borrowed(argc, argv);
            const auto       test = std::find_if(std::begin(cases), std::end(cases), [&](const Case& c) {
                return argc == 2 && argv[1] == std::string_view(c.name);
            });
            if (test == std::end(cases) || test->size != borrowed.size()) {
                check(false, "unexpected case or MPI process count");
            } else {
                check_layout(*test, borrowed);
                if (borrowed.size() == 8) {
                    // Both models use all four ranks per trajectory, two beads each.
                    const Case even{
                        "hybrid_even", 8, 2, 8, 2, 1, 2, {2, 2, 2, 2}
                    };
                    check_layout(even, borrowed);
                    check_failures(borrowed);
                }
            }
        }
        // The outer session must still be able to communicate on WORLD.
        if (!all_succeeded(MPI_COMM_WORLD, failures == 0)) { return 1; }
    }
    int finalized;
    MPI_Finalized(&finalized);
    if (!finalized) { return 1; }
    try {
        const MpiSession invalid(argc, argv);
    } catch (const std::logic_error&) { return 0; }
    return 1;
}
