#include "core/parallel/TrajectoryExecutor.h"

namespace psiqmd::pimd {

bool TrajectoryExecutor::execute(const TrajectoryGroups& groups, int beads, GroupEvaluator& evaluator,
                                 AbstractSolver& solver) {
    if (!evaluator.prepare(groups, beads)) { return false; }
    for (int batch = 0; batch < groups.batches(); ++batch) {
        bool ok = true;
        if (const auto id = groups.trajectory(batch)) {
            if (groups.is_leader()) {
                try {
                    solver.run_trajectory(*id);
                    ok = !evaluator.failed_;
                } catch (const std::exception& error) {
                    int rank;
                    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
                    std::fprintf(stderr, "WORLD rank %d trajectory %d step %llu failed: %s\n", rank, *id,
                                 static_cast<unsigned long long>(solver.current_step()), error.what());
                    ok = false;
                } catch (...) {
                    detail::report_error("trajectory leader", "unknown error");
                    ok = false;
                }
                evaluator.stop_workers();
            } else {
                ok = evaluator.serve_requests();
            }
        }
        // Idle groups join this reduction, including the last partial batch.
        if (!all_succeeded(MPI_COMM_WORLD, ok)) { return false; }
    }
    return true;
}
}  // namespace psiqmd::pimd
