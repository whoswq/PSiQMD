// PIMD startup protocol and group-leader execution.
#pragma once

#include <chrono>
#include <cstdint>
#include <memory>
#include <optional>
#include <string>

#include "core/parallel/TrajectoryExecutor.h"

namespace psiqmd::pimd {

// Process-local options. WORLD rank zero reads input and owns the startup log.
struct Options {
    std::string                input;
    std::string                directory;
    std::optional<std::string> mode;
    bool                       overwrite;
    bool                       verbose;
    bool                       timing;
};

class StartupLog;
// One application run per MPI session. Members are destroyed in reverse dependency order.
class Simulation {
   public:
    Simulation();
    ~Simulation();
    bool initialize(const MpiSession& session, const Options& options, std::chrono::steady_clock::time_point start);
    bool execute();
    bool finalize(bool success);

   private:
    bool initialize_solver(const std::string& snapshot, const std::string& directory, std::uint64_t& seed,
                           bool& restore_rng);

    std::optional<TrajectoryGroups> groups_;
    std::unique_ptr<StartupLog>     log_;
    int                             beads_ = 1;
    System                          system_;
    std::unique_ptr<AbstractModel>  primary_;
    GroupEvaluator                  evaluator_;
    std::unique_ptr<AbstractSolver> solver_;
};

}  // namespace psiqmd::pimd
