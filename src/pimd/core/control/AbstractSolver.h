// Public contract for a trajectory method. The leader runs one trajectory at a time.
#pragma once

#include <functional>
#include <string>
#include <vector>

#include "core/control/Schedule.h"
#include "core/evaluation/Evaluation.h"
#include "core/state/Trajectory.h"

namespace psiqmd::pimd {

// Own the schedule and event order. Each concrete method owns its trajectory and physical updates.
class AbstractSolver {
   public:
    virtual ~AbstractSolver() = default;
    // Run one global ID from step zero through its final checkpoint. Discard failed runs.
    void                run_trajectory(Step id);
    Step                current_step() const { return current_step_; }
    virtual const char* completion_message() const = 0;

   protected:
    explicit AbstractSolver(Schedule schedule, bool supports_exchange = false);
    const Schedule schedule_;

    /// Declare requests in the same order on all ranks before running trajectories.
    void register_evaluation(std::string name, Evaluation& evaluation);

    // The method owns the returned state through finalization and starts each segment at step zero.
    virtual RunState& initialize_trajectory(Step id) = 0;
    virtual void      advance_step(Step step)        = 0;
    virtual void      check_state()                  = 0;
    // Compute observables and publish the entire sample (including any frame) or throw.
    virtual void sample_observables(SamplePosition sample) = 0;
    // Only complete md_mc blocks exchange, after recording the pre-exchange state.
    virtual void exchange(Step step);

    /// The returned operation owns a physical snapshot, without the random stream.
    /// Restore all bindings and rewind published rows before the next force request.
    using Restore = std::function<void(const OutputProgress&, Step)>;
    virtual Restore capture_recovery();

    // Checkpoints see committed state. Finalization closes this trajectory's output.
    virtual void write_checkpoint()    = 0;
    virtual void finalize_trajectory() = 0;

   private:
    friend class Simulation;
    struct Request {
        std::string name;
        Evaluation& evaluation;
    };
    std::vector<Request> requests_;
    bool                 requests_frozen_   = false;  ///< MPI command order cannot change during execution
    bool                 evaluation_failed_ = false;  ///< Also set if a method catches a request error
    Step                 current_step_      = 0;      // Diagnostic position, including failed updates before commit.
    void                 reset_caches();
    void                 record_sample(RunState& run, Step step);
};

}  // namespace psiqmd::pimd
