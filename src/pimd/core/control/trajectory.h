// Leader-only sequencing of complete updates. Step numbers are global within a trajectory.
#pragma once

#include <functional>
#include <utility>

#include "core/data/run_state.h"

namespace psiqmd::pimd {

enum class Flow { time_evolution, md_mc };

// Zero disables an interval. An exchange follows each complete block in md_mc.
struct Schedule {
    Flow flow                = Flow::time_evolution;
    Step nstep               = 0;
    Step check_interval      = 0;
    Step sample_interval     = 0;
    Step checkpoint_interval = 0;
    Step block_length        = 0;
    bool initial_sample      = false;
    void validate() const;
};

// Bind the method's typed parameters, state and scratch on the leader for this invocation.
// Record computes a sample and passes it to a writer. Return only after successful publication.
// Checkpoint sees a committed boundary after any exchange. Throw on any failed operation.
struct Operations {
    using Operation = std::function<void(StepInfo)>;
    Operation prepare;  // optional initialization and initial refresh, skipped on continuation
    Operation advance;
    Operation check;
    Operation record;
    Operation exchange;
    std::function<void(const RunState&)> checkpoint;
    Operation                            finish;
};

// The method owns any statistics. The writer receives only the completed sample
// and its location, and must complete publication or throw before returning.
template <class Estimate, class Write>
auto make_recorder(Estimate estimate, Write write) {
    return [estimate = std::move(estimate), write = std::move(write)](StepInfo info) mutable {
        const auto& sample = estimate(info);
        write(info, sample);
    };
}

// Verify progress against the actual time grid before continuing or saving.
void validate_progress(const Schedule& schedule, const RunState& run);

// A failed invocation poisons the live run. A separate committed checkpoint remains usable.
void run_trajectory(const Schedule& schedule, RunState& run, const Operations& operations);

}  // namespace psiqmd::pimd
