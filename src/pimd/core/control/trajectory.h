// Leader-only sequencing of complete updates. Step numbers are global within a trajectory.
#pragma once

#include <functional>
#include <utility>

#include "core/control/schedule.h"
#include "core/state/run_state.h"

namespace psiqmd::pimd {

// Bind the method's typed parameters, state and scratch on the leader for this invocation.
// Record publishes the sample and, if schedule.writes_frame(step), its frame.
// Return only after successful publication of all due fields.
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

// Check the changing counters against an already validated, immutable time grid.
void validate_committed_step(const Schedule& schedule, const RunState& run);

// Check both the schedule and progress when accepting a new run definition.
void validate_progress(const Schedule& schedule, const RunState& run);

// A failed invocation poisons the live run. A separate committed checkpoint remains usable.
void run_trajectory(const Schedule& schedule, RunState& run, const Operations& operations);

}  // namespace psiqmd::pimd
