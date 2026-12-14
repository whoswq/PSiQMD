#include "core/control/AbstractSolver.h"

#include <limits>
#include <stdexcept>

namespace psiqmd::pimd {

namespace {

bool due(Step step, Step interval) { return interval && step % interval == 0; }

}  // namespace

void Schedule::validate() const {
    if (!nstep || nstep == std::numeric_limits<Step>::max()) {
        throw std::invalid_argument("control.nstep must be positive with room for next_step");
    }
    if (frame_interval && (!sample_interval || frame_interval % sample_interval)) {
        throw std::invalid_argument("output.frame_interval must be a multiple of a positive control.sample_interval");
    }
    if ((flow == Flow::md_mc) != (block_length > 0)) {
        throw std::invalid_argument("control.block_length must be positive for md_mc and zero for time_evolution");
    }
}

AbstractSolver::AbstractSolver(Schedule schedule, bool supports_exchange) : schedule_(schedule) {
    schedule_.validate();
    if (schedule.flow == Flow::md_mc && !supports_exchange) {
        throw std::invalid_argument("solver does not support md_mc exchange");
    }
}

void AbstractSolver::exchange(Step) { throw std::logic_error("missing exchange implementation"); }

void AbstractSolver::record_sample(RunState& run, Step step) {
    SamplePosition sample{step, run.output.samples, std::nullopt};
    if (schedule_.writes_frame(step)) { sample.frame_row = run.output.frames; }
    sample_observables(sample);

    ++run.output.samples;
    run.output.last_sample = step;
    if (sample.frame_row) {
        ++run.output.frames;
        run.output.last_frame = step;
    }
}

void AbstractSolver::run_trajectory(Step id) {
    current_step_ = 0;
    auto& run     = initialize_trajectory(id);
    if (run.phase != Phase::initial || run.trajectory_id != id || run.next_step != 1 || run.output.samples ||
        run.output.frames || run.output.last_sample || run.output.last_frame) {
        throw std::logic_error("expected a fresh trajectory with empty output");
    }
    try {
        run.phase = Phase::updating;
        if (schedule_.initial_sample) { record_sample(run, 0); }
        run.phase = Phase::committed;

        // Time evolution. Only complete blocks exchange, after sampling the pre-exchange state.
        for (Step step = 1; step <= schedule_.nstep; ++step) {
            run.phase     = Phase::updating;
            current_step_ = step;
            advance_step(step);
            if (due(step, schedule_.check_interval)) { check_state(); }
            run.next_step = step + 1;
            if (due(step, schedule_.sample_interval)) { record_sample(run, step); }
            if (due(step, schedule_.block_length)) { exchange(step); }
            run.phase = Phase::committed;
            if (step == schedule_.nstep || due(step, schedule_.checkpoint_interval)) { write_checkpoint(); }
        }
        finalize_trajectory();
    } catch (...) {
        run.phase = Phase::failed;
        throw;
    }
}
}  // namespace psiqmd::pimd
