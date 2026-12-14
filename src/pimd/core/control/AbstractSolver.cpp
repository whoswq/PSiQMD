#include "core/control/AbstractSolver.h"

#include <limits>
#include <stdexcept>
#include <utility>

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

void AbstractSolver::register_evaluation(std::string name, Evaluation& evaluation) {
    if (requests_frozen_) { throw std::logic_error("late evaluation registration"); }
    if (name.empty()) { throw std::invalid_argument("missing evaluation name"); }
    for (const auto& request : requests_) {
        if (request.name == name || &request.evaluation == &evaluation) {
            throw std::invalid_argument("duplicate evaluation " + name);
        }
    }
    requests_.push_back({std::move(name), evaluation});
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
    current_step_    = 0;
    requests_frozen_ = true;
    for (auto& request : requests_) {
        if (!request.evaluation.distribution_) { request.evaluation.model_.reset_evaluation_cache(); }
    }
    auto& run = initialize_trajectory(id);
    if (evaluation_failed_) { throw std::runtime_error("initial evaluation failed"); }
    if (run.phase != Phase::initial || run.trajectory_id != id || run.next_step != 1 || run.output.samples ||
        run.output.frames || run.output.last_sample || run.output.last_frame) {
        throw std::logic_error("expected a fresh trajectory with empty output");
    }
    try {
        run.phase = Phase::updating;
        if (schedule_.initial_sample) {
            check_state();
            record_sample(run, 0);
        }
        run.phase = Phase::committed;

        // Time evolution. Only complete blocks exchange, after sampling the pre-exchange state.
        for (Step step = 1; step <= schedule_.nstep; ++step) {
            run.phase     = Phase::updating;
            current_step_ = step;
            advance_step(step);
            if (evaluation_failed_) { throw std::runtime_error("step evaluation failed"); }

            const bool sample = due(step, schedule_.sample_interval);
            const bool save   = step == schedule_.nstep || due(step, schedule_.checkpoint_interval);
            const bool move   = due(step, schedule_.block_length);
            if (due(step, schedule_.check_interval) || sample || (save && !move)) { check_state(); }
            run.next_step = step + 1;
            if (sample) { record_sample(run, step); }
            if (move) {
                exchange(step);
                // Samples precede exchange. A checkpoint saves the resulting state.
                if (save) { check_state(); }
            }
            run.phase = Phase::committed;
            if (save) { write_checkpoint(); }
        }
        finalize_trajectory();
    } catch (...) {
        run.phase = Phase::failed;
        throw;
    }
}
}  // namespace psiqmd::pimd
