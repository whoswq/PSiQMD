#include "core/control/AbstractSolver.h"

#include <cstdio>
#include <deque>
#include <limits>
#include <stdexcept>
#include <utility>

#include "core/types/NumericalFailure.h"

namespace psiqmd::pimd {

namespace {

bool due(Step step, Step interval) { return interval && step % interval == 0; }

}  // namespace

void Schedule::validate() const {
    if (!context_sstep || !max_context_history || !max_restart_count) {
        throw std::invalid_argument("recovery intervals and limits must be positive");
    }
    if (auto_recovery && flow != Flow::time_evolution) {
        throw std::invalid_argument("auto_recovery requires time_evolution");
    }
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
    evaluation.check_each_request_ = schedule_.auto_recovery;
    requests_.push_back({std::move(name), evaluation});
}

void AbstractSolver::exchange(Step) { throw std::logic_error("missing exchange implementation"); }

AbstractSolver::Restore AbstractSolver::capture_recovery() {
    throw std::logic_error("solver does not support auto_recovery");
}

void AbstractSolver::reset_caches() {
    for (auto& request : requests_) {
        auto& e = request.evaluation;
        if (e.distribution_) {
            e.distribution_->reset_cache();
        } else {
            e.model_.reset_evaluation_cache();
        }
    }
    evaluation_failed_ = false;
}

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
        if (!request.evaluation.distribution_) { request.evaluation.model_.begin_trajectory(id); }
    }
    auto& run = initialize_trajectory(id);
    if (evaluation_failed_) { throw std::runtime_error("initial evaluation failed"); }
    if (run.phase != Phase::initial || run.trajectory_id != id || run.next_step != 1 || run.output.samples ||
        run.output.frames || run.output.last_sample || run.output.last_frame) {
        throw std::logic_error("expected a fresh trajectory with empty output");
    }
    try {
        struct RecoveryPoint {
            Step           next_step;
            OutputProgress output;
            Restore        restore;
        };
        std::deque<RecoveryPoint> history;
        Step                      failures = 0;
        const auto                capture  = [&] {
            if (history.size() == schedule_.max_context_history) { history.pop_front(); }
            history.push_back({run.next_step, run.output, capture_recovery()});
        };
        const auto recover = [&](const std::exception& error) {
            if (!schedule_.auto_recovery || history.empty()) { throw; }
            if (++failures >= schedule_.max_restart_count) {
                throw std::runtime_error(std::string("max_restart_count reached: ") + error.what());
            }
            auto& point = history.back();
            std::fprintf(stderr, "trajectory %llu step %llu: %s, auto_recovery %llu/%llu from step %llu\n",
                         static_cast<unsigned long long>(id), static_cast<unsigned long long>(current_step_),
                         error.what(), static_cast<unsigned long long>(failures),
                         static_cast<unsigned long long>(schedule_.max_restart_count),
                         static_cast<unsigned long long>(point.next_step - 1));
            // Leave the engine at the failure point. Replaying its old draws can reproduce the same failure.
            reset_caches();
            point.restore(point.output, failures);
            run.output    = point.output;
            run.next_step = point.next_step;
            run.phase     = Phase::committed;
        };

        run.phase = Phase::updating;
        if (schedule_.initial_sample || schedule_.auto_recovery) { check_state(); }
        if (schedule_.initial_sample) { record_sample(run, 0); }
        run.phase = Phase::committed;
        if (schedule_.auto_recovery) { capture(); }

        while (run.next_step <= schedule_.nstep) {
            const Step step   = run.next_step;
            run.phase         = Phase::updating;
            current_step_     = step;
            const bool sample = due(step, schedule_.sample_interval);
            const bool save   = step == schedule_.nstep || due(step, schedule_.checkpoint_interval);
            const bool move   = due(step, schedule_.block_length);
            const bool snapshot =
                schedule_.auto_recovery && step != schedule_.nstep && (save || due(step, schedule_.context_sstep));
            try {
                advance_step(step);
                if (evaluation_failed_) { throw std::runtime_error("step evaluation failed"); }
                if (due(step, schedule_.check_interval) || sample || snapshot || (save && !move)) { check_state(); }
                run.next_step = step + 1;
                if (sample) { record_sample(run, step); }
            } catch (const NumericalFailure& error) {
                recover(error);
                continue;
            } catch (const InvalidNumericalState& error) {
                recover(error);
                continue;
            }
            if (move) {
                exchange(step);
                // Samples precede exchange. A checkpoint saves the resulting state.
                if (save) { check_state(); }
            }
            run.phase = Phase::committed;
            if (save) { write_checkpoint(); }
            if (snapshot) { capture(); }
        }
        finalize_trajectory();
    } catch (...) {
        run.phase = Phase::failed;
        throw;
    }
}
}  // namespace psiqmd::pimd
