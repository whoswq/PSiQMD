#include "core/control/trajectory.h"

#include <limits>
#include <stdexcept>

namespace psiqmd::pimd {
namespace {

bool due(Step step, Step interval) { return interval && step % interval == 0; }

void record(const Schedule& schedule, RunState& run, const Operations& operations, StepInfo info) {
    operations.record(info);
    ++run.output.samples;
    run.output.last_sample = info.step;
    if (schedule.writes_frame(info.step)) {
        ++run.output.frames;
        run.output.last_frame = info.step;
    }
}

void validate_operations(const Schedule& schedule, const Operations& operations) {
    if (!operations.advance) { throw std::invalid_argument("missing complete advance operation"); }
    if (schedule.check_interval && !operations.check) { throw std::invalid_argument("missing check operation"); }
    if ((schedule.initial_sample || schedule.sample_interval) && !operations.record) {
        throw std::invalid_argument("missing sample recording operation");
    }
    if ((schedule.flow == Flow::md_mc) != static_cast<bool>(operations.exchange)) {
        throw std::invalid_argument("exchange operation requires and is required by md_mc");
    }
    if (schedule.checkpoint_interval && !operations.checkpoint) {
        throw std::invalid_argument("missing checkpoint operation");
    }
}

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

void validate_progress(const Schedule& schedule, const RunState& run) {
    schedule.validate();
    validate_committed_step(schedule, run);
}

void validate_committed_step(const Schedule& schedule, const RunState& run) {
    if (run.phase != Phase::committed || !run.next_step || run.next_step - 1 > schedule.nstep) {
        throw std::invalid_argument("expected a committed step within control.nstep");
    }
    const auto check_grid = [&](Step interval, bool initial, Step records, std::optional<Step> last_step) {
        const auto regular = interval ? (run.next_step - 1) / interval : 0;
        const auto count   = regular + initial;
        const auto last    = regular * interval;
        if (records != count || last_step.has_value() != (count != 0) || (count && *last_step != last)) {
            throw std::invalid_argument("output progress disagrees with committed step and sampling intervals");
        }
    };
    check_grid(schedule.sample_interval, schedule.initial_sample, run.output.samples, run.output.last_sample);
    check_grid(schedule.frame_interval, schedule.initial_sample && schedule.writes_frame(0), run.output.frames,
               run.output.last_frame);
}

void run_trajectory(const Schedule& schedule, RunState& run, const Operations& operations) {
    const bool fresh = run.phase == Phase::initial;
    if (fresh) {
        schedule.validate();
        if (run.next_step != 1 || run.output.samples || run.output.last_sample || run.output.frames ||
            run.output.last_frame) {
            throw std::invalid_argument("initial run must have empty output and next_step 1");
        }
    } else {
        validate_progress(schedule, run);
    }
    validate_operations(schedule, operations);

    try {
        if (fresh) {
            run.phase = Phase::updating;
            const StepInfo initial{run.trajectory_id, 0};
            if (operations.prepare) { operations.prepare(initial); }
            if (schedule.initial_sample) { record(schedule, run, operations, initial); }
            run.phase = Phase::committed;
        }
        while (run.next_step <= schedule.nstep) {
            run.phase = Phase::updating;
            const StepInfo info{run.trajectory_id, run.next_step};
            operations.advance(info);
            if (due(info.step, schedule.check_interval)) { operations.check(info); }
            ++run.next_step;

            // Sample before exchange. The final partial block has no exchange.
            if (due(info.step, schedule.sample_interval)) { record(schedule, run, operations, info); }
            if (due(info.step, schedule.block_length)) { operations.exchange(info); }
            run.phase = Phase::committed;
            if (due(info.step, schedule.checkpoint_interval)) { operations.checkpoint(run); }
        }
        if (operations.finish) { operations.finish({run.trajectory_id, schedule.nstep}); }
    } catch (...) {
        run.phase = Phase::failed;
        throw;
    }
}

}  // namespace psiqmd::pimd
