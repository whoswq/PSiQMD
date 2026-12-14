// Check the driver's segment boundaries independently of the MD file format.
#include <vector>

#include "../check.h"
#include "core/control/AbstractSolver.h"

namespace {
using namespace psiqmd::pimd;

constexpr std::uint64_t seed     = 0xfedcba9876543210ULL;
constexpr std::uint64_t first_id = 0x123456789abcdef0ULL;

class SegmentSolver final : public AbstractSolver {
   public:
    explicit SegmentSolver(Schedule schedule) : AbstractSolver(schedule) {}
    const char* completion_message() const override { return "segment completed"; }

    RunState                   run{seed, 0};
    std::optional<RandomWords> initial_random;
    std::vector<Step>          checkpoints;
    std::vector<Step>          samples;
    std::vector<Step>          checks;
    bool                       finalized = false;
    enum class Fault { none, stale, check, record, checkpoint };
    Fault fault = Fault::none;

   private:
    RunState& initialize_trajectory(Step id) override {
        if (fault == Fault::stale) { return run; }
        run = RunState(seed, id);
        if (initial_random) { run.rng = deserialize_engine(*initial_random); }
        checkpoints.clear();
        checks.clear();
        samples.clear();
        finalized = false;
        return run;
    }
    void advance_step(Step) override { run.rng(); }
    void check_state() override {
        checks.push_back(current_step());
        if (fault == Fault::check) { throw std::runtime_error("check failed"); }
    }
    void sample_observables(SamplePosition sample) override {
        const auto step = sample.step;
        check(sample.sample_row == samples.size(), "sample row before publication");
        if (schedule_.frame_interval == 4) {
            const std::optional<Step> expected = step % 4 == 0 ? std::optional<Step>(step / 4) : std::nullopt;
            check(sample.frame_row == expected, "frame row before publication");
        }
        if (fault == Fault::record && step == 2) { throw std::runtime_error("record failed"); }
        samples.push_back(step);
    }
    void write_checkpoint() override {
        check(!finalized && run.phase == Phase::committed, "checkpoint outside committed boundary");
        if (fault == Fault::checkpoint && run.next_step == 3) { throw std::runtime_error("checkpoint failed"); }
        checkpoints.push_back(run.next_step - 1);
    }
    void finalize_trajectory() override {
        check(!checkpoints.empty() && checkpoints.back() == schedule_.nstep, "final checkpoint missing");
        finalized = true;
    }
};

void segment_boundaries() {
    std::seed_seq words{0x76543210u, 0xfedcba98u, 0x9abcdef0u, 0x12345678u};
    std::mt19937  reference(words);
    check(make_random_engine(seed, first_id) == reference, "64-bit seed or global ID narrowed");
    Schedule      schedule{Flow::time_evolution, 8, 0, 2, 3, 0, true, 4};
    SegmentSolver solver(schedule);
    solver.run_trajectory(first_id);
    check(solver.checks == std::vector<Step>{0, 2, 3, 4, 6, 8}, "one check per sample or save boundary");
    reference.discard(8);
    check(solver.finalized && solver.run.rng == reference && solver.checkpoints == std::vector<Step>{3, 6, 8},
          "nonperiodic final checkpoint");
    check(solver.samples == std::vector<Step>{0, 2, 4, 6, 8} && solver.run.output.frames == 3 &&
              solver.run.output.last_frame == 8,
          "sample and frame progress");

    solver.initial_random = serialize_engine(solver.run.rng);
    solver.run_trajectory(first_id);
    reference.discard(8);
    check(solver.run.rng == reference && solver.run.next_step == 9 && solver.run.output.samples == 5 &&
              solver.samples.front() == 0,
          "restored random stream must start a fresh segment");

    solver.initial_random.reset();
    solver.run_trajectory(first_id + 1);
    auto independent = make_random_engine(seed, first_id + 1);
    independent.discard(8);
    check(solver.run.rng == independent && solver.run.output.samples == 5, "trajectory inherited previous stream");

    schedule.check_interval      = 4;
    schedule.checkpoint_interval = 4;
    SegmentSolver periodic(schedule);
    periodic.run_trajectory(1);
    check(periodic.checks == std::vector<Step>{0, 2, 4, 6, 8}, "overlapping checks");
    check(periodic.checkpoints == std::vector<Step>{4, 8}, "duplicate final checkpoint");
    schedule.checkpoint_interval = 0;
    SegmentSolver terminal(schedule);
    terminal.run_trajectory(1);
    check(terminal.checkpoints == std::vector<Step>{8}, "disabled periodic checkpoints suppressed final save");
}

void failures() {
    reject("control.nstep", [] { SegmentSolver invalid(Schedule{}); });
    reject("multiple", [] { SegmentSolver invalid({Flow::time_evolution, 8, 0, 2, 0, 0, false, 3}); });
    reject("exchange", [] { SegmentSolver invalid({Flow::md_mc, 8, 0, 2, 0, 2}); });

    SegmentSolver solver({Flow::time_evolution, 3, 1, 1, 1, 0, false, 1});
    using Fault  = SegmentSolver::Fault;
    solver.fault = Fault::record;
    reject<std::runtime_error>("record failed", [&] { solver.run_trajectory(1); });
    check(solver.run.phase == Phase::failed && solver.run.output.samples == 1 && solver.run.output.last_sample == 1 &&
              solver.run.output.frames == 1 && solver.run.output.last_frame == 1 &&
              solver.checkpoints == std::vector<Step>{1} && !solver.finalized,
          "failed record published");
    solver.fault = Fault::stale;
    reject<std::logic_error>("fresh", [&] { solver.run_trajectory(1); });

    solver.fault = Fault::check;
    reject<std::runtime_error>("check failed", [&] { solver.run_trajectory(1); });
    check(solver.run.phase == Phase::failed && solver.run.next_step == 1 && !solver.run.output.samples &&
              solver.checkpoints.empty() && !solver.finalized,
          "failed update committed");

    solver.fault = Fault::checkpoint;
    reject<std::runtime_error>("checkpoint failed", [&] { solver.run_trajectory(1); });
    check(solver.run.phase == Phase::failed && solver.run.output.samples == 2 &&
              solver.checkpoints == std::vector<Step>{1} && !solver.finalized,
          "failed checkpoint committed");
}
}  // namespace

int main() {
    try {
        segment_boundaries();
        failures();
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
