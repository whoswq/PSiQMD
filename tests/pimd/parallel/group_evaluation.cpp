// Run each layout through the real worker service. Only test doubles assign numeric tags.
#include <algorithm>
#include <limits>
#include <stdexcept>
#include <string_view>

#include "core/parallel/TrajectoryExecutor.h"

namespace {
using namespace psiqmd::pimd;

void require(bool condition, const char* message) {
    if (!condition) { throw std::runtime_error(message); }
}

void verify_stream(int trajectory, RandomEngine& actual) {
    // Independent construction for this seed and small global IDs, regardless of layout.
    std::seed_seq words{0x76543210u, 0xfedcba98u, static_cast<std::uint32_t>(trajectory), 0u};
    std::mt19937  expected(words);
    for (int i = 0; i < 5; ++i) { require(actual() == expected(), "trajectory RNG depends on scheduling"); }
}

// Isolate the MPI protocol from PES arithmetic and HDF5.
struct TestModel final : AbstractModel {
    ModelCapabilities                                   support;
    std::function<void(ConfigurationView, ModelResult)> compute;
    TestModel(ModelCapabilities caps, std::function<void(ConfigurationView, ModelResult)> operation)
        : support(caps), compute(std::move(operation)) {}
    ModelCapabilities capabilities() const override { return support; }
    void              evaluate(ConfigurationView input, ModelResult output) override { compute(input, output); }
};

class ProbeSolver final : public AbstractSolver {
   public:
    explicit ProbeSolver(std::function<void(int)> test)
        : AbstractSolver({Flow::time_evolution, 1}), test_(std::move(test)) {}
    const char* completion_message() const override { return "probe"; }

   private:
    RunState& initialize_trajectory(Step id) override {
        auto& run = state_.emplace(0xfedcba9876543210ULL, id);
        verify_stream(id, run.rng);
        return run;
    }
    void advance_step(Step) override { test_(state_->trajectory_id); }
    void check_state() override {}
    void sample_observables(SamplePosition) override {}
    void write_checkpoint() override {}
    void finalize_trajectory() override {}

    std::optional<RunState>  state_;
    std::function<void(int)> test_;
};

void tag_outputs(ConfigurationView input, ModelResult result) {
    const auto tag = input.position[0] + input.position[1] + input.cell[3];
    result.energy  = tag;
    std::fill(result.gradient.begin(), result.gradient.end(), tag + 10);
    std::fill(result.hessian.begin(), result.hessian.end(), tag + 20);
    std::fill(result.virial.begin(), result.virial.end(), tag + 30);
    std::fill(result.cell_derivative.begin(), result.cell_derivative.end(), tag + 40);
}

// Independently advancing leaders issue different numbers of requests per trajectory.
void run_leader(int trajectory, int beads, EvaluationLayout layout, GroupEvaluator& evaluator) {
    const int         primary   = evaluator.model_index("primary");
    const int         reference = evaluator.model_index("reference");
    Array             reference_energy(beads);
    Array             position(2 * beads);  // [B,2] tagged coordinates
    Array             cell{2, 0, 0, 1};     // [2,2] shared cell, changed between requests
    EvaluationBuffers result(layout, beads);
    const auto        refresh = evaluator.bind(primary, position, cell, result.view());
    for (int step = 0; step < 2 + trajectory % 3; ++step) {
        cell[3] = 1 + step;
        for (int bead = 0; bead < beads; ++bead) {
            position[2 * bead]     = 1000 * trajectory + 100 * step;
            position[2 * bead + 1] = bead;
        }
        refresh();
        evaluator.evaluate(reference, position, {}, {reference_energy, {}, {}, {}, {}});
        // The independent energy-only request must leave the primary buffers intact.
        for (int bead = 0; bead < beads; ++bead) {
            const int tag = 1000 * trajectory + 101 * step + bead + 1;
            require(reference_energy[bead] == 1000 * trajectory + 100 * step - bead, "wrong reference energy");
            require(result.energy[bead] == tag, "wrong energy or bead order");
            for (int i = 0; i < 2; ++i) { require(result.gradient[2 * bead + i] == tag + 10, "wrong gradient"); }
            for (int i = 0; i < 4; ++i) {
                require(result.hessian[4 * bead + i] == tag + 20 && result.virial[4 * bead + i] == tag + 30 &&
                            result.cell_derivative[4 * bead + i] == tag + 40,
                        "wrong second or cell derivative");
            }
        }
    }
}

// A leader must reject aliasing before dispatch, even after a successful request.
bool reject_overlap(const TrajectoryGroups& groups, int beads, int expected_local) {
    const EvaluationLayout layout{1, 1, false, {}};
    int                    calls      = 0;
    const auto             count_call = [&](ConfigurationView, ModelResult result) {
        ++calls;
        result.energy = 2;
    };
    TestModel      model{{}, count_call};
    GroupEvaluator evaluator;
    const int      index = evaluator.add_model("primary", model, layout);

    bool        rejected = false;
    ProbeSolver solver([&](int) {
        Array position(beads, 1);
        Array energy(beads);
        evaluator.evaluate(index, position, {}, {energy, {}, {}, {}, {}});
        try {
            evaluator.evaluate(index, position, {}, {position, {}, {}, {}, {}});
        } catch (const std::invalid_argument& error) {
            rejected =
                std::string_view(error.what()).find("overlap") != std::string_view::npos && position == Array(beads, 1);
        }
    });
    const bool  ok = TrajectoryExecutor::execute(groups, beads, evaluator, solver);
    return !ok && rejected == groups.is_leader() && calls == expected_local;
}

// A callback that catches the request error must not turn the batch into a success.
// Exercise this even with one rank, where no worker can report the error on its behalf.
bool caught_failure(const TrajectoryGroups& groups) {
    const EvaluationLayout layout{1, 1, false, {}};
    TestModel      broken{{}, [](ConfigurationView, ModelResult) { throw std::runtime_error("injected failure"); }};
    int            started = 0;
    bool           caught  = false;
    GroupEvaluator evaluator;
    const int      index = evaluator.add_model("broken", broken, layout);
    ProbeSolver    solver([&](int id) {
        ++started;
        if (id != 0) { return; }
        Array position{1};
        Array energy(1);
        try {
            evaluator.evaluate(index, position, {}, {energy, {}, {}, {}, {}});
        } catch (const std::runtime_error&) { caught = true; }
    });
    const bool     ok = TrajectoryExecutor::execute(groups, 1, evaluator, solver);
    return !ok && started == (groups.is_leader() ? 1 : 0) && caught == (groups.is_leader() && groups.group() == 0);
}

}  // namespace

bool check_evaluation(const psiqmd::pimd::TrajectoryGroups& groups, int beads, int trajectories, int expected_local) {
    using namespace psiqmd::pimd;
    const EvaluationLayout layout{
        2, 2, true, {true, true, true, true}
    };
    int       calls = 0;
    int       runs  = 0;
    TestModel potential{
        {2, true, true, true},
        [&](ConfigurationView input, ModelResult output) {
            ++calls;
            tag_outputs(input, output);
         }
    };
    int            reference_calls = 0;
    TestModel      reference{{}, [&](ConfigurationView input, ModelResult result) {
                            ++reference_calls;
                            require(input.cell.empty() && result.gradient.empty() && result.hessian.empty() &&
                                        result.virial.empty() && result.cell_derivative.empty(),
                                    "primary layout leaked");
                            result.energy = input.position[0] - input.position[1];
                             }};
    GroupEvaluator evaluator;
    evaluator.add_model("reference", reference, {2, 2, false, {}});
    evaluator.add_model("primary", potential, layout);
    ProbeSolver solver([&](int id) {
        require(groups.is_leader() && id == groups.group() + runs * groups.groups(), "incorrect leader or trajectory");
        ++runs;
        run_leader(id, beads, layout, evaluator);
    });
    const bool  ok             = TrajectoryExecutor::execute(groups, beads, evaluator, solver);
    int         expected_calls = 0;
    int         expected_runs  = 0;
    for (int id = groups.group(); id < trajectories; id += groups.groups()) {
        expected_calls += expected_local * (2 + id % 3);
        if (groups.is_leader()) { ++expected_runs; }
    }
    int world_size;
    MPI_Comm_size(MPI_COMM_WORLD, &world_size);
    auto restricted                      = potential;
    restricted.support.independent_ranks = false;
    bool           entered               = false;
    GroupEvaluator isolated;
    isolated.add_model("restricted", restricted, layout);
    ProbeSolver probe([&](int) { entered = true; });
    const bool  allowed    = TrajectoryExecutor::execute(groups, beads, isolated, probe);
    const bool  compatible = allowed == (world_size == 1) && entered == (world_size == 1);
    const bool  rejected   = reject_overlap(groups, beads, expected_local);
    const bool  stopped    = caught_failure(groups);
    return ok && compatible && rejected && stopped && calls == expected_calls && reference_calls == expected_calls &&
           runs == expected_runs;
}

bool check_evaluation_errors(const psiqmd::pimd::TrajectoryGroups& groups) {
    using namespace psiqmd::pimd;
    // Six trajectories on four groups. Fail on trajectory 5 while groups 2 and 3 wait.
    const EvaluationLayout layout{1, 1, false, {}};
    bool                   passed = true;
    enum class Fault { worker, nonfinite, invalid_input, before_request, after_request, layout, name, count };
    for (auto fault : {Fault::worker, Fault::nonfinite, Fault::invalid_input, Fault::before_request,
                       Fault::after_request, Fault::layout, Fault::name, Fault::count}) {
        const bool worker_fault  = fault == Fault::worker || fault == Fault::nonfinite;
        bool       injected      = false;
        const auto evaluate_bead = [&](ConfigurationView input, ModelResult output) {
            if (fault == Fault::invalid_input &&
                (input.position[0] == 50 || input.position[0] == std::numeric_limits<Real>::infinity())) {
                passed = false;
            }
            if (worker_fault && input.position[0] == 51) {
                injected = true;
                if (fault == Fault::worker) { throw std::runtime_error("injected worker failure"); }
                output.energy = std::numeric_limits<Real>::quiet_NaN();
                return;
            }
            output.energy = input.position[0];
        };
        TestModel potential{{}, evaluate_bead};
        auto      request = layout;
        if (fault == Fault::layout && groups.group() == 1 && !groups.is_leader()) { request.ndof = 2; }
        const bool     mismatch = fault == Fault::layout || fault == Fault::name || fault == Fault::count;
        const bool     worker   = groups.group() == 1 && !groups.is_leader();
        GroupEvaluator evaluator;
        evaluator.add_model("primary", potential, layout);
        if (fault != Fault::count || !worker) {
            evaluator.add_model(fault == Fault::name && worker ? "secondary" : "reference", potential, request);
        }
        ProbeSolver solver([&](int id) {
            if (mismatch) {
                passed = false;
                return;
            }
            Array      position{10. * id, 10. * id + 1};
            Array      energy(2, -1.);
            const auto refresh =
                evaluator.bind(evaluator.model_index("reference"), position, {}, {energy, {}, {}, {}, {}});
            if (id == 5 && fault == Fault::invalid_input) {
                // A bad coordinate destined for the worker must stop the entire request before dispatch.
                position.back() = std::numeric_limits<Real>::infinity();
                injected        = true;
            }
            if (id == 5 && fault == Fault::before_request) {
                injected = true;
                throw std::runtime_error("early leader exit");
            }
            try {
                refresh();
            } catch (...) {
                passed = passed && energy == Array{-1., -1.};
                throw;
            }
            if (id == 5 && fault == Fault::after_request) {
                injected = true;
                throw std::runtime_error("leader exit after request");
            }
        });
        const bool  ok       = TrajectoryExecutor::execute(groups, 2, evaluator, solver);
        const bool  expected = groups.group() == 1 && !mismatch && groups.is_leader() != worker_fault;
        passed               = passed && !ok && injected == expected;
    }
    return passed;
}
