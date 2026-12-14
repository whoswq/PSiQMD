// Run each layout through the real worker service. Only test doubles assign numeric tags.
#include <algorithm>
#include <functional>
#include <limits>
#include <stdexcept>
#include <string_view>

#include "cpprun/Simulation.h"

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
    int                                                 resets     = 0;
    int                                                 fail_reset = 0;
    void                                                reset_evaluation_cache() override {
        if (++resets == fail_reset) { throw std::runtime_error("injected cache reset failure"); }
    }
    TestModel(ModelCapabilities caps, std::function<void(ConfigurationView, ModelResult)> operation)
        : support(caps), compute(std::move(operation)) {}
    ModelCapabilities capabilities() const override { return support; }
    void              evaluate(ConfigurationView input, ModelResult output) override { compute(input, output); }
};

class ProbeSolver final : public AbstractSolver {
   public:
    using AbstractSolver::register_evaluation;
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
void run_leader(int trajectory, int beads, EvaluationLayout layout, Evaluation& primary, Evaluation& reference) {
    Array             reference_energy(beads);
    Array             position(2 * beads);  // [B,2] tagged coordinates
    Array             cell{2, 0, 0, 1};     // [2,2] shared cell, changed between requests
    EvaluationBuffers result(layout, beads);
    primary.bind(position, cell, result.view());
    reference.bind(position, {}, {reference_energy, {}, {}, {}, {}});
    for (int step = 0; step < 2 + trajectory % 3; ++step) {
        cell[3] = 1 + step;
        for (int bead = 0; bead < beads; ++bead) {
            position[2 * bead]     = 1000 * trajectory + 100 * step;
            position[2 * bead + 1] = bead;
        }
        primary.evaluate();
        reference.evaluate();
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
    primary.unbind();
    reference.unbind();
}

// A leader must reject aliasing before dispatch, even after a successful request.
bool reject_overlap(const TrajectoryGroups& groups, int beads, int expected_local) {
    const EvaluationLayout layout{1, 1, false, {}};
    int                    calls      = 0;
    const auto             count_call = [&](ConfigurationView, ModelResult result) {
        ++calls;
        result.energy = 2;
    };
    TestModel  model{{}, count_call};
    Evaluation evaluation(model, layout, beads);

    bool        rejected = false;
    ProbeSolver solver([&](int) {
        Array position(beads, 1);
        Array energy(beads);
        evaluation.evaluate(position, {}, {energy, {}, {}, {}, {}});
        try {
            evaluation.evaluate(position, {}, {position, {}, {}, {}, {}});
        } catch (const std::invalid_argument& error) {
            rejected =
                std::string_view(error.what()).find("overlap") != std::string_view::npos && position == Array(beads, 1);
        }
    });
    solver.register_evaluation("primary", evaluation);
    const bool ok = Simulation::run_trajectories(groups, solver);
    return !ok && rejected == groups.is_leader() && calls == expected_local;
}

// A callback that catches the request error must not turn the batch into a success.
// Exercise this even with one rank, where no worker can report the error on its behalf.
bool caught_failure(const TrajectoryGroups& groups) {
    const EvaluationLayout layout{1, 1, false, {}};
    TestModel   broken{{}, [](ConfigurationView, ModelResult) { throw std::runtime_error("injected failure"); }};
    int         started = 0;
    bool        caught  = false;
    Evaluation  evaluation(broken, layout);
    Evaluation  another(broken, layout);
    ProbeSolver solver([&](int id) {
        ++started;
        if (id != 0) { return; }
        Array position{1};
        Array energy(1);
        try {
            evaluation.evaluate(position, {}, {energy, {}, {}, {}, {}});
        } catch (const std::runtime_error&) {
            try {
                another.evaluate(position, {}, {energy, {}, {}, {}, {}});
            } catch (const std::logic_error&) { caught = true; }
        }
    });
    solver.register_evaluation("broken", evaluation);
    solver.register_evaluation("other", another);
    const bool ok = Simulation::run_trajectories(groups, solver);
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
    int         reference_calls = 0;
    TestModel   reference{{}, [&](ConfigurationView input, ModelResult result) {
                            ++reference_calls;
                            require(input.cell.empty() && result.gradient.empty() && result.hessian.empty() &&
                                        result.virial.empty() && result.cell_derivative.empty(),
                                    "primary layout leaked");
                            result.energy = input.position[0] - input.position[1];
                          }};
    Evaluation  secondary(reference, {2, 2, false, {}}, beads);
    Evaluation  primary(potential, layout, beads);
    Evaluation  late(potential, layout, beads);
    ProbeSolver solver([&](int id) {
        require(groups.is_leader() && id == groups.group() + runs * groups.groups(), "incorrect leader or trajectory");
        bool frozen = false;
        try {
            solver.register_evaluation("late", late);
        } catch (const std::logic_error&) { frozen = true; }
        require(frozen, "late registration accepted");
        ++runs;
        run_leader(id, beads, layout, primary, secondary);
    });
    solver.register_evaluation("reference", secondary);
    bool duplicate = false;
    try {
        solver.register_evaluation("reference", primary);
    } catch (const std::invalid_argument&) { duplicate = true; }
    solver.register_evaluation("primary", primary);
    const bool ok             = Simulation::run_trajectories(groups, solver);
    int        expected_calls = 0;
    int        expected_runs  = 0;
    int        active_batches = 0;
    for (int id = groups.group(); id < trajectories; id += groups.groups()) {
        ++active_batches;
        expected_calls += expected_local * (2 + id % 3);
        if (groups.is_leader()) { ++expected_runs; }
    }
    int world_size;
    MPI_Comm_size(MPI_COMM_WORLD, &world_size);
    auto restricted                      = potential;
    restricted.support.independent_ranks = false;
    bool        entered                  = false;
    Evaluation  isolated(restricted, layout, beads);
    ProbeSolver probe([&](int) { entered = true; });
    probe.register_evaluation("restricted", isolated);
    const bool  allowed    = Simulation::run_trajectories(groups, probe);
    const bool  compatible = allowed == (world_size == 1) && entered == (world_size == 1);
    const bool  rejected   = reject_overlap(groups, beads, expected_local);
    const bool  stopped    = caught_failure(groups);
    Evaluation  empty(potential, layout, 0);
    ProbeSolver invalid([&](int) { throw std::runtime_error("invalid request reached solver"); });
    invalid.register_evaluation("empty", empty);
    const bool invalid_ok = Simulation::run_trajectories(groups, invalid);
    return !invalid_ok && reference.resets == active_batches && potential.resets == active_batches && ok && duplicate &&
           compatible && rejected && stopped && calls == expected_calls && reference_calls == expected_calls &&
           runs == expected_runs;
}

bool check_evaluation_errors(const psiqmd::pimd::TrajectoryGroups& groups) {
    using namespace psiqmd::pimd;
    // Six trajectories on four groups. Fail on trajectory 5 while groups 2 and 3 wait.
    const EvaluationLayout layout{1, 1, false, {}};
    // Reject a 2.5 billion element Hessian before allocating the first local buffer.
    TestModel              large{{2}, tag_outputs};
    const EvaluationLayout large_layout{
        50000, 1, false, {false, true}
    };
    Evaluation  huge(large, large_layout);
    bool        started = false;
    ProbeSolver oversize([&](int) { started = true; });
    oversize.register_evaluation("overflow", huge);
    bool passed = !Simulation::run_trajectories(groups, oversize) && !started;

    TestModel cached{{}, tag_outputs};
    if (groups.group() == 1 && !groups.is_leader()) { cached.fail_reset = 2; }
    Evaluation  cache(cached, layout);
    int         runs = 0;
    ProbeSolver reset([&](int) { ++runs; });
    reset.register_evaluation("cache", cache);
    const bool reset_ok = Simulation::run_trajectories(groups, reset);
    passed              = passed && !reset_ok && runs == (groups.is_leader() ? (groups.group() == 0 ? 2 : 1) : 0);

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
        const bool  mismatch = fault == Fault::layout || fault == Fault::name || fault == Fault::count;
        const bool  worker   = groups.group() == 1 && !groups.is_leader();
        Evaluation  primary(potential, layout, 2);
        Evaluation  reference(potential, request, 2);
        ProbeSolver solver([&](int id) {
            if (mismatch) {
                passed = false;
                return;
            }
            Array position{10. * id, 10. * id + 1};
            Array energy(2, -1.);
            reference.bind(position, {}, {energy, {}, {}, {}, {}});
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
                reference.evaluate();
            } catch (...) {
                passed = passed && energy == Array{-1., -1.};
                throw;
            }
            if (id == 5 && fault == Fault::after_request) {
                injected = true;
                throw std::runtime_error("leader exit after request");
            }
        });
        solver.register_evaluation("primary", primary);
        if (fault != Fault::count || !worker) {
            solver.register_evaluation(fault == Fault::name && worker ? "secondary" : "reference", reference);
        }
        const bool ok       = Simulation::run_trajectories(groups, solver);
        const bool expected = groups.group() == 1 && !mismatch && groups.is_leader() != worker_fault;
        passed              = passed && !ok && injected == expected;
    }
    return passed;
}
