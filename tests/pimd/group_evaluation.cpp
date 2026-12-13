// Run each layout through the real worker service. Only test doubles assign numeric tags.
#include <algorithm>
#include <limits>
#include <stdexcept>
#include <string_view>

#include "core/control/trajectory.h"
#include "core/evaluation/group.h"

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

void tag_outputs(ConfigurationView input, PotentialResult result) {
    const auto tag = input.position[0] + input.position[1] + input.cell[3];
    result.energy  = tag;
    std::fill(result.gradient.begin(), result.gradient.end(), tag + 10);
    std::fill(result.hessian.begin(), result.hessian.end(), tag + 20);
    std::fill(result.virial.begin(), result.virial.end(), tag + 30);
    std::fill(result.cell_derivative.begin(), result.cell_derivative.end(), tag + 40);
}

// Independently advancing leaders issue different numbers of requests per trajectory.
void run_leader(int trajectory, int beads, EvaluationLayout layout, const EvaluateBeads& evaluate) {
    RunState run(0xfedcba9876543210ULL, trajectory);
    verify_stream(trajectory, run.rng);
    Array             position(2 * beads);  // [B,2] tagged coordinates
    Array             cell{2, 0, 0, 1};     // [2,2] shared cell, changed between requests
    EvaluationBuffers result(layout, beads);
    const auto        refresh = evaluate.bind(position, cell, result.view());
    Schedule          schedule;
    schedule.nstep = 2 + trajectory % 3;
    Operations operations;
    operations.advance = [&](StepInfo info) {
        const int step = static_cast<int>(info.step - 1);
        cell[3]        = 1 + step;
        for (int bead = 0; bead < beads; ++bead) {
            position[2 * bead]     = 1000 * trajectory + 100 * step;
            position[2 * bead + 1] = bead;
        }
        refresh();
        for (int bead = 0; bead < beads; ++bead) {
            const int tag = 1000 * trajectory + 101 * step + bead + 1;
            require(result.energy[bead] == tag, "wrong energy or bead order");
            for (int i = 0; i < 2; ++i) { require(result.gradient[2 * bead + i] == tag + 10, "wrong gradient"); }
            for (int i = 0; i < 4; ++i) {
                require(result.hessian[4 * bead + i] == tag + 20 && result.virial[4 * bead + i] == tag + 30 &&
                            result.cell_derivative[4 * bead + i] == tag + 40,
                        "wrong second or cell derivative");
            }
        }
    };
    run_trajectory(schedule, run, operations);
}

// A leader must reject aliasing before dispatch, even after a successful request.
bool reject_overlap(const TrajectoryGroups& groups, int beads, int expected_local) {
    const EvaluationLayout layout{1, 1, false, {}};
    int                    calls      = 0;
    const auto             count_call = [&](ConfigurationView, PotentialResult result) {
        ++calls;
        result.energy = 2;
    };
    const Potential model{{}, count_call};

    bool       rejected = false;
    const bool ok       = run_trajectories(groups, beads, layout, model, [&](int, const EvaluateBeads& evaluate) {
        Array position(beads, 1);
        Array energy(beads);
        evaluate(position, {}, {energy, {}, {}, {}, {}});
        try {
            evaluate(position, {}, {position, {}, {}, {}, {}});
        } catch (const std::invalid_argument& error) {
            rejected =
                std::string_view(error.what()).find("overlap") != std::string_view::npos && position == Array(beads, 1);
        }
    });
    return !ok && rejected == groups.is_leader() && calls == expected_local;
}

// A callback that catches the request error must not turn the batch into a success.
// Exercise this even with one rank, where no worker can report the error on its behalf.
bool caught_failure(const TrajectoryGroups& groups) {
    const EvaluationLayout layout{1, 1, false, {}};
    const Potential broken{{},
                           [](ConfigurationView, PotentialResult) { throw std::runtime_error("injected failure"); }};
    int             started = 0;
    bool            caught  = false;
    const bool      ok      = run_trajectories(groups, 1, layout, broken, [&](int id, const EvaluateBeads& evaluate) {
        ++started;
        if (id != 0) { return; }
        Array position{1};
        Array energy(1);
        try {
            evaluate(position, {}, {energy, {}, {}, {}, {}});
        } catch (const std::runtime_error&) { caught = true; }
    });
    return !ok && started == (groups.is_leader() ? 1 : 0) && caught == (groups.is_leader() && groups.group() == 0);
}

}  // namespace

bool check_evaluation(const psiqmd::pimd::TrajectoryGroups& groups, int beads, int trajectories, int expected_local) {
    using namespace psiqmd::pimd;
    const EvaluationLayout layout{
        2, 2, true, {true, true, true, true}
    };
    int             calls = 0;
    int             runs  = 0;
    const Potential potential{
        {2, true, true, true},
        [&](ConfigurationView input, PotentialResult output) {
            ++calls;
            tag_outputs(input, output);
         }
    };
    const bool ok = run_trajectories(groups, beads, layout, potential, [&](int id, const EvaluateBeads& evaluate) {
        require(groups.is_leader() && id == groups.group() + runs * groups.groups(), "incorrect leader or trajectory");
        ++runs;
        run_leader(id, beads, layout, evaluate);
    });
    int        expected_calls = 0;
    int        expected_runs  = 0;
    for (int id = groups.group(); id < trajectories; id += groups.groups()) {
        expected_calls += expected_local * (2 + id % 3);
        if (groups.is_leader()) { ++expected_runs; }
    }
    int world_size;
    MPI_Comm_size(MPI_COMM_WORLD, &world_size);
    auto restricted                           = potential;
    restricted.capabilities.independent_ranks = false;
    bool       entered                        = false;
    const bool allowed =
        run_trajectories(groups, beads, layout, restricted, [&](int, const EvaluateBeads&) { entered = true; });
    const bool compatible = allowed == (world_size == 1) && entered == (world_size == 1);
    const bool rejected   = reject_overlap(groups, beads, expected_local);
    const bool stopped    = caught_failure(groups);
    return ok && compatible && rejected && stopped && calls == expected_calls && runs == expected_runs;
}

bool check_evaluation_errors(const psiqmd::pimd::TrajectoryGroups& groups) {
    using namespace psiqmd::pimd;
    // Six trajectories on four groups. Fail on trajectory 5 while groups 2 and 3 wait.
    const EvaluationLayout layout{1, 1, false, {}};
    bool                   passed = true;
    enum class Fault { worker, nonfinite, invalid_input, before_request, after_request, layout };
    for (auto fault : {Fault::worker, Fault::nonfinite, Fault::invalid_input, Fault::before_request,
                       Fault::after_request, Fault::layout}) {
        const bool worker_fault  = fault == Fault::worker || fault == Fault::nonfinite;
        bool       injected      = false;
        const auto evaluate_bead = [&](ConfigurationView input, PotentialResult output) {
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
        const Potential potential{{}, evaluate_bead};
        auto            request = layout;
        if (fault == Fault::layout && groups.group() == 1 && !groups.is_leader()) { request.ndof = 2; }
        const bool ok = run_trajectories(groups, 2, request, potential, [&](int id, const EvaluateBeads& evaluate) {
            if (fault == Fault::layout) {
                passed = false;
                return;
            }
            Array      position{10. * id, 10. * id + 1};
            Array      energy(2, -1.);
            const auto refresh = evaluate.bind(position, {}, {energy, {}, {}, {}, {}});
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
        const bool expected = groups.group() == 1 && fault != Fault::layout && groups.is_leader() != worker_fault;
        passed              = passed && !ok && injected == expected;
    }
    return passed;
}
