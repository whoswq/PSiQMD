// Storage, lifetime, invalidation and coupled trial commit with tagged values only.
#include <algorithm>
#include <limits>
#include <type_traits>

#include "../check.h"
#include "FixtureState.h"
#include "core/control/TrialMove.h"
#include "core/state/System.h"
#include "solver/pathintegral/PimdSolverState.h"

namespace {
using namespace psiqmd::pimd;
using psiqmd::pimd::pathintegral::PathIntegralState;

template <class Frame, class = void>
constexpr bool can_borrow_gradient = false;
template <class Frame>
constexpr bool can_borrow_gradient<Frame, std::void_t<decltype(std::declval<Frame>().integration_gradient())>> = true;

void views_and_owners() {
    static_assert(can_borrow_gradient<const ForceFrame&> && !can_borrow_gradient<ForceFrame&&>);
    static_assert(!std::is_constructible_v<View, const Array&>);
    static_assert(std::is_same_v<View, tcb::span<Real>>);
    static_assert(std::is_same_v<ConstView, tcb::span<const Real>>);
    static_assert(!std::is_constructible_v<View, Array&&>);
    static_assert(!std::is_convertible_v<ConstView, View>);
    static_assert(std::is_convertible_v<View, ConstView>);

    ParticleState particles(4);
    check(particles.position.size() == 4 && particles.momentum.size() == 4, "classical storage");
    PathIntegralState polymer(3, 4);
    check(polymer.q.size() == 12 && polymer.p.size() == 12, "propagation storage");
    View      q      = polymer.q;
    ConstView beads  = q;
    auto      second = q.subspan(4, 4);
    second[2]        = 8;
    check(beads[6] == 8 && second.data() == polymer.q.data() + 4 && polymer.p[6] == 0, "bead-major layout");
    const auto copy = polymer;
    polymer.q[6]    = 3;
    check(copy.q[6] == 8, "deep ownership");
    check(beads.subspan(8, 4).back() == 0 && beads.subspan(12).empty() && View{}.subspan(0, 0).empty(),
          "last bead and empty slices");

    const auto maximum = std::numeric_limits<std::size_t>::max();
    reject("positive", [] { PathIntegralState(0, 4); });
    reject<std::overflow_error>("shape", [&] { PathIntegralState(maximum, 3); });
    reject<std::overflow_error>("shape", [&] { ForceFrame(maximum, 2); });
}

void system_and_initial() {
    System system{
        2, {2, 2, 3, 3},
         {"A", "B"},
         {{0, 1}}
    };
    InitialConfiguration initial{
        {1, 2, 3, 4},
        {},
        {1, 0, 0, 1}
    };
    initial.validate(system);
    reject("position", [&] { initial.validate(system, 2); });
    initial.momentum = {0};
    reject("momentum", [&] { initial.validate(system); });
    initial.momentum.clear();
    initial.cell.resize(3);
    reject("cell", [&] { initial.validate(system); });
    system.bonds = {
        {0, 2}
    };
    reject("bonds", [&] { system.validate(); });
    system.bonds.clear();
    system.atomic_numbers = {6};
    reject("atomic_numbers", [&] { system.validate(); });
    system.atomic_numbers.clear();
    system.atom_types.pop_back();
    reject("atom_types", [&] { system.validate(); });
    system.physical_mass[0] = std::numeric_limits<Real>::infinity();
    reject("physical_mass", [&] { system.validate(); });
    system.dimension = 0;
    reject("dimension", [&] { system.validate(); });
}

void force_stages() {
    ForceFrame frame(2, 2);
    reject<std::logic_error>("refresh", [&] { frame.physical(); });
    frame.update_position([](View position) { std::fill(position.begin(), position.end(), 1); });
    const auto evaluate = [](ConstView position, View energy, View gradient) {
        check(energy.size() == 2 && position.size() == 4 && gradient.size() == 4, "frame shape");
        std::fill(energy.begin(), energy.end(), 7);
        std::fill(gradient.begin(), gradient.end(), 2);
    };
    frame.evaluate(evaluate);
    const auto correct = [](const PhysicalFrame& raw, View sampling) {
        for (std::size_t i = 0; i < sampling.size(); ++i) { sampling[i] = raw.gradient[i] + 3; }
    };
    frame.update_sampling(correct);
    frame.update_integration([](ConstView sampling, View integration) {
        for (std::size_t i = 0; i < sampling.size(); ++i) { integration[i] = 2 * sampling[i]; }
    });
    check(frame.physical().gradient == Array(4, 2) && frame.sampling_gradient()[2] == 5 &&
              frame.integration_gradient()[2] == 10,
          "corrections overwrote raw derivatives");
    const auto saved = frame;
    frame.update_sampling(correct);
    reject<std::logic_error>("refresh", [&] { frame.integration_gradient(); });
    frame.evaluate(evaluate);
    reject<std::logic_error>("refresh", [&] { frame.sampling_gradient(); });

    reject<std::runtime_error>("backend", [&] {
        frame.evaluate([](ConstView, View energy, View) {
            energy[0] = 9;
            throw std::runtime_error("backend failure");
        });
    });
    reject<std::logic_error>("refresh", [&] { frame.physical(); });
    frame.evaluate(evaluate);
    frame.invalidate_evaluation();
    reject<std::logic_error>("refresh", [&] { frame.physical(); });
    frame.evaluate(evaluate);
    frame.invalidate();
    reject<std::logic_error>("refresh", [&] { frame.evaluate(evaluate); });
    check(saved.integration_gradient()[2] == 10 && saved.physical().energy[0] == 7, "saved stage lost");
}

void trials() {
    struct State {
        Array position;
        int   layout;
        bool  valid;
    };
    State accepted{
        {1, 2},
        5, true
    };
    State      scratch{{}, 0, false};
    auto       rng      = make_random_engine(87, 12);
    auto       expected = rng;
    const auto propose  = [](const State& old, State& candidate, RandomEngine& stream) {
        stream();
        candidate = {{7}, old.layout + 1, false};
        return Decision::reject;
    };
    check(attempt_trial(accepted, scratch, rng, propose) == Decision::reject, "rejection result");
    expected();
    check(accepted.position == Array{1, 2} && accepted.layout == 5 && accepted.valid && rng == expected,
          "rejection altered accepted state or undid draw");
    reject("distinct", [&] { attempt_trial(accepted, accepted, rng, propose); });
    reject<std::runtime_error>("failure", [&] {
        attempt_trial(accepted, scratch, rng, [&](const State& old, State& next, RandomEngine& stream) -> Decision {
            propose(old, next, stream);
            throw std::runtime_error("trial evaluation failure");
        });
    });
    check(accepted.layout == 5 && accepted.valid, "failed trial committed");
    const auto decision =
        attempt_trial(accepted, scratch, rng, [&](const State& old, State& next, RandomEngine& stream) {
            propose(old, next, stream);
            return Decision::accept;
        });
    check(decision == Decision::accept && accepted.position == Array{7} && accepted.layout == 6 && !accepted.valid &&
              scratch.layout == 5,
          "coupled commit");
}

}  // namespace

int main() {
    try {
        views_and_owners();
        system_and_initial();
        force_stages();
        trials();
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
