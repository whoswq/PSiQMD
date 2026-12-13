// Complete method-specific updates, bound once during setup. No scheduler, IO or MPI.
#pragma once

#include <functional>
#include <stdexcept>
#include <type_traits>
#include <utility>

#include "core/state/run_state.h"

namespace psiqmd::pimd {

// Each method composes its own accepted state (including any force frame) and reusable scratch.
// The update chooses every substep and refresh point. Refresh may bind an action and evaluator.
template <class State, class Workspace>
using ForceUpdate = std::function<void(State&, Workspace&, StepInfo)>;

template <class Parameters, class State, class Workspace>
using Advance = void (*)(const Parameters&, State&, Workspace&, const ForceUpdate<State, Workspace>&, RandomEngine&,
                         StepInfo);

enum class Decision { accept, reject };

// The solver prepares all coupled fields in separate scratch, including cache validity.
// Rejection retains consumed draws. An exception is a computation failure and propagates.
template <class State, class Propose>
Decision attempt_trial(State& accepted, State& trial, RandomEngine& rng, Propose&& propose) {
    static_assert(std::is_nothrow_swappable_v<State>, "coupled state commit must not throw");
    if (&accepted == &trial) { throw std::invalid_argument("trial and accepted state must be distinct"); }
    const Decision decision = propose(std::as_const(accepted), trial, rng);
    if (decision == Decision::accept) {
        using std::swap;
        swap(accepted, trial);
    }
    return decision;
}

}  // namespace psiqmd::pimd
