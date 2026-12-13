// Commit a coupled Monte Carlo move only on acceptance.
#pragma once

#include <stdexcept>
#include <type_traits>
#include <utility>

#include "core/math/random.h"

namespace psiqmd::pimd {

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
