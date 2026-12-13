// Progress of a single global trajectory on its leader, including committed output.
#pragma once

#include <optional>

#include "core/math/random.h"
#include "core/types/scalar.h"

namespace psiqmd::pimd {

// Counts of published rows. An absent last step distinguishes an empty series from step zero.
struct OutputProgress {
    std::uint64_t       samples = 0;
    std::optional<Step> last_sample;
    std::uint64_t       frames = 0;
    std::optional<Step> last_frame;
};

// Only a committed boundary can be saved. A failed object must be discarded.
enum class Phase { initial, updating, committed, failed };

// Trajectory identity, stream and progress. Physical variables belong to the method.
struct RunState {
    RunState(std::uint64_t seed, std::uint64_t id)
        : run_seed(seed), trajectory_id(id), rng(make_random_engine(seed, id)) {}

    std::uint64_t  run_seed;
    std::uint64_t  trajectory_id;
    Step           next_step = 1;
    RandomEngine   rng;
    OutputProgress output;
    Phase          phase = Phase::initial;
};

// State is the method's complete owning payload, including any extended variables,
// stage-specific forces, cached random draws and statistics required for continuation.
template <class State>
struct Trajectory {
    RunState run;
    State    state;
};

}  // namespace psiqmd::pimd
