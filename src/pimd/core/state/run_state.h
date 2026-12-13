// Progress of a single global trajectory on its leader, including committed output.
#pragma once

#include <optional>

#include "core/math/random.h"
#include "core/types/scalar.h"

namespace psiqmd::pimd {

struct StepInfo {
    std::uint64_t trajectory_id;
    Step          step;  // zero at preparation, then one-based for completed updates
};

struct OutputProgress {
    std::uint64_t       samples = 0;
    std::optional<Step> last_sample;
    std::uint64_t       frames = 0;
    std::optional<Step> last_frame;
};

// Only a committed boundary can be saved or resumed. A failed object must be discarded.
enum class Phase { initial, updating, committed, failed };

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

}  // namespace psiqmd::pimd
