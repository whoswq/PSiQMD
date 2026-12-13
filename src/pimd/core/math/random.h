// Trajectory-owned streams. Neither process identity nor batch order enters the seed.
#pragma once

#include <cstdint>
#include <random>

namespace psiqmd::pimd {

using RandomEngine = std::mt19937;

// Preserve the four-word order of opendf 4844e5b, utils/random_utils.cpp.
// Any distribution caching draws must live in the method's saved state.
inline RandomEngine make_random_engine(std::uint64_t seed, std::uint64_t trajectory_id) {
    std::seed_seq words{static_cast<std::uint32_t>(seed), static_cast<std::uint32_t>(seed >> 32),
                        static_cast<std::uint32_t>(trajectory_id), static_cast<std::uint32_t>(trajectory_id >> 32)};
    return RandomEngine(words);
}

}  // namespace psiqmd::pimd
