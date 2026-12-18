// Trajectory-owned streams. Neither process identity nor batch order enters the seed.
#pragma once

#include <array>
#include <cstdint>
#include <random>

#include "core/types/scalar.h"

namespace psiqmd::pimd {

using RandomEngine = std::mt19937;

// Preserve the four-word order of opendf 4844e5b, utils/random_utils.cpp.
// Any distribution caching draws must live in the method's saved state.
inline RandomEngine make_random_engine(std::uint64_t seed, std::uint64_t trajectory_id) {
    std::seed_seq words{static_cast<std::uint32_t>(seed), static_cast<std::uint32_t>(seed >> 32),
                        static_cast<std::uint32_t>(trajectory_id), static_cast<std::uint32_t>(trajectory_id >> 32)};
    return RandomEngine(words);
}

// One word for an open uniform, two for each scalar normal, no cached partner.
Real uniform_open(RandomEngine& engine);
Real gaussian(RandomEngine& engine);

/// Exactly 64 consecutive scalar draws. No unused words or cached partners.
using GaussianBlock = std::array<Real, 64>;
void gaussian_block(RandomEngine& engine, GaussianBlock& draws);

// MT state followed by the cursor, as in opendf on libstdc++.
using RandomWords = std::array<std::uint32_t, RandomEngine::state_size + 1>;
RandomWords  serialize_engine(const RandomEngine& engine);
RandomEngine deserialize_engine(const RandomWords& words);

}  // namespace psiqmd::pimd
