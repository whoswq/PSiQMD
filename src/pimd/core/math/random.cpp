#include "core/math/random.h"

#include <algorithm>
#include <cmath>
#include <sstream>

namespace psiqmd::pimd {

Real uniform_open(RandomEngine& engine) {
    static_assert(RandomEngine::min() == 0 && RandomEngine::max() == 0xffffffffULL);
    return (static_cast<Real>(engine()) + .5) / 4294967296.;
}

namespace {
Real box_muller(Real u, Real v) {
    const Real radius = std::sqrt(-2.0 * std::log(u));
    const Real phase  = 6.283185307179586476925286766559 * v;
    return radius * std::cos(phase);
}

}  // namespace

Real gaussian(RandomEngine& engine) {
    const Real u = uniform_open(engine);
    return box_muller(u, uniform_open(engine));
}

void gaussian_block(RandomEngine& engine, GaussianBlock& draws) {
    // Separate MT state updates from the independent scalar transforms.
    std::array<Real, 2 * std::tuple_size_v<GaussianBlock>> uniforms;
    for (auto& u : uniforms) { u = uniform_open(engine); }
    for (std::size_t i = 0; i < draws.size(); ++i) { draws[i] = box_muller(uniforms[2 * i], uniforms[2 * i + 1]); }
}

RandomWords serialize_engine(const RandomEngine& engine) {
    std::stringstream stream;
    stream.imbue(std::locale::classic());
    stream << engine;
    RandomWords words;
    for (auto& word : words) {
        if (!(stream >> word)) { throw std::runtime_error("incomplete mt19937 state"); }
    }
    stream >> std::ws;
    if (!stream.eof()) { throw std::runtime_error("unsupported mt19937 state format"); }
    return words;
}

RandomEngine deserialize_engine(const RandomWords& words) {
    if (words.back() > RandomEngine::state_size ||
        std::all_of(words.begin(), words.end() - 1, [](auto word) { return word == 0; })) {
        throw std::invalid_argument("invalid mt19937 state or cursor");
    }
    std::stringstream stream;
    stream.imbue(std::locale::classic());
    for (auto word : words) { stream << word << ' '; }
    RandomEngine restored;
    if (!(stream >> restored)) { throw std::invalid_argument("invalid mt19937 state"); }
    return restored;
}

}  // namespace psiqmd::pimd
