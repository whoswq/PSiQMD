#include "core/math/random.h"

#include <algorithm>
#include <cmath>
#include <sstream>

namespace psiqmd::pimd {

Real uniform_open(RandomEngine& engine) {
    static_assert(RandomEngine::min() == 0 && RandomEngine::max() == 0xffffffffULL);
    return (static_cast<Real>(engine()) + .5) / 4294967296.;
}

Real gaussian(RandomEngine& engine) {
    const Real radius = std::sqrt(-2.0 * std::log(uniform_open(engine)));
    const Real phase  = 6.283185307179586476925286766559 * uniform_open(engine);
    return radius * std::cos(phase);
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
