#include "solver/thermostat/langevin.h"

#include <cmath>

namespace psiqmd::pimd {
namespace {

Real inverse_temperature(Real temperature) {
    if (!(temperature > 0 && std::isfinite(temperature) && std::isfinite(1 / temperature))) {
        throw std::invalid_argument("expected positive finite temperature and inverse thermal energy");
    }
    return 1 / temperature;
}

Real thermal_width(Real mass, Real beta) {
    const Real variance = mass / beta;
    if (!(variance > 0 && std::isfinite(variance))) {
        throw std::invalid_argument("invalid Maxwell momentum variance");
    }
    return std::sqrt(variance);
}
}  // namespace

void sample_momenta(ConstView mass, Real temperature, View momentum, RandomEngine& rng) {
    if (momentum.size() != mass.size()) { throw std::invalid_argument("momentum and mass shape mismatch"); }
    const Real beta = inverse_temperature(temperature);
    for (std::size_t i = 0; i < mass.size(); ++i) { momentum[i] = thermal_width(mass[i], beta) * gaussian(rng); }
}

Langevin::Langevin(ConstView mass, Real dt, LangevinInput bath) : noise_(mass.size()) {
    if (!(dt > 0 && std::isfinite(dt) && bath.gamma > 0 && std::isfinite(bath.gamma))) {
        throw std::invalid_argument("Langevin requires positive finite dt and gamma");
    }
    const Real beta  = inverse_temperature(bath.temperature);
    decay_           = std::exp(-bath.gamma * dt);
    const Real scale = std::sqrt(1 - decay_ * decay_);
    if (!scale) { throw std::invalid_argument("Langevin gamma times dt too small for nonzero noise"); }
    for (std::size_t i = 0; i < mass.size(); ++i) { noise_[i] = scale * thermal_width(mass[i], beta); }
}

void Langevin::apply(View momentum, RandomEngine& rng) const {
    if (momentum.size() != noise_.size()) { throw std::invalid_argument("Langevin momentum shape mismatch"); }
    for (std::size_t i = 0; i < momentum.size(); ++i) {
        momentum[i] = decay_ * momentum[i] + noise_[i] * gaussian(rng);
    }
}

}  // namespace psiqmd::pimd
