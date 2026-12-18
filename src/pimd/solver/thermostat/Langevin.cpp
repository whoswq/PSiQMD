#include "solver/thermostat/Langevin.h"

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
    if (!bath.interval) { throw std::invalid_argument("Langevin interval must be positive"); }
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
    GaussianBlock draws;
    std::size_t   i = 0;
    for (; momentum.size() - i >= draws.size(); i += draws.size()) {
        gaussian_block(rng, draws);
        for (std::size_t j = 0; j < draws.size(); ++j) {
            momentum[i + j] = decay_ * momentum[i + j] + noise_[i + j] * draws[j];
        }
    }
    for (; i < momentum.size(); ++i) { momentum[i] = decay_ * momentum[i] + noise_[i] * gaussian(rng); }
}

Step bath_interval(const input::Json& section, const char* key) {
    const auto period = section.contains("interval") ? input::integer(section.at("interval"), key) : 1;
    if (!period) { throw std::invalid_argument(std::string(key) + " must be positive"); }
    return period;
}

LangevinInput read_langevin(const input::Json& section, BathSchedule schedule) {
    Step period = 1;
    if (schedule == BathSchedule::Configurable) {
        period = bath_interval(section, "thermostat.interval");
        input::fields(section, "thermostat", {"type", "temperature", "gamma", "interval"});
    } else {
        input::fields(section, "thermostat", {"type", "temperature", "gamma"});
    }
    if (section.at("type") != "langevin") { throw std::invalid_argument("expected thermostat.type langevin"); }
    return {input::quantity(section.at("temperature"), "thermostat.temperature", units::Quantity::temperature),
            input::quantity(section.at("gamma"), "thermostat.gamma", units::Quantity::friction), period};
}

input::Json encode_langevin(LangevinInput bath, BathSchedule schedule) {
    input::Json result = {
        {"type",        "langevin"      },
        {"temperature", bath.temperature},
        {"gamma",       bath.gamma      }
    };
    if (schedule == BathSchedule::Configurable) { result["interval"] = bath.interval; }
    return result;
}

}  // namespace psiqmd::pimd
