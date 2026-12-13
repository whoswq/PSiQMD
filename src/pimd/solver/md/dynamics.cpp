#include "solver/md/dynamics.h"

#include <cmath>

namespace psiqmd::pimd {
namespace {

void check_dimensions(std::size_t n, const MdState& state) {
    if (state.particles.position.size() != n || state.particles.momentum.size() != n ||
        state.force.gradient.size() != n || state.force.energy.size() != 1) {
        throw std::invalid_argument("incorrect MD state dimensions");
    }
}

void kick(MdState& state, Real half_dt) {
    auto& p = state.particles.momentum;
    for (std::size_t i = 0; i < p.size(); ++i) { p[i] -= state.force.gradient[i] * half_dt; }
}

void drift(const MdParameters& params, ParticleState& particles) {
    for (std::size_t i = 0; i < params.mass.size(); ++i) {
        particles.position[i] += particles.momentum[i] / params.mass[i] * params.half_dt;
    }
}

// Keep both half drifts even in NVE to preserve opendf single-bead rounding.
template <bool thermostatted>
void step(const MdParameters& params, MdState& state, MdWorkspace& work, const MdRefresh& refresh, RandomEngine& rng,
          StepInfo info) {
    if (params.bath.has_value() != thermostatted) {
        throw std::invalid_argument("thermostat and MD integrator disagree");
    }
    check_dimensions(params.mass.size(), state);
    kick(state, params.half_dt);
    drift(params, state.particles);
    if constexpr (thermostatted) { params.bath->apply(state.particles.momentum, rng); }
    drift(params, state.particles);
    refresh(state, work, info);
    check_dimensions(params.mass.size(), state);
    kick(state, params.half_dt);
}

}  // namespace

MdParameters::MdParameters(Array masses, Real dt, std::optional<LangevinInput> thermostat)
    : mass(std::move(masses)),
      half_dt(.5 * dt),
      bath(thermostat ? std::optional<Langevin>(std::in_place, mass, dt, *thermostat) : std::nullopt) {
    if (!(half_dt > 0 && std::isfinite(dt)) || mass.empty()) {
        throw std::invalid_argument("MD requires positive finite dt and nonempty masses");
    }
    for (Real m : mass) {
        if (!(m > 0 && std::isfinite(m))) { throw std::invalid_argument("MD requires positive finite masses"); }
    }
}

void velocity_verlet(const MdParameters& params, MdState& state, MdWorkspace& work, const MdRefresh& refresh,
                     RandomEngine& rng, StepInfo info) {
    step<false>(params, state, work, refresh, rng, info);
}

void baoab(const MdParameters& params, MdState& state, MdWorkspace& work, const MdRefresh& refresh, RandomEngine& rng,
           StepInfo info) {
    step<true>(params, state, work, refresh, rng, info);
}

Real kinetic_energy(const MdParameters& params, const MdState& state) {
    check_dimensions(params.mass.size(), state);
    Real        value = 0;
    const auto& p     = state.particles.momentum;
    for (std::size_t i = 0; i < p.size(); ++i) { value += .5 * p[i] * p[i] / params.mass[i]; }
    return value;
}

void validate_md_state(std::size_t ndof, const MdState& state) {
    check_dimensions(ndof, state);
    for (const auto* field :
         {&state.particles.position, &state.particles.momentum, &state.force.gradient, &state.force.energy}) {
        for (Real value : *field) {
            if (!std::isfinite(value)) { throw std::invalid_argument("nonfinite MD state"); }
        }
    }
}
}  // namespace psiqmd::pimd
