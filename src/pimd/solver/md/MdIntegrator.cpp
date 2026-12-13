#include "solver/md/MdIntegrator.h"

#include <cmath>

namespace psiqmd::pimd {

namespace {

void kick(MdState& state, Real half_dt) {
    auto& p = state.particles.momentum;
    for (std::size_t i = 0; i < p.size(); ++i) { p[i] -= state.force.gradient[i] * half_dt; }
}

void drift(const MdParameters& params, ParticleState& particles) {
    for (std::size_t i = 0; i < params.mass.size(); ++i) {
        particles.position[i] += particles.momentum[i] / params.mass[i] * params.half_dt;
    }
}

}  // namespace

MdParameters::MdParameters(ConstView masses, Real time_step, const std::string& method,
                           std::optional<LangevinInput> thermostat_input)
    : mass(masses),
      dt(time_step),
      half_dt(.5 * time_step),
      integrator(method),
      thermostat(thermostat_input),
      bath(thermostat ? std::optional<Langevin>(std::in_place, mass, dt, *thermostat) : std::nullopt) {
    if (integrator != "velocity_verlet" && integrator != "BAOAB") {
        throw std::invalid_argument("unsupported solver.integrator " + integrator);
    }
    if ((integrator == "BAOAB") != thermostat.has_value()) {
        throw std::invalid_argument("BAOAB requires a Langevin thermostat and velocity_verlet requires no thermostat");
    }
    if (!(half_dt > 0 && std::isfinite(dt)) || mass.empty()) {
        throw std::invalid_argument("MD requires positive finite dt and nonempty masses");
    }
    for (Real m : mass) {
        if (!(m > 0 && std::isfinite(m))) { throw std::invalid_argument("MD requires positive finite masses"); }
    }
}

void integrate_md_step(const MdParameters& params, MdTrajectory& trajectory, const std::function<void()>& refresh) {
    auto& state = trajectory.state;

    // Half kick with the initial gradient. Keep the two half drifts for opendf rounding in NVE.
    kick(state, params.half_dt);
    drift(params, state.particles);

    // BAOAB thermostats the midpoint momentum. Verlet leaves it unchanged.
    if (params.bath) { params.bath->apply(state.particles.momentum, trajectory.run.rng); }
    drift(params, state.particles);

    // Recompute U and its gradient at the endpoint before the second half kick.
    refresh();
    kick(state, params.half_dt);
}

Real kinetic_energy(const MdParameters& params, const MdState& state) {
    Real        value = 0;
    const auto& p     = state.particles.momentum;
    for (std::size_t i = 0; i < p.size(); ++i) { value += .5 * p[i] * p[i] / params.mass[i]; }
    return value;
}

void validate_md_state(std::size_t n, const MdState& state) {
    if (state.particles.position.size() != n || state.particles.momentum.size() != n ||
        state.force.gradient.size() != n || state.force.energy.size() != 1) {
        throw std::invalid_argument("incorrect MD state dimensions");
    }
    validate_md_values(state);
}

void validate_md_values(const MdState& state) {
    for (const auto* field :
         {&state.particles.position, &state.particles.momentum, &state.force.gradient, &state.force.energy}) {
        for (Real value : *field) {
            if (!std::isfinite(value)) { throw std::invalid_argument("nonfinite MD state"); }
        }
    }
}
}  // namespace psiqmd::pimd
