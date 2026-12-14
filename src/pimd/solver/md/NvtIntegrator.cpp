#include "solver/md/NvtIntegrator.h"

#include <stdexcept>

namespace psiqmd::pimd {

namespace {

void kick(MdState& state, Real half_dt) {
    auto& p = state.particles.momentum;
    for (std::size_t i = 0; i < p.size(); ++i) { p[i] -= state.force.gradient[i] * half_dt; }
}

void drift(ParticleState& particles, ConstView mass, Real duration) {
    for (std::size_t i = 0; i < mass.size(); ++i) {
        particles.position[i] += particles.momentum[i] / mass[i] * duration;
    }
}

// One-bead splittings from opendf b82a6df5, pimd_dynamics.cpp. Spring kicks vanish.
void baoab(const MdParameters& params, MdTrajectory& trajectory, const std::function<void()>& refresh) {
    auto& state = trajectory.state;
    kick(state, params.half_dt);
    drift(state.particles, params.mass, params.half_dt);
    params.bath->apply(state.particles.momentum, trajectory.run.rng);
    drift(state.particles, params.mass, params.half_dt);
    refresh();
    kick(state, params.half_dt);
}

void obabo(const MdParameters& params, MdTrajectory& trajectory, const std::function<void()>& refresh) {
    auto& state = trajectory.state;
    params.bath->apply(state.particles.momentum, trajectory.run.rng);
    kick(state, params.half_dt);
    drift(state.particles, params.mass, params.dt);
    refresh();
    kick(state, params.half_dt);
    // Complete this bath before sampling or saving the engine at the step boundary.
    params.bath->apply(state.particles.momentum, trajectory.run.rng);
}

}  // namespace

const MdParameters::NvtSplit& select_nvt_split(const std::string& name) {
    static constexpr MdParameters::NvtSplit methods[] = {
        {"BAOAB", 1,  baoab},
        {"OBABO", .5, obabo}
    };
    for (const auto& method : methods) {
        if (name == method.name) { return method; }
    }
    throw std::invalid_argument("unsupported solver.integrator " + name + " for fixed-cell MD");
}

void integrate_nve_step(const MdParameters& params, MdState& state, const std::function<void()>& refresh) {
    if (params.bath) { throw std::invalid_argument("NVE requires bath-free MD parameters"); }

    // Keep the two half drifts for the one-bead opendf rounding order.
    kick(state, params.half_dt);
    drift(state.particles, params.mass, params.half_dt);
    drift(state.particles, params.mass, params.half_dt);
    refresh();
    kick(state, params.half_dt);
}

void integrate_nvt_step(const MdParameters& params, MdTrajectory& trajectory, const std::function<void()>& refresh) {
    if (!params.nvt_split) { throw std::invalid_argument("NVT requires a fixed cell and a particle bath"); }
    params.nvt_split->advance(params, trajectory, refresh);
}

}  // namespace psiqmd::pimd
