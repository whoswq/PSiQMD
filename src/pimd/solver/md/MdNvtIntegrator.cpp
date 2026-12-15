#include "solver/md/MdNvtIntegrator.h"

#include <stdexcept>

namespace psiqmd::pimd {

namespace {

void kick_particles(MdState& state, Real half_dt) {
    auto& p = state.particles.momentum;
    for (std::size_t i = 0; i < p.size(); ++i) { p[i] -= state.force.gradient[i] * half_dt; }
}

void drift_particles(ParticleState& particles, ConstView mass, Real duration) {
    for (std::size_t i = 0; i < mass.size(); ++i) {
        particles.position[i] += particles.momentum[i] / mass[i] * duration;
    }
}

}  // namespace

Real NvtOperations::dt() const { return params.dt; }

Real NvtOperations::half_dt() const { return params.half_dt; }

void NvtOperations::kick() { kick_particles(trajectory.state, half_dt()); }

void NvtOperations::drift(Real duration) { drift_particles(trajectory.state.particles, params.mass, duration); }

void NvtOperations::particle_bath() { params.bath->apply(trajectory.state.particles.momentum, trajectory.run.rng); }

void NvtOperations::force() { evaluation.evaluate(); }

const MdParameters::NvtSplit& select_nvt_split(const std::string& name) {
    return integrator::select_nvt<NvtOperations>(name);
}

void integrate_nve_step(const MdParameters& params, MdState& state, Evaluation& evaluation) {
    if (params.bath) { throw std::invalid_argument("NVE requires bath-free MD parameters"); }

    // Keep the two half drifts for the one-bead opendf rounding order.
    kick_particles(state, params.half_dt);
    drift_particles(state.particles, params.mass, params.half_dt);
    drift_particles(state.particles, params.mass, params.half_dt);
    evaluation.evaluate();
    kick_particles(state, params.half_dt);
}

void integrate_nvt_step(const MdParameters& params, MdTrajectory& trajectory, Evaluation& evaluation) {
    if (!params.nvt_split) { throw std::invalid_argument("NVT requires a fixed cell and a particle bath"); }
    NvtOperations operations{params, trajectory, evaluation};
    params.nvt_split->advance(operations);
}

}  // namespace psiqmd::pimd
