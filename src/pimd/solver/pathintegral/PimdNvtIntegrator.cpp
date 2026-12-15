#include "solver/pathintegral/PimdNvtIntegrator.h"

#include <cmath>
#include <stdexcept>

#include "solver/pathintegral/Action.h"

namespace psiqmd::pimd::pathintegral {

void cayley_half(const PimdParameters& params, PimdState& state) {
    const auto& t         = params.transform;
    const bool  primitive = params.basis == Representation::primitive;
    auto&       q         = primitive ? state.work.q : state.q;
    auto&       p         = primitive ? state.work.p : state.p;
    if (primitive) {
        t.rotate(state.q, q, false);
        t.rotate(state.p, p, false);
    }

    const auto d  = params.ndof;
    const Real dt = params.dt;
    for (std::size_t i = 0; i < params.beads; ++i) {
        const Real omega2 = t.omega2[i];
        const Real scale  = std::sqrt(1 / (4 + omega2 * dt * dt));
        for (std::size_t j = 0; j < d; ++j) {
            const auto k       = i * d + j;
            const Real initial = q[k];
            q[k]               = scale * (2 * initial + p[k] / t.mass[k] * dt);
            p[k]               = scale * (2 * p[k] - t.mass[k] * omega2 * initial * dt);
        }
    }
    if (primitive) {
        t.rotate(q, state.q, true);
        t.rotate(p, state.p, true);
    }
}

void particle_bath(const PimdParameters& params, PimdTrajectory& trajectory) {
    auto& run = trajectory.run;
    if ((run.next_step - 1) % params.thermostat.interval) { return; }
    const View p = trajectory.state.p;
    for (std::size_t i = 0; i < params.beads; ++i) {
        params.baths[i].apply(p.subspan(i * params.ndof, params.ndof), run.rng);
    }
}

Real NvtOperations::dt() const { return params.dt; }

Real NvtOperations::half_dt() const { return params.half_dt; }

void NvtOperations::fixed_kick() {
    auto& state = trajectory.state;
    for (std::size_t i = 0; i < state.p.size(); ++i) { state.p[i] -= half_dt() * state.integration[i]; }
}

void NvtOperations::kick() {
    fixed_kick();
    auto& state = trajectory.state;
    spring_gradient(params, state);
    for (std::size_t i = 0; i < state.p.size(); ++i) { state.p[i] -= half_dt() * state.work.spring[i]; }
}

void NvtOperations::drift(Real duration) {
    auto& state = trajectory.state;
    for (std::size_t i = 0; i < state.q.size(); ++i) { state.q[i] += state.p[i] / params.transform.mass[i] * duration; }
}

void NvtOperations::cayley_half() { pathintegral::cayley_half(params, trajectory.state); }

void NvtOperations::particle_bath() { pathintegral::particle_bath(params, trajectory); }

void NvtOperations::force() { refresh_force(params, trajectory.state, primary, probes, 1); }

const NvtSplit& select_nvt_split(const std::string& name) { return integrator::select_nvt<NvtOperations>(name); }

void integrate_nvt(const PimdParameters& params, PimdTrajectory& trajectory, Evaluation& primary, Evaluation& probes) {
    if (!params.nvt_split) { throw std::invalid_argument("PIMD NVT requires a fixed cell"); }
    NvtOperations operations{params, trajectory, primary, probes};
    params.nvt_split->advance(operations);
}

}  // namespace psiqmd::pimd::pathintegral
