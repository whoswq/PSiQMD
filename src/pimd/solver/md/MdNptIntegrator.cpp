#include "solver/md/MdNptIntegrator.h"

#include <algorithm>
#include <stdexcept>

#include "solver/barostat/Pressure.h"

namespace psiqmd::pimd {

Real NptOperations::dt() const { return params_.dt; }

Real NptOperations::half_dt() const { return params_.half_dt; }

NptOperations::NptOperations(const MdParameters& params, MdTrajectory& trajectory, Evaluation& evaluation,
                             const NptObserver& observe)
    : params_(params),
      barostat_(params.barostat.value()),
      state_(trajectory.state),
      npt_(state_.npt.value()),
      run_(trajectory.run),
      evaluation_(evaluation),
      observe_(observe),
      cell_update_(barostat_, npt_, params.half_dt, params.mass.size()) {}

void NptOperations::kick() {
    cell_update_.kick(state_.particles.momentum, state_.force.gradient);
    emit(NptEvent::Kick);
}

void NptOperations::drift(Real duration) {
    cell_update_.drift(state_.particles.position, state_.particles.momentum, params_.mass, duration);
    // Wrap in the cell at this stage, even when a second cell half-step follows.
    wrap_positions(state_.cell.cell, state_.particles.position);
    emit(NptEvent::Drift);
}

void NptOperations::cell() {
    cell_update_.advance_cell(state_.cell.cell);
    evaluation_.validate_cell();
    emit(NptEvent::Cell);
}

void NptOperations::piston() {
    update_piston(barostat_, params_.mass, state_.particles.momentum, npt_, params_.half_dt);
    npt_.pressure_stage = ++piston_count_;
    cell_update_.invalidate_position_map();
    emit(NptEvent::Piston);
}

void NptOperations::particle_bath() {
    if ((run_.next_step - 1) % params_.thermostat->interval) { return; }
    params_.bath->apply(state_.particles.momentum, run_.rng);
    emit(NptEvent::ParticleBath);
}

void NptOperations::piston_bath() {
    if ((run_.next_step - 1) % barostat_.thermostat.interval) { return; }
    thermostat_piston(barostat_.mode, *params_.piston_bath, npt_, run_.rng);
    emit(NptEvent::PistonBath);
}

void NptOperations::force() {
    evaluation_.evaluate();
    npt_.record_force(state_.cell.cell, ++force_count_, barostat_.cutoff_coefficient);
    emit(NptEvent::Force);
}

void NptOperations::fixed_kick() {
    physical_kick();
    emit(NptEvent::FixedKick);
}

void NptOperations::fixed_drift() {
    auto& particles = state_.particles;
    for (std::size_t i = 0; i < params_.mass.size(); ++i) {
        particles.position[i] += params_.half_dt * particles.momentum[i] / params_.mass[i];
    }
    emit(NptEvent::FixedDrift);
}

void NptOperations::momentum_scale() {
    if (barostat_.pin_type == PressureDrive::kT) { return; }
    cell_update_.scale_momentum(state_.particles.momentum);
    emit(NptEvent::MomentumScale);
}

void NptOperations::position_scale() {
    cell_update_.scale_position(state_.particles.position);
    wrap_positions(state_.cell.cell, state_.particles.position);
    emit(NptEvent::PositionScale);
}

void NptOperations::emit(NptEvent event) const {
    if (observe_) { observe_(event); }
}

void NptOperations::physical_kick() {
    auto&       p = state_.particles.momentum;
    const auto& g = state_.force.gradient;
    for (std::size_t i = 0; i < p.size(); ++i) { p[i] -= g[i] * params_.half_dt; }
}

const MdParameters::NptSplit& select_npt_split(const std::string& name) {
    return integrator::select_npt<NptOperations>(name);
}

void integrate_npt_step(const MdParameters& params, MdTrajectory& trajectory, Evaluation& evaluation,
                        const NptObserver& observe) {
    if (!params.npt_split) { throw std::invalid_argument("NPT requires a barostat and two baths"); }
    NptOperations operations(params, trajectory, evaluation, observe);
    params.npt_split->advance(operations);
}

}  // namespace psiqmd::pimd
