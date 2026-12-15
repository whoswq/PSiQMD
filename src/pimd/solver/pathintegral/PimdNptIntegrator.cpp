#include "solver/pathintegral/PimdNptIntegrator.h"

#include <cmath>

#include "solver/barostat/Pressure.h"
#include "solver/pathintegral/Action.h"
#include "solver/pathintegral/PimdNvtIntegrator.h"

namespace psiqmd::pimd::pathintegral {

namespace {
/// Number of Cartesian components coupled to the cell deformation and piston.
std::size_t coupled_components(const PimdParameters& params) {
    return params.reduced ? params.ndof : params.transform.mass.size();
}

Real anchor_scale(const PimdParameters& params) {
    return params.basis == Representation::normal_mode && !params.scaled ? 1 / std::sqrt(Real(params.beads)) : 1;
}

// Every spring is deformed in allmodes. Only row zero is translated under PBC,
// and that row has zero spring stiffness in both supported representations.
Matrix3 spring_virial(const PimdState& state) {
    Matrix3 derivative{};
    for (std::size_t k = 0; k < state.q.size(); k += 3) {
        for (int i = 0; i < 3; ++i) {
            for (int j = 0; j < 3; ++j) { derivative[3 * i + j] += state.work.spring[k + i] * state.q[k + j]; }
        }
    }
    return derivative;
}

// Remove the internal displacement contribution from the all-bead affine derivative.
// The sampling gradient includes the high-order action correction, before bead averaging.
Matrix3 reduced_correction(const PimdParameters& params, const PimdState& state) {
    const Real scale = anchor_scale(params);
    Matrix3    derivative{};
    for (std::size_t bead = 0; bead < params.beads; ++bead) {
        for (std::size_t d = 0; d < params.ndof; d += 3) {
            const auto k = bead * params.ndof + d;
            for (int i = 0; i < 3; ++i) {
                for (int j = 0; j < 3; ++j) {
                    derivative[3 * i + j] -= state.sampling[k + i] * (state.position[k + j] - scale * state.q[d + j]);
                }
            }
        }
    }
    for (Real& value : derivative) { value /= params.beads; }
    return derivative;
}

void kick_piston(const PimdParameters& params, PimdState& state, Real duration, Step stage) {
    const auto n = coupled_components(params);
    if (!params.reduced) { spring_gradient(params, state); }
    const auto extra = params.reduced ? reduced_correction(params, state) : spring_virial(state);
    auto&      npt   = state.npt.value();
    update_piston(params.barostat.value(), ConstView(params.transform.mass).first(n), ConstView(state.p).first(n), npt,
                  duration, extra);
    npt.pressure_stage = stage;
}

}  // namespace

NptOperations::NptOperations(const PimdParameters& params, PimdTrajectory& trajectory, Evaluation& primary,
                             Evaluation& probes)
    : params_(params),
      trajectory_(trajectory),
      state_(trajectory.state),
      primary_(primary),
      probes_(probes),
      coupled_(coupled_components(params)),
      cell_update_(params.barostat.value(), state_.npt.value(), params.half_dt, coupled_) {}

Real NptOperations::dt() const { return params_.dt; }

Real NptOperations::half_dt() const { return params_.half_dt; }

void NptOperations::force() { refresh_force(params_, state_, primary_, probes_, ++force_count_); }

void NptOperations::kick() {
    spring_gradient(params_, state_);
    // The coupled prefix follows an affine flow with a constant total gradient.
    for (std::size_t i = 0; i < coupled_; ++i) { state_.work.q[i] = state_.work.spring[i] + state_.integration[i]; }
    cell_update_.kick(View(state_.p).first(coupled_), ConstView(state_.work.q).first(coupled_));
    for (std::size_t i = coupled_; i < state_.p.size(); ++i) {
        state_.p[i] -= half_dt() * (state_.integration[i] + state_.work.spring[i]);
    }
}

void NptOperations::drift(Real duration) {
    cell_update_.drift(View(state_.q).first(coupled_), ConstView(state_.p).first(coupled_),
                       ConstView(params_.transform.mass).first(coupled_), duration);
    free_drift(coupled_, duration);
    wrap_anchor();
}

void NptOperations::cell() {
    cell_update_.advance_cell(state_.cell);
    primary_.validate_cell();
}

void NptOperations::piston() {
    kick_piston(params_, state_, half_dt(), ++piston_count_);
    cell_update_.invalidate_position_map();
}

void NptOperations::particle_bath() { pathintegral::particle_bath(params_, trajectory_); }

void NptOperations::piston_bath() {
    const auto& bath = params_.barostat.value();
    auto&       run  = trajectory_.run;
    if ((run.next_step - 1) % bath.thermostat.interval) { return; }
    thermostat_piston(bath.mode, params_.piston_bath.value(), state_.npt.value(), run.rng);
}

void NptOperations::position_scale() {
    cell_update_.scale_position(View(state_.q).first(coupled_));
    wrap_anchor();
}

void NptOperations::momentum_scale() { cell_update_.scale_momentum(View(state_.p).first(coupled_)); }

void NptOperations::fixed_kick() { apply_gradient(state_.integration); }

void NptOperations::spring_kick() {
    spring_gradient(params_, state_);
    apply_gradient(state_.work.spring);
}

void NptOperations::fixed_drift() { free_drift(0, half_dt()); }

void NptOperations::cayley_half() { pathintegral::cayley_half(params_, state_); }

void NptOperations::apply_gradient(ConstView gradient) {
    for (std::size_t i = 0; i < state_.p.size(); ++i) { state_.p[i] -= half_dt() * gradient[i]; }
}

void NptOperations::free_drift(std::size_t begin, Real duration) {
    for (std::size_t i = begin; i < state_.q.size(); ++i) {
        state_.q[i] += duration * state_.p[i] / params_.transform.mass[i];
    }
}

void NptOperations::wrap_anchor() {
    auto       first = View(state_.q).first(params_.ndof);
    const Real scale = anchor_scale(params_);
    if (scale != 1) {
        for (auto& x : first) { x *= scale; }
    }
    wrap_positions(state_.cell, first);
    if (scale != 1) {
        for (auto& x : first) { x /= scale; }
    }
}

const NptSplit& select_npt_split(const std::string& name) { return integrator::select_npt<NptOperations>(name); }

void initialize_pressure(const PimdParameters& params, PimdState& state) {
    kick_piston(params, state, 0, 0);
    validate_npt_state(params.barostat.value(), state.cell, state.npt.value());
}

void integrate_npt(const PimdParameters& params, PimdTrajectory& trajectory, Evaluation& primary, Evaluation& probes) {
    if (!params.npt_split) { throw std::invalid_argument("PIMD NPT requires a barostat and two baths"); }
    NptOperations operations(params, trajectory, primary, probes);
    params.npt_split->advance(operations);
}

}  // namespace psiqmd::pimd::pathintegral
