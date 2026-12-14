#include "solver/md/NptIntegrator.h"

#include <algorithm>
#include <stdexcept>

#include "solver/barostat/Flexible.h"
#include "solver/barostat/Isotropic.h"
#include "solver/barostat/Pressure.h"

namespace psiqmd::pimd {

NptOperations::NptOperations(const MdParameters& params, MdTrajectory& trajectory, const std::function<void()>& refresh,
                             const CellValidator& validate_cell, const NptObserver& observe)
    : params_(params),
      barostat_(params.barostat.value()),
      state_(trajectory.state),
      npt_(state_.npt.value()),
      run_(trajectory.run),
      refresh_(refresh),
      validate_(validate_cell),
      observe_(observe) {}

void NptOperations::kick() {
    auto&       p = state_.particles.momentum;
    const auto& g = state_.force.gradient;
    if (barostat_.pin_type == PressureDrive::kT) {
        physical_kick();
    } else if (barostat_.mode == CellMode::Isotropic) {
        isotropic_kick(p, g, momentum_exponent(), params_.half_dt);
    } else {
        flexible_kick(p, g, momentum_map(), params_.half_dt);
    }
    emit(NptEvent::Kick);
}

void NptOperations::drift(Real duration) {
    if (barostat_.mode == CellMode::Isotropic) {
        isotropic_drift(state_.particles, params_.mass, position_exponent(duration), duration);
    } else {
        flexible_drift(state_.particles, params_.mass, position_map(duration), duration);
    }
    // Wrap in the cell at this stage, even when a second cell half-step follows.
    wrap_positions(state_.cell.cell, state_.particles.position);
    emit(NptEvent::Drift);
}

void NptOperations::cell() {
    auto& h = state_.cell.cell;
    if (barostat_.mode == CellMode::Isotropic) {
        isotropic_scale(h, position_exponent(params_.half_dt));
    } else {
        const auto changed = multiply(position_map(params_.half_dt).exponential, matrix3(h));
        std::copy(changed.begin(), changed.end(), h.begin());
    }
    npt_.volume = validated_volume(barostat_.mode, h);
    validate_(h);
    emit(NptEvent::Cell);
}

void NptOperations::piston() {
    update_piston(barostat_, params_.mass, state_.particles.momentum, npt_, params_.half_dt);
    npt_.pressure_stage = ++piston_count_;
    position_map_.reset();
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
    refresh_();
    npt_.force_cell  = matrix3(state_.cell.cell);
    npt_.force_stage = ++force_count_;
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
    auto& p = state_.particles.momentum;
    if (barostat_.mode == CellMode::Isotropic) {
        isotropic_scale(p, momentum_exponent());
    } else {
        flexible_scale(p, momentum_map().exponential);
    }
    emit(NptEvent::MomentumScale);
}

void NptOperations::position_scale() {
    auto& r = state_.particles.position;
    if (barostat_.mode == CellMode::Isotropic) {
        isotropic_scale(r, position_exponent(params_.half_dt));
    } else {
        flexible_scale(r, position_map(params_.half_dt).exponential);
    }
    wrap_positions(state_.cell.cell, r);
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

Real NptOperations::position_exponent(Real dt) const { return dt * npt_.propagation_piston[0] / barostat_.mass; }

Real NptOperations::momentum_exponent() const {
    return -(1 + 3. / params_.mass.size()) * position_exponent(params_.half_dt);
}

const MatrixEvolution& NptOperations::position_map(Real duration) {
    if (!position_map_ || map_duration_ != duration) {
        position_map_ = position_evolution(npt_.propagation_piston, duration / barostat_.mass);
        map_duration_ = duration;
    }
    return *position_map_;
}

MatrixEvolution NptOperations::momentum_map() const {
    return momentum_evolution(npt_.propagation_piston, params_.half_dt / barostat_.mass, params_.mass.size());
}

namespace {
// Execution order from opendf b82a6df5 nptpimd_dynamics.cpp at one bead.
void oabcd(NptOperations& op) {
    op.piston();
    op.kick();
    op.cell();
    op.drift(op.half_dt());
    op.particle_bath();
    op.piston_bath();
    op.drift(op.half_dt());
    op.cell();
    op.force();
    op.kick();
    op.piston();
}

void oacdb(NptOperations& op) {
    op.kick();
    op.piston();
    op.cell();
    op.drift(op.half_dt());
    op.particle_bath();
    op.piston_bath();
    op.drift(op.half_dt());
    op.cell();
    op.force();
    op.piston();
    op.kick();
}

void ocdab(NptOperations& op) {
    op.kick();
    op.drift(op.half_dt());
    op.force();
    op.piston();
    op.cell();
    op.particle_bath();
    op.piston_bath();
    op.cell();
    op.piston();
    op.drift(op.half_dt());
    op.force();
    op.kick();
}

void odabc(NptOperations& op) {
    op.cell();
    op.kick();
    op.drift(op.half_dt());
    op.force();
    op.piston();
    op.particle_bath();
    op.piston_bath();
    op.piston();
    op.drift(op.half_dt());
    op.force();
    op.kick();
    op.cell();
}

void oadbc(NptOperations& op) {
    op.cell();
    op.kick();
    op.piston();
    op.drift(op.half_dt());
    op.particle_bath();
    op.piston_bath();
    op.drift(op.half_dt());
    op.force();
    op.piston();
    op.kick();
    op.cell();
}

void oabdc(NptOperations& op) {
    op.cell();
    op.piston();
    op.kick();
    op.drift(op.half_dt());
    op.particle_bath();
    op.piston_bath();
    op.drift(op.half_dt());
    op.force();
    op.kick();
    op.piston();
    op.cell();
}

void u_middle(NptOperations& op) {
    op.fixed_kick();
    op.momentum_scale();
    op.piston();
    op.cell();
    op.position_scale();
    op.piston_bath();

    op.fixed_drift();
    op.particle_bath();
    op.fixed_drift();

    op.piston_bath();
    op.cell();
    op.position_scale();
    op.force();
    op.piston();
    op.momentum_scale();
    op.fixed_kick();
}

void gromacs_vv(NptOperations& op) {
    op.piston_bath();
    op.particle_bath();
    op.piston();
    op.cell();
    op.kick();
    op.drift(op.dt());
    op.force();
    op.kick();
    op.cell();
    op.piston();
    op.particle_bath();
    op.piston_bath();
}

void gromacs_vv_avek(NptOperations& op) {
    op.piston_bath();
    op.piston();
    op.kick();
    op.particle_bath();
    op.cell();
    op.drift(op.dt());
    op.cell();
    op.force();
    op.particle_bath();
    op.kick();
    op.piston();
    op.piston_bath();
}

template <void (*split)(NptOperations&)>
void advance(const MdParameters& params, MdTrajectory& trajectory, const std::function<void()>& refresh,
             const CellValidator& validate_cell, const NptObserver& observe) {
    NptOperations op(params, trajectory, refresh, validate_cell, observe);
    split(op);
}
}  // namespace

const MdParameters::NptSplit& select_npt_split(const std::string& name) {
    // Name, bath fractions, step, force count, cell after force, pressure at final volume.
    static constexpr MdParameters::NptSplit methods[] = {
        {"OABCD",           1,  1,  advance<oabcd>,           1, false, true },
        {"OACDB",           1,  1,  advance<oacdb>,           1, false, true },
        {"OCDAB",           1,  1,  advance<ocdab>,           2, false, true },
        {"ODABC",           1,  1,  advance<odabc>,           2, true,  false},
        {"OADBC",           1,  1,  advance<oadbc>,           1, true,  false},
        {"OABDC",           1,  1,  advance<oabdc>,           1, true,  false},
        {"U_Middle",        1,  .5, advance<u_middle>,        1, false, true },
        {"GROMACS_vv",      .5, .5, advance<gromacs_vv>,      1, true,  true },
        {"GROMACS_vv_avek", .5, .5, advance<gromacs_vv_avek>, 1, false, true }
    };
    for (const auto& method : methods) {
        if (name == method.name) { return method; }
    }
    throw std::invalid_argument("unsupported NPT solver.integrator " + name);
}

void integrate_npt_step(const MdParameters& params, MdTrajectory& trajectory, const std::function<void()>& refresh,
                        const CellValidator& validate_cell, const NptObserver& observe) {
    if (!params.npt_split) { throw std::invalid_argument("NPT requires a barostat and two baths"); }
    params.npt_split->advance(params, trajectory, refresh, validate_cell, observe);
}

}  // namespace psiqmd::pimd
