#include "solver/md/MdSolverState.h"

#include <cmath>
#include <stdexcept>

#include "core/types/NumericalFailure.h"
#include "solver/barostat/Pressure.h"
#include "solver/md/MdNptIntegrator.h"
#include "solver/md/MdNvtIntegrator.h"

namespace psiqmd::pimd {

namespace {
std::optional<Langevin> make_particle_bath(ConstView mass, Real dt, const std::optional<LangevinInput>& input,
                                           const MdParameters::NvtSplit* nvt, const MdParameters::NptSplit* npt) {
    if (npt) {
        if (!input) { throw std::invalid_argument("NPT requires a particle Langevin thermostat"); }
        return Langevin(mass, dt * npt->particle_fraction, *input);
    }
    if (nvt) {
        if (!input) { throw std::invalid_argument(std::string(nvt->name) + " requires a Langevin thermostat"); }
        if (input->interval != 1) {
            throw std::invalid_argument(std::string(nvt->name) + " requires a bath every step");
        }
        return Langevin(mass, dt * nvt->particle_fraction, *input);
    }
    if (input) { throw std::invalid_argument("velocity_verlet requires no thermostat"); }
    return std::nullopt;
}

}  // namespace

MdParameters::MdParameters(ConstView masses, Real time_step, const std::string& method,
                           std::optional<LangevinInput>      thermostat_input,
                           std::optional<BarostatParameters> barostat_input)
    : mass(masses),
      dt(time_step),
      half_dt(.5 * time_step),
      integrator(method == "U_BCOCB" ? "U_Middle" : method),
      thermostat(thermostat_input),
      barostat(barostat_input),
      nvt_split(!barostat && integrator != "velocity_verlet" ? &select_nvt_split(integrator) : nullptr),
      npt_split(barostat ? &select_npt_split(integrator) : nullptr),
      bath(make_particle_bath(mass, dt, thermostat, nvt_split, npt_split)),
      piston_bath(barostat ? std::optional<Langevin>(
                                 std::in_place, Array(barostat->mode == CellMode::Isotropic ? 1 : 9, barostat->mass),
                                 dt * npt_split->piston_fraction, barostat->thermostat)
                           : std::nullopt) {
    if (!(half_dt > 0 && std::isfinite(dt)) || mass.empty()) {
        throw std::invalid_argument("MD requires positive finite dt and nonempty masses");
    }
    for (Real m : mass) {
        if (!(m > 0 && std::isfinite(m))) { throw std::invalid_argument("MD requires positive finite masses"); }
    }
    if (barostat) { validate_barostat(*barostat, mass, *thermostat); }
}

void validate_md_state(std::size_t n, const MdState& state) {
    if (state.particles.position.size() != n || state.particles.momentum.size() != n ||
        state.force.gradient.size() != n || state.force.energy.size() != 1) {
        throw std::invalid_argument("incorrect MD state dimensions");
    }
    validate_md_values(state);
}

void validate_md_values(const MdState& state) {
    for (const auto* field : {&state.particles.position, &state.particles.momentum, &state.force.gradient,
                              &state.force.energy, &state.cell.cell}) {
        for (Real value : *field) {
            if (!std::isfinite(value)) { throw InvalidNumericalState("nonfinite MD state"); }
        }
    }
}

void validate_npt_state(const BarostatParameters& params, const MdState& state) {
    validate_npt_state(params, state.cell.cell, state.npt.value());
}

void initialize_npt(const MdParameters& params, MdState& state, Evaluation& evaluation) {
    auto&       npt      = state.npt.value();
    const auto& barostat = params.barostat.value();
    validate_piston(barostat.mode, npt.piston_momentum);
    npt.volume = validated_volume(barostat.mode, state.cell.cell);
    evaluation.evaluate();
    npt.record_force(state.cell.cell, 0, barostat.cutoff_coefficient);
    npt.pressure_stage = 0;
    update_piston(barostat, params.mass, state.particles.momentum, npt, 0);
    validate_npt_state(barostat, state);
}

Real kinetic_energy(const MdParameters& params, const MdState& state) {
    Real        value = 0;
    const auto& p     = state.particles.momentum;
    for (std::size_t i = 0; i < p.size(); ++i) { value += .5 * p[i] * p[i] / params.mass[i]; }
    return value;
}

}  // namespace psiqmd::pimd
