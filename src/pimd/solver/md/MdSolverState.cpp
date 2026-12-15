#include "solver/md/MdSolverState.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

#include "core/math/Matrix3.h"
#include "solver/barostat/Pressure.h"
#include "solver/md/NptIntegrator.h"
#include "solver/md/NvtIntegrator.h"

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

void check_tensor(const Matrix3& tensor) {
    for (Real x : tensor) {
        if (!std::isfinite(x)) { throw std::invalid_argument("nonfinite NPT tensor"); }
    }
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
            if (!std::isfinite(value)) { throw std::invalid_argument("nonfinite MD state"); }
        }
    }
}

void validate_npt_state(const BarostatParameters& params, const MdState& state) {
    const auto& npt = state.npt.value();
    validate_piston(params.mode, npt.piston_momentum);
    validate_piston(params.mode, npt.propagation_piston);
    if (params.mode == CellMode::Isotropic && npt.propagation_piston != npt.piston_momentum) {
        throw std::invalid_argument("inconsistent isotropic propagation piston");
    }
    if (validated_volume(params.mode, state.cell.cell) != npt.volume) {
        throw std::invalid_argument("NPT volume differs from current cell");
    }
    validated_volume(params.mode, npt.force_cell);
    check_tensor(npt.virial);
    check_tensor(npt.pressure_virial);
    check_tensor(npt.pressure_tensor);
    // Reassociation and multiply-by-reciprocal can change the last bits.
    // Scale the roundoff bound by the operands even when the trace cancels.
    const auto& tensor    = npt.pressure_tensor;
    const Real  mean      = trace(tensor) / 3;
    const Real  scale     = std::max({std::abs(tensor[0]), std::abs(tensor[4]), std::abs(tensor[8])});
    const Real  tolerance = 8 * std::numeric_limits<Real>::epsilon() * scale;
    if (!(npt.pressure_volume > 0 && std::isfinite(npt.pressure_volume)) ||
        !std::isfinite(npt.pressure_cutoff_correction) || !std::isfinite(npt.int_pressure) || !std::isfinite(mean) ||
        std::abs(npt.int_pressure - mean) > tolerance) {
        throw std::invalid_argument("invalid NPT pressure or pressure volume");
    }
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
