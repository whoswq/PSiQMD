#include "solver/barostat/Barostat.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

#include "core/types/NumericalFailure.h"

namespace psiqmd::pimd {
using input::Json;

namespace {
bool constrained(CellMode mode, int index) { return mode == CellMode::Diag ? index % 4 != 0 : index / 3 > index % 3; }

void check_tensor(const Matrix3& tensor) {
    for (Real x : tensor) {
        if (!std::isfinite(x)) { throw InvalidNumericalState("nonfinite NPT tensor"); }
    }
}
}  // namespace

NptState::NptState(CellMode mode)
    : piston_momentum(mode == CellMode::Isotropic ? 1 : 9), propagation_piston(piston_momentum.size()) {}

void NptState::record_force(ConstView cell, Step stage, Real coefficient) {
    force_cell     = matrix3::from_view(cell);
    force_stage    = stage;
    cutoff_impulse = coefficient / volume;
    if (!std::isfinite(cutoff_impulse)) { throw NumericalFailure("nonfinite cutoff impulse"); }
}

void validate_barostat(const BarostatParameters& params, ConstView masses, LangevinInput particles) {
    if (!(params.mass > 0 && std::isfinite(params.mass) && std::isfinite(1 / params.mass))) {
        throw std::invalid_argument("barostat.mass must be positive and finite with finite inverse");
    }
    if (!std::isfinite(params.ext_pressure)) { throw std::invalid_argument("nonfinite barostat.pressure"); }
    if (params.thermostat.temperature != particles.temperature) {
        throw std::invalid_argument("particle and piston thermostats must share the same temperature");
    }
    if (params.mode != CellMode::Upper && params.measure != CellMeasure::MTK) {
        throw std::invalid_argument("barostat.measure requires Upper");
    }
    if (masses.empty() || masses.size() % 3) { throw std::invalid_argument("NPT requires 3N coordinates"); }
    for (std::size_t i = 0; i < masses.size(); i += 3) {
        if (masses[i] != masses[i + 1] || masses[i] != masses[i + 2]) {
            throw std::invalid_argument("NPT requires one scalar physical mass per atom");
        }
    }
}

Real validated_volume(CellMode mode, ConstView cell) {
    const Matrix3 h      = matrix3::from_view(cell);
    const Real    volume = matrix3::determinant(h);
    if (!(volume > 0 && std::isfinite(volume))) {
        throw InvalidNumericalState("NPT cell requires finite positive volume");
    }
    if (mode == CellMode::Isotropic) { return volume; }
    for (int i = 0; i < 9; ++i) {
        if ((constrained(mode, i) && h[i] != 0) || (i % 4 == 0 && !(h[i] > 0))) {
            throw std::invalid_argument(mode == CellMode::Diag
                                            ? "Diag requires a positive diagonal cell"
                                            : "Upper requires an upper triangular cell with positive diagonal");
        }
    }
    return volume;
}

void validate_piston(CellMode mode, ConstView piston) {
    if (piston.size() != (mode == CellMode::Isotropic ? 1u : 9u)) {
        throw std::invalid_argument("incorrect piston dimensions");
    }
    for (std::size_t i = 0; i < piston.size(); ++i) {
        if (!std::isfinite(piston[i])) { throw InvalidNumericalState("nonfinite or unconstrained piston momentum"); }
        if (constrained(mode, i) && piston[i] != 0) {
            throw std::invalid_argument("nonfinite or unconstrained piston momentum");
        }
    }
}

void validate_npt_state(const BarostatParameters& params, ConstView cell, const NptState& npt) {
    validate_piston(params.mode, npt.piston_momentum);
    validate_piston(params.mode, npt.propagation_piston);
    if (params.mode == CellMode::Isotropic && npt.propagation_piston != npt.piston_momentum) {
        throw std::invalid_argument("inconsistent isotropic propagation piston");
    }
    if (validated_volume(params.mode, cell) != npt.volume) {
        throw std::invalid_argument("NPT volume differs from current cell");
    }
    validated_volume(params.mode, npt.force_cell);
    check_tensor(npt.virial);
    check_tensor(npt.pressure_virial);
    check_tensor(npt.pressure_tensor);
    // Reassociation and multiply-by-reciprocal can change the last bits.
    // Scale the roundoff bound by the operands even when the trace cancels.
    const auto& tensor    = npt.pressure_tensor;
    const Real  mean      = matrix3::trace(tensor) / 3;
    const Real  scale     = std::max({std::abs(tensor[0]), std::abs(tensor[4]), std::abs(tensor[8])});
    const Real  tolerance = 8 * std::numeric_limits<Real>::epsilon() * scale;
    if (!(npt.pressure_volume > 0 && std::isfinite(npt.pressure_volume)) ||
        !std::isfinite(npt.pressure_cutoff_correction) || !std::isfinite(npt.int_pressure) || !std::isfinite(mean)) {
        throw InvalidNumericalState("invalid NPT pressure or pressure volume");
    }
    if (std::abs(npt.int_pressure - mean) > tolerance) {
        throw std::invalid_argument("invalid NPT pressure or pressure volume");
    }
}

void thermostat_piston(CellMode mode, const Langevin& bath, NptState& state, RandomEngine& rng) {
    auto& p = state.piston_momentum;
    bath.apply(p, rng);
    if (mode == CellMode::Isotropic) {
        state.propagation_piston[0] = p[0];
        return;
    }
    // opendf b82a6df5 flex_update_baro projects all nine draws. Its exponential
    // still uses the snapshot from the most recent pressure kick.
    for (int i = 0; i < 9; ++i) {
        if (constrained(mode, i)) { p[i] = 0; }
    }
}

BarostatParameters read_barostat(const Json& section, Real temperature) {
    input::fields(section, "barostat", {"type", "constraint", "measure", "pressure", "mass", "pin_type", "thermostat"});
    const auto type = input::name(section.at("type"), "barostat.type");
    CellMode   mode = CellMode::Isotropic;
    if (type == "flexible") {
        const auto constraint = section.value("constraint", "Upper");
        if (constraint == "Diag") {
            mode = CellMode::Diag;
        } else if (constraint == "Upper") {
            mode = CellMode::Upper;
        } else {
            throw std::invalid_argument("barostat.constraint must be Diag or Upper");
        }
    } else if (type != "isotropic" || section.contains("constraint")) {
        throw std::invalid_argument("barostat.type must be isotropic without constraint, or flexible");
    }
    if (mode != CellMode::Upper && section.contains("measure")) {
        throw std::invalid_argument("barostat.measure requires Upper");
    }
    const auto measure = section.value("measure", "MTK");
    if (measure != "MTK" && measure != "QR") { throw std::invalid_argument("barostat.measure must be MTK or QR"); }
    const auto drive = section.value("pin_type", "Ek");
    if (drive != "Ek" && drive != "kT") { throw std::invalid_argument("barostat.pin_type must be Ek or kT"); }

    const auto& bath = section.at("thermostat");
    input::fields(bath, "barostat.thermostat", {"type", "gamma", "interval"});
    if (bath.at("type") != "langevin") { throw std::invalid_argument("barostat.thermostat.type must be langevin"); }
    const auto gamma = input::quantity(bath.at("gamma"), "barostat.thermostat.gamma", units::Quantity::friction);
    const auto mass  = input::number(section.at("mass"), "barostat.mass");
    if (!(mass > 0)) { throw std::invalid_argument("barostat.mass must be positive"); }
    return {
        mode,
        measure == "MTK" ? CellMeasure::MTK : CellMeasure::QR,
        drive == "Ek" ? PressureDrive::Ek : PressureDrive::kT,
        input::quantity(section.at("pressure"), "barostat.pressure", units::Quantity::pressure),
        mass,
        {temperature, gamma, bath_interval(bath, "barostat.thermostat.interval")}
    };
}

Json encode_barostat(const BarostatParameters& input) {
    Json result = {
        {"type",       input.mode == CellMode::Isotropic ? "isotropic" : "flexible"                        },
        {"pin_type",   input.pin_type == PressureDrive::Ek ? "Ek" : "kT"                                   },
        {"pressure",   input.ext_pressure                                                                  },
        {"mass",       input.mass                                                                          },
        {"thermostat",
         {{"type", "langevin"}, {"gamma", input.thermostat.gamma}, {"interval", input.thermostat.interval}}}
    };
    if (input.mode != CellMode::Isotropic) { result["constraint"] = input.mode == CellMode::Diag ? "Diag" : "Upper"; }
    if (input.mode == CellMode::Upper) { result["measure"] = input.measure == CellMeasure::MTK ? "MTK" : "QR"; }
    return result;
}

}  // namespace psiqmd::pimd
