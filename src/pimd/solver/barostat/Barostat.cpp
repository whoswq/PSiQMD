#include "solver/barostat/Barostat.h"

#include <algorithm>
#include <cmath>

namespace psiqmd::pimd {

namespace {
bool constrained(CellMode mode, int index) { return mode == CellMode::Diag ? index % 4 != 0 : index / 3 > index % 3; }
}  // namespace

NptState::NptState(CellMode mode)
    : piston_momentum(mode == CellMode::Isotropic ? 1 : 9), propagation_piston(piston_momentum.size()) {}

void NptState::record_force(ConstView cell, Step stage, Real coefficient) {
    force_cell     = matrix3(cell);
    force_stage    = stage;
    cutoff_impulse = coefficient / volume;
    if (!std::isfinite(cutoff_impulse)) { throw std::domain_error("nonfinite cutoff impulse"); }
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
    const Matrix3 h      = matrix3(cell);
    const Real    volume = determinant(h);
    if (!(volume > 0 && std::isfinite(volume))) {
        throw std::invalid_argument("NPT cell requires finite positive volume");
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
        if (!std::isfinite(piston[i]) || (constrained(mode, i) && piston[i] != 0)) {
            throw std::invalid_argument("nonfinite or unconstrained piston momentum");
        }
    }
}

void wrap_positions(ConstView cell, View position) {
    const auto h          = matrix3(cell);
    const auto reciprocal = inverse(h);
    for (std::size_t i = 0; i < position.size(); i += 3) {
        auto fractional = transform(reciprocal, load_vector3(position.data() + i));
        for (Real& x : fractional) { x -= std::round(x); }
        const auto wrapped = transform(h, fractional);
        std::copy(wrapped.begin(), wrapped.end(), position.data() + i);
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

}  // namespace psiqmd::pimd
