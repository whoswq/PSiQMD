#include "solver/barostat/Pressure.h"

#include <algorithm>

namespace psiqmd::pimd {

namespace {
// Momentum flux in hartree, summed over all atoms without removing the center of mass.
Matrix3 kinetic_flux(ConstView mass, ConstView momentum) {
    Matrix3 flux{};
    for (std::size_t i = 0; i < mass.size(); i += 3) {
        const Real* p = momentum.data() + i;
        const Real  m = mass[i];
        flux[0] += p[0] * p[0] / m;
        flux[1] += p[0] * p[1] / m;
        flux[2] += p[0] * p[2] / m;
        flux[4] += p[1] * p[1] / m;
        flux[5] += p[1] * p[2] / m;
        flux[8] += p[2] * p[2] / m;
    }
    flux[3] = flux[1];
    flux[6] = flux[2];
    flux[7] = flux[5];
    return flux;
}
}  // namespace

void update_piston(const BarostatParameters& params, ConstView mass, ConstView momentum, NptState& state, Real dt,
                   const Matrix3& path_virial) {
    const Real    kT  = params.thermostat.temperature;
    const Real    nkT = (mass.size() / 3) * kT;
    const Matrix3 flux =
        params.pin_type == PressureDrive::Ek ? kinetic_flux(mass, momentum) : Matrix3{nkT, 0, 0, 0, nkT, 0, 0, 0, nkT};

    // D includes the tail energy derivative. The mean hard-cutoff surface
    // term uses the last force cell, even when this kick has a different volume.
    state.pressure_volume = state.volume;
    for (int i = 0; i < 9; ++i) { state.pressure_virial[i] = state.virial[i] + path_virial[i]; }
    state.pressure_force_stage = state.force_stage;
    auto& tensor               = state.pressure_tensor;
    for (int i = 0; i < 9; ++i) { tensor[i] = (flux[i] - state.pressure_virial[i]) / state.volume; }
    state.pressure_cutoff_correction = state.cutoff_impulse / state.volume;
    for (int i : {0, 4, 8}) { tensor[i] += state.pressure_cutoff_correction; }
    state.int_pressure = matrix3::trace(tensor) / 3;

    // See classical-npt.md. The isotropic force is the trace of the flexible driving term.
    const Real correction = matrix3::trace(flux) / mass.size();
    auto&      p          = state.piston_momentum;
    if (params.mode == CellMode::Isotropic) {
        p[0] += dt * 3 * (state.volume * (state.int_pressure - params.ext_pressure) + correction);
    } else {
        for (int i : {0, 4, 8}) { p[i] += dt * (state.volume * (tensor[i] - params.ext_pressure) + correction); }
        if (params.mode == CellMode::Upper) {
            for (int i : {1, 2, 5}) { p[i] += dt * state.volume * tensor[i]; }
            if (params.measure == CellMeasure::QR) {
                p[0] += dt * 2 * kT;
                p[8] -= dt * 2 * kT;
            }
        }
    }
    std::copy(p.begin(), p.end(), state.propagation_piston.begin());
}

}  // namespace psiqmd::pimd
