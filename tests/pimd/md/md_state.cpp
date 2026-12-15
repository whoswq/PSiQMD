// Prepare and validate classical trajectories without a solver or file.
#include <cmath>
#include <limits>

#include "../check.h"
#include "TestEvaluation.h"
#include "solver/md/MdSolverState.h"

namespace {
using namespace psiqmd::pimd;

void fixed_state_checks() {
    const Array masses{1, 2};
    for (const auto* method : {"BCOCB", "OBCBO"}) {
        reject("integrator", [&] { MdParameters(masses, 0.1, method, LangevinInput{1, 1}); });
    }
    reject("integrator", [&] { MdParameters(masses, 0.1, "unknown"); });
    reject("thermostat", [&] { MdParameters(masses, 0.1, "velocity_verlet", LangevinInput{1, 1}); });

    const MdParameters params(masses, 0.1, "velocity_verlet");
    check(!params.bath && !params.nvt_split && !params.barostat && !params.npt_split && !params.piston_bath,
          "unexpected NVE bath");
    for (const auto* method : {"BAOAB", "OBABO"}) {
        reject("thermostat", [&] { MdParameters(masses, 0.1, method); });
        reject("every step", [&] { MdParameters(masses, 0.1, method, LangevinInput{1, 1, 2}); });
        const MdParameters nvt(masses, 0.1, method, LangevinInput{1, 1});
        check(nvt.bath && nvt.nvt_split && !nvt.barostat && !nvt.npt_split && !nvt.piston_bath,
              "invalid NVT bath selection");
        check(nvt.nvt_split->name == nvt.integrator, "unexpected NVT split");
    }

    MdState wrong(1);
    reject("dimensions", [&] { validate_md_state(params.mass.size(), wrong); });
    MdState state(2);
    for (auto* field :
         {&state.particles.position, &state.particles.momentum, &state.force.gradient, &state.force.energy}) {
        field->push_back(0);
        reject("dimensions", [&] { validate_md_state(params.mass.size(), state); });
        field->pop_back();
        field->front() = std::numeric_limits<Real>::infinity();
        reject("nonfinite", [&] { validate_md_values(state); });
        field->front() = 0;
    }
}

void pressure_state_checks() {
    const Array              mass(3, 1);
    const LangevinInput      bath{1, 1};
    const BarostatParameters baro{CellMode::Upper, CellMeasure::MTK, PressureDrive::kT, 0, 1, bath};
    const MdParameters       params(mass, .1, "U_BCOCB", bath, baro);
    check(params.integrator == "U_Middle" && !params.nvt_split && params.npt_split && params.bath && params.piston_bath,
          "incomplete one-bead NPT setup");
    check(params.npt_split->name == params.integrator, "unexpected NPT split");

    MdState state(3);
    auto&   npt          = state.npt.emplace(baro.mode);
    state.cell.cell      = {1, 0, 0, 0, 1, 0, 0, 0, 1};
    int            calls = 0;
    TestEvaluation model(state, [&] { ++calls; });
    initialize_npt(params, state, model.evaluation);
    // One atom at k_B T = 1 in a unit cell with zero affine derivative.
    check(calls == 1 && npt.int_pressure == 1 && npt.volume == 1 && npt.pressure_volume == 1,
          "incorrect initial pressure record");
    check(npt.force_stage == 0 && npt.pressure_stage == 0 && npt.piston_momentum == Array(9, 0) &&
              npt.propagation_piston == npt.piston_momentum,
          "NPT preparation advanced the trajectory");

    // Every initialization builds the propagation snapshot from the supplied live piston.
    npt.piston_momentum[1] = .25;
    initialize_npt(params, state, model.evaluation);
    check(calls == 2 && npt.piston_momentum[1] == .25 && npt.propagation_piston == npt.piston_momentum,
          "force initialization lost the piston");

    // An off-diagonal error leaves the scalar pressure unchanged.
    npt.pressure_tensor[1] = std::numeric_limits<Real>::infinity();
    reject("nonfinite NPT tensor", [&] { validate_npt_state(baro, state); });
    npt.pressure_tensor[1] = 0;
    for (auto* piston : {&npt.piston_momentum, &npt.propagation_piston}) {
        (*piston)[0] = std::numeric_limits<Real>::infinity();
        reject("piston momentum", [&] { validate_npt_state(baro, state); });
        (*piston)[0] = 0;
    }
    npt.int_pressure = std::nextafter(1., 2.);
    validate_npt_state(baro, state);
    npt.int_pressure = 1 + 1e-10;
    reject("invalid NPT pressure", [&] { validate_npt_state(baro, state); });
    npt.int_pressure = std::numeric_limits<Real>::quiet_NaN();
    reject("invalid NPT pressure", [&] { validate_npt_state(baro, state); });

    // Opposite stresses can cancel even when the components are well resolved.
    npt.pressure_tensor = {1e-9, 0, 0, 0, -1e-9, 0, 0, 0, 0};
    npt.int_pressure    = 1e-25;
    validate_npt_state(baro, state);
    npt.int_pressure = 1e-18;
    reject("invalid NPT pressure", [&] { validate_npt_state(baro, state); });
    npt.int_pressure    = 0;
    npt.pressure_volume = 0;
    reject("invalid NPT pressure", [&] { validate_npt_state(baro, state); });
}

}  // namespace

int main() {
    fixed_state_checks();
    pressure_state_checks();
}
