// Cartesian oscillator in atomic units, U = k x^2 / 2. No thermostat or mass scaling.
#include <algorithm>
#include <cmath>
#include <limits>

#include "../check.h"
#include "solver/md/MdIntegrator.h"

namespace {
using namespace psiqmd::pimd;

constexpr Real mass      = 2;
constexpr Real stiffness = 3;

void oscillator(MdState& state) {
    const Real x            = state.particles.position[0];
    state.force.energy[0]   = 0.5 * stiffness * x * x;
    state.force.gradient[0] = stiffness * x;
}

void near(Real value, Real expected, const char* what) {
    check(std::abs(value - expected) <= 1e-13 * (1 + std::abs(expected)), what);
}

void one_step_and_reversal() {
    const Array        masses{mass};
    const MdParameters params(masses, 0.2, "velocity_verlet");
    MdTrajectory       trajectory{RunState(2026, 3), MdState(1)};
    auto&              state   = trajectory.state;
    const auto         initial = trajectory.run.rng;
    Step               calls   = 0;

    const auto refresh = [&] {
        ++calls;
        oscillator(state);
    };
    state.particles.position[0] = 1.5;
    state.particles.momentum[0] = -0.5;
    refresh();
    integrate_md_step(params, trajectory, refresh);

    // x1 = x0 + h*p0/m - h^2*k*x0/(2m), p1 = p0 - h*k*(x0+x1)/2.
    near(state.particles.position[0], 1.405, "Verlet position");
    near(state.particles.momentum[0], -1.3715, "Verlet momentum");
    near(state.force.gradient[0], 4.215, "gradient at final position");
    near(state.force.energy[0], 2.9610375, "potential at final position");
    near(kinetic_energy(params, state), 0.4702530625, "kinetic energy at final momentum");

    state.particles.momentum[0] *= -1;
    integrate_md_step(params, trajectory, refresh);
    near(state.particles.position[0], 1.5, "time-reversed position");
    near(state.particles.momentum[0], 0.5, "time-reversed momentum");
    check(calls == 3, "expected one preparation and one refresh per step");
    check(trajectory.run.rng == initial, "NVE advanced the trajectory random stream");
}

void half_drift_rounding() {
    // For a free particle moving at unit velocity each half drift rounds back to 1.
    // A merged drift advances by one ulp and breaks the single-bead opendf ordering.
    const Array        masses{1};
    const MdParameters params(masses, std::numeric_limits<Real>::epsilon(), "velocity_verlet");
    MdTrajectory       trajectory{RunState(2026, 0), MdState(1)};
    auto&              state    = trajectory.state;
    state.particles.position[0] = 1;
    state.particles.momentum[0] = 1;
    const auto free_particle    = [&] {
        state.force.energy[0]   = 0;
        state.force.gradient[0] = 0;
    };
    free_particle();
    integrate_md_step(params, trajectory, free_particle);
    check(state.particles.position[0] == 1, "two half drifts must round independently");
}

Real maximum_relative_error(Step steps) {
    const Real         dt = 60.0 / steps;
    const Array        masses{mass};
    const MdParameters params(masses, dt, "velocity_verlet");
    MdTrajectory       trajectory{RunState(2026, 0), MdState(1)};
    auto&              state    = trajectory.state;
    state.particles.position[0] = 1;
    state.particles.momentum[0] = 0;
    oscillator(state);
    const Real initial = 0.5 * stiffness;
    Real       maximum = 0;
    const Real bound   = dt * dt * stiffness / (4 * mass);
    for (Step step = 1; step <= steps; ++step) {
        integrate_md_step(params, trajectory, [&] { oscillator(state); });
        const Real energy = kinetic_energy(params, state) + state.force.energy[0];
        const Real error  = std::abs(energy - initial) / initial;
        // Verlet preserves p^2/(2m) + (1 - h^2*k/(4m)) U. At a turning point this bounds the true energy error.
        check(error <= bound + 1e-13, "Verlet energy left the harmonic error envelope");
        maximum = std::max(maximum, error);
    }
    // The exact discrete oscillator reaches a sample within half a phase increment of its first zero crossing.
    check(maximum >= bound * (1 - bound) - 1e-13, "Verlet energy oscillation below the sampled lower bound");
    return maximum;
}
}  // namespace

int main() {
    try {
        const Array masses{1, 2};
        reject("integrator", [&] { MdParameters(masses, 0.1, "unknown"); });
        reject("thermostat", [&] { MdParameters(masses, 0.1, "BAOAB"); });
        reject("thermostat", [&] { MdParameters(masses, 0.1, "velocity_verlet", LangevinInput{1, 1}); });
        MdParameters params(masses, 0.1, "velocity_verlet");
        MdState      wrong(1);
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
        one_step_and_reversal();
        half_drift_rounding();
        const Real coarse = maximum_relative_error(600);
        const Real fine   = maximum_relative_error(1200);
        std::cout << "NVE maximum relative energy errors " << coarse << " and " << fine << '\n';
        check(std::abs(coarse / fine - 4) < 0.02, "Verlet energy error did not converge quadratically");
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
