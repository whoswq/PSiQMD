// Cartesian oscillator in atomic units, U = k x^2 / 2. No thermostat or mass scaling.
#include <algorithm>
#include <cmath>
#include <limits>

#include "../check.h"
#include "TestEvaluation.h"
#include "solver/md/MdNvtIntegrator.h"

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

    TestEvaluation model(state, [&] {
        ++calls;
        oscillator(state);
    });
    state.particles.position[0] = 1.5;
    state.particles.momentum[0] = -0.5;
    model.evaluation.evaluate();
    integrate_nve_step(params, state, model.evaluation);

    // x1 = x0 + h*p0/m - h^2*k*x0/(2m), p1 = p0 - h*k*(x0+x1)/2.
    near(state.particles.position[0], 1.405, "Verlet position");
    near(state.particles.momentum[0], -1.3715, "Verlet momentum");
    near(state.force.gradient[0], 4.215, "gradient at final position");
    near(state.force.energy[0], 2.9610375, "potential at final position");
    near(kinetic_energy(params, state), 0.4702530625, "kinetic energy at final momentum");

    state.particles.momentum[0] *= -1;
    integrate_nve_step(params, state, model.evaluation);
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
    MdState            state(1);
    state.particles.position[0] = 1;
    state.particles.momentum[0] = 1;
    TestEvaluation model(state, [&] {
        state.force.energy[0]   = 0;
        state.force.gradient[0] = 0;
    });
    model.evaluation.evaluate();
    integrate_nve_step(params, state, model.evaluation);
    check(state.particles.position[0] == 1, "two half drifts must round independently");
}

Real maximum_relative_error(Step steps) {
    const Real         dt = 60.0 / steps;
    const Array        masses{mass};
    const MdParameters params(masses, dt, "velocity_verlet");
    MdState            state(1);
    state.particles.position[0] = 1;
    state.particles.momentum[0] = 0;
    oscillator(state);
    const Real     initial = 0.5 * stiffness;
    Real           maximum = 0;
    const Real     bound   = dt * dt * stiffness / (4 * mass);
    TestEvaluation model(state, [&] { oscillator(state); });
    for (Step step = 1; step <= steps; ++step) {
        integrate_nve_step(params, state, model.evaluation);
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
