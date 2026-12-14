// Single-bead BAOAB reference in atomic units. The thermostat temperature denotes k_B T.
#include <algorithm>
#include <array>
#include <cmath>

#include "../check.h"
#include "solver/md/MdIntegrator.h"

namespace {
using namespace psiqmd::pimd;

const Array             unit_mass{1};
constexpr Real          temperature = 1 / 0.8;
constexpr LangevinInput bath{temperature, 0.37};

void oscillator(MdState& state) {
    const Real x            = state.particles.position[0];
    state.force.energy[0]   = 0.5 * x * x;
    state.force.gradient[0] = x;
}

// Five Cartesian free particles isolate the O update. Use the opendf thermostat test seed,
// time step and initial momenta, with distinct physical masses to check the noise scale.
void thermal_draws() {
    std::array<std::uint32_t, RandomEngine::state_size> words{};
    for (std::size_t i = 0; i < words.size(); ++i) { words[i] = 112 + 217 * i; }
    std::seed_seq seed(words.begin(), words.end());
    RandomEngine  rng(seed);
    auto          initial_rng = rng;
    auto          reference   = rng;

    const Array        mass{1, 2, 3, 4, 5};
    constexpr Real     dt = 0.025;
    const MdParameters params(mass, dt, "BAOAB", bath);
    MdTrajectory       trajectory{RunState(0, 0), MdState(mass.size())};
    trajectory.run.rng = rng;
    auto& state        = trajectory.state;
    Array sampled(mass.size());
    sample_momenta(mass, temperature, sampled, initial_rng);
    for (std::size_t i = 0; i < mass.size(); ++i) { state.particles.momentum[i] = -0.5 + (i + 5) * 1.3 / 9; }
    const auto initial       = state.particles.momentum;
    const auto free_particle = [&] {
        state.force.energy[0] = 0;
        std::fill(state.force.gradient.begin(), state.force.gradient.end(), 0);
    };
    free_particle();
    integrate_md_step(params, trajectory, free_particle);

    const Real decay = std::exp(-0.37 * dt);
    Real       error = 0;
    for (std::size_t i = 0; i < mass.size(); ++i) {
        const Real u     = (reference() + 0.5) * 0x1p-32;
        const Real v     = (reference() + 0.5) * 0x1p-32;
        const Real noise = std::sqrt(-2 * std::log(u)) * std::cos(2 * std::acos(-1.) * v);
        const Real draw  = std::sqrt(mass[i] * temperature) * noise;
        check(std::abs(sampled[i] - draw) < 1e-13, "Maxwell momentum or draw order");
        const Real p = decay * initial[i] + std::sqrt(1 - decay * decay) * draw;
        const Real x = dt * (initial[i] + p) / (2 * mass[i]);
        check(std::abs(state.particles.position[i] - x) < 1e-13, "OU step must separate equal half drifts");
        error = std::hypot(error, state.particles.momentum[i] - p);
    }
    check(error < 1e-13, "Ornstein-Uhlenbeck momentum update");
    check(initial_rng == reference && trajectory.run.rng == reference,
          "expected two mt19937 words per Cartesian momentum");
}

struct Point {
    Real x;
    Real p;
};

// The same engine state fixes the additive noise in each probe. The default mt19937
// starts with 3499211612 and 581869302, giving the scalar midpoint Box-Muller draw below.
Point probe(const MdParameters& params, Point start) {
    MdTrajectory trajectory{RunState(0, 0), MdState(1)};
    trajectory.run.rng          = RandomEngine{};
    auto& state                 = trajectory.state;
    state.particles.position[0] = start.x;
    state.particles.momentum[0] = start.p;
    oscillator(state);
    int calls = 0;
    integrate_md_step(params, trajectory, [&] {
        ++calls;
        oscillator(state);
    });
    check(calls == 1 && state.force.gradient[0] == state.particles.position[0], "BAOAB final force refresh");
    return {state.particles.position[0], state.particles.momentum[0]};
}

// For unit mass and stiffness, a = 1 - h^2/4 > 0. The first kick and drift map
// T diag(1,a) to T diag(a,1), invariant under the OU step. The final drift and
// kick recover T diag(1,a). Test the actual map A and noise response B against this fixed point.
void covariance(Real dt) {
    const MdParameters params(unit_mass, dt, "BAOAB", bath);
    const Point        zero = probe(params, {0, 0});
    const Point        pos  = probe(params, {1, 0});
    const Point        mom  = probe(params, {0, 1});
    constexpr Real     draw = 0.42190827281960575;
    const Point        b{zero.x / draw, zero.p / draw};
    const Point        x{pos.x - zero.x, pos.p - zero.p};
    const Point        p{mom.x - zero.x, mom.p - zero.p};
    const Real         xx = temperature;
    const Real         pp = temperature * (1 - dt * dt / 4);

    // Relative Frobenius norm of A C A^T + B B^T - C, matching the opendf single-bead test.
    const Real dx       = xx * x.x * x.x + pp * p.x * p.x + b.x * b.x - xx;
    const Real dp       = xx * x.p * x.p + pp * p.p * p.p + b.p * b.p - pp;
    const Real cross    = xx * x.x * x.p + pp * p.x * p.p + b.x * b.p;
    const Real residual = std::sqrt(dx * dx + dp * dp + 2 * cross * cross) / std::hypot(xx, pp);
    std::cout << "BAOAB dt " << dt << " relative covariance residual " << residual << '\n';
    check(residual < 2e-11, "BAOAB covariance identity");
}

void equilibrium() {
    // At h = 0.8 the two eigenvalues have modulus exp(-gamma*h/2).
    // From rest the transient covariance after 100 steps is of order exp(-29.6).
    constexpr Real     dt = 0.8;
    const MdParameters params(unit_mass, dt, "BAOAB", bath);
    constexpr int      replicas = 8192;
    Real               xx = 0, pp = 0, xp = 0;
    Real               x = 0, p = 0;
    for (std::uint64_t id = 0; id < replicas; ++id) {
        MdTrajectory trajectory{RunState(2026, id), MdState(1)};
        auto&        state = trajectory.state;
        oscillator(state);
        for (Step step = 1; step <= 100; ++step) {
            integrate_md_step(params, trajectory, [&] { oscillator(state); });
        }
        const Real q = state.particles.position[0];
        const Real r = state.particles.momentum[0];
        x += q;
        p += r;
        xx += q * q;
        pp += r * r;
        xp += q * r;
    }
    // One endpoint per independent trajectory. For a centered Gaussian of variance v,
    // the second moment has standard error v sqrt(2/N). Use five standard errors throughout.
    const Real vx = temperature;
    const Real vp = temperature * (1 - dt * dt / 4);
    const Real se = std::sqrt(2.0 / replicas);
    std::cout << "BAOAB second moments x " << xx / replicas << " (SE " << vx * se << "), p " << pp / replicas << " (SE "
              << vp * se << ")\n";
    check(std::abs(x / replicas) < 5 * std::sqrt(vx / replicas), "harmonic mean position");
    check(std::abs(p / replicas) < 5 * std::sqrt(vp / replicas), "harmonic mean momentum");
    check(std::abs(xx / replicas - vx) < 5 * vx * se, "harmonic position variance");
    check(std::abs(pp / replicas - vp) < 5 * vp * se, "finite-step harmonic momentum variance");
    check(std::abs(xp / replicas) < 5 * std::sqrt(vx * vp / replicas), "harmonic position-momentum covariance");
}
}  // namespace

int main() {
    try {
        thermal_draws();
        // Direct affine-map evaluation at h = 0.8 with the fixed default-engine draw.
        const auto end = probe(MdParameters(unit_mass, 0.8, "BAOAB", bath), {0.375, -0.625});
        check(std::abs(end.x + 0.03945524509192769) < 1e-13, "fixed-noise harmonic BAOAB position");
        check(std::abs(end.p + 0.24535601469304824) < 1e-13, "fixed-noise harmonic BAOAB momentum");
        for (Real dt : {0.2, 0.4, 0.8}) { covariance(dt); }
        equilibrium();
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
