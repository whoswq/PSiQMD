// Independent checks of the canonical maps, link action and implicit midpoint identity.
#include <cmath>
#include <numeric>

#include "../check.h"
#include "solver/pathintegral/Action.h"
#include "solver/pathintegral/PimdNvtIntegrator.h"

namespace {
using namespace psiqmd::pimd;
using namespace psiqmd::pimd::pathintegral;

void close(Real actual, Real expected, const char* message) {
    check(std::abs(actual - expected) <= 2e-12 * (1 + std::abs(expected)), message);
}

Real pairing(ConstView a, ConstView b) { return std::inner_product(a.begin(), a.end(), b.begin(), 0.); }

void exercise(std::size_t n, Representation basis, bool scaled, bool weighted) {
    Settings settings{};
    settings.beads         = n;
    settings.basis         = basis;
    settings.scaled        = scaled;
    settings.action        = weighted ? Action::g4t3v : Action::trotter;
    settings.split_t       = .25;
    settings.dt            = .273;
    settings.integrator    = "BCOCB";
    settings.thermostat    = {.4, .3, 2};
    const Array          m = {1., 2.5};
    const PimdParameters params(settings, m);
    const auto&          t = params.transform;
    PimdState            state(params);
    Array                x(2 * n);
    Array                px(2 * n);
    for (std::size_t k = 0; k < 2 * n; ++k) {
        x[k]  = std::cos(.43 * k) + 1.3;
        px[k] = std::sin(.79 * k) - .4;
    }
    t.to_modes(x, state.q);
    t.momentum_from_beads(px, state.p);
    t.project_gradient(px, state.integration);
    t.to_beads(state.q, state.position);
    t.momentum_to_beads(state.p, state.gradient);
    for (std::size_t k = 0; k < 2 * n; ++k) {
        close(state.position[k], x[k], "coordinate round trip");
        close(state.gradient[k], px[k], "momentum round trip");
    }
    close(pairing(state.p, state.q), pairing(px, x), "canonical one-form");
    close(pairing(state.integration, state.q), pairing(px, x) / n, "averaged chain rule");

    // Assemble the spring directly from the bead links, irrespective of the propagation basis.
    Array g(2 * n);
    Real  energy = 0;
    for (std::size_t i = 0; i < n; ++i) {
        const Real link = weighted ? (i % 3 == 2 ? 1.5 : .75) : 1;
        close(params.links[i], link, "incoming link length");
        for (std::size_t j = 0; j < 2; ++j) {
            const auto k     = 2 * i + j;
            const auto prev  = 2 * ((i + n - 1) % n) + j;
            const Real delta = x[k] - x[prev];
            const Real grad  = m[j] * n * .16 * delta / link;
            energy += .5 * grad * delta;
            g[k] += grad;
            g[prev] -= grad;
        }
    }
    spring_gradient(params, state);
    close(spring_energy(params, state), energy, "weighted spring energy");
    t.momentum_to_beads(state.work.spring, state.gradient);
    for (std::size_t k = 0; k < 2 * n; ++k) { close(state.gradient[k], g[k], "spring Laplacian"); }

    const Array initial_q = state.q;
    const Array initial_p = state.p;
    const Array initial_g = state.work.spring;
    cayley_half(params, state);
    cayley_half(params, state);
    spring_gradient(params, state);
    // A complete Cayley map solves the implicit midpoint equations of the free path.
    for (std::size_t k = 0; k < 2 * n; ++k) {
        close(state.q[k] - initial_q[k], .5 * settings.dt * (initial_p[k] + state.p[k]) / t.mass[k], "midpoint drift");
        close(state.p[k] - initial_p[k], -.5 * settings.dt * (initial_g[k] + state.work.spring[k]), "midpoint kick");
    }

    PimdTrajectory trial{RunState(812, 2), PimdState(params)};
    auto           engine = trial.run.rng;
    trial.run.next_step   = 2;
    particle_bath(params, trial);
    check(engine == trial.run.rng, "unscheduled path thermostat consumed draws");
    trial.run.next_step = 3;
    particle_bath(params, trial);
    for (std::size_t i = 0; i < n; ++i) {
        Real gamma = settings.thermostat.gamma;
        if (i) { gamma = basis == Representation::normal_mode ? std::sqrt(t.omega2[i]) : std::sqrt(Real(n)) * .4; }
        const Real decay = std::exp(-gamma * settings.dt);
        for (std::size_t j = 0; j < 2; ++j) {
            const auto k     = 2 * i + j;
            const Real width = std::sqrt((1 - decay * decay) * t.mass[k] * .4);
            close(trial.state.p[k], width * gaussian(engine), "mode thermostat noise");
        }
    }
    check(engine == trial.run.rng, "mode thermostat draw count");
}

void imported_basis() {
    const Array     m = {2};
    const Transform staging(Representation::staging, false, Array{1, 1}, m, 1);
    Array           p(2);
    staging.momentum_to_beads(Array{1, 4}, p);
    check(p == Array{-3, 4}, "two-bead canonical staging momentum");
    reject("overlapping", [&] { staging.to_modes(p, p); });
    reject("storage", [&] { staging.momentum_from_beads(Array{1}, p); });
    reject("unit link", [&] { Transform(Representation::normal_mode, true, Array{2}, m, 1); });
    const Transform normal(Representation::normal_mode, true, Array{1, 1}, m, 1);
    Array           pi(2);
    normal.momentum_from_beads(p, pi);
    close(pi[0], 1, "scaled total momentum");
    close(pi[1], 7, "Nyquist sign and scale");

    Transform weighted(Representation::normal_mode, true, Array{.75, .75, 1.5}, m, 1);
    auto      saved = weighted.modes;
    // A sign change in an excited mode is allowed, a swap of different frequencies is not.
    for (int j = 3; j < 6; ++j) { saved[j] *= -1; }
    weighted.restore_modes(saved);
    check(weighted.modes == saved, "restored eigensystem");
    for (int j = 3; j < 6; ++j) { std::swap(saved[j], saved[j + 3]); }
    reject("links", [&] { weighted.restore_modes(saved); });
    saved[0] = 0;
    reject("orthogonal", [&] { weighted.restore_modes(saved); });
    reject("shape", [&] { weighted.restore_modes(p); });
}

}  // namespace

int main() {
    for (int n : {1, 2, 3, 4, 5, 6, 9, 16}) {
        exercise(n, Representation::primitive, false, false);
        for (bool weighted : {false, true}) {
            if (weighted && n % 3) { continue; }
            exercise(n, Representation::staging, false, weighted);
            exercise(n, Representation::normal_mode, false, weighted);
            exercise(n, Representation::normal_mode, true, weighted);
        }
    }
    imported_basis();
}
