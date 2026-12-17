// Closed harmonic paths with prescribed Cartesian coordinates. Unit mass, beta=P,
// V=3*x*x/2, so that the exact Hessian is 3 and every link has unit duration.
#include <cmath>
#include <iostream>
#include <limits>
#include <stdexcept>

#include "../check.h"
#include "solver/pathintegral/Action.h"
#include "solver/pathintegral/Estimator.h"

namespace {
using namespace psiqmd::pimd;
using namespace psiqmd::pimd::pathintegral;
struct Oscillator final : AbstractModel {
    int               calls = 0;
    bool              fail  = false;
    ModelCapabilities capabilities() const override { return {1}; }
    void              evaluate(ConfigurationView x, ModelResult y) override {
        ++calls;
        if (fail) { throw std::runtime_error("probe failure"); }
        y.energy      = 1.5 * x.position[0] * x.position[0];
        y.gradient[0] = 3 * x.position[0];
    }
};
void close(Real value, Real expected, Real tolerance = 1e-11) {
    if (!(std::abs(value - expected) < tolerance)) {
        std::cerr << "estimator expected " << expected << ", got " << value << ", difference " << value - expected
                  << ", tolerance " << tolerance << '\n';
        throw std::runtime_error("incorrect estimator");
    }
}
void verify(Action action, Ppi ppi) {
    const Array mass{1};
    const bool  three = action == Action::g4t3v;
    const Array x     = three ? Array{1, 3, 2} : Array{1, 3, 2, 0};
    const auto  n     = x.size();
    Settings    settings{};
    settings.dt         = .02;
    settings.integrator = "BCOCB";
    settings.beads      = n;
    settings.thermostat = {1. / n, .2};
    settings.ppi        = ppi;
    settings.action     = action;
    settings.split_t = settings.split_c = settings.split_v = 1. / 3;
    PimdParameters p(settings, mass);
    PimdState      s(p);
    Oscillator     model;
    Evaluation     primary(model, {1, 1, false, {true}}, n), probes(model, {1, 1, false, {true}}, n);
    p.transform.to_modes(x, s.q);
    primary.bind(s.position, {}, {s.energy, s.gradient, {}, {}, {}});
    refresh_force(p, s, primary, probes, 0);
    const auto saved = s;
    const auto start = model.calls;
    const auto out   = estimate(p, s, probes);
    if (action == Action::trotter) {
        close(out[0], 5.25);
        close(out[1], -.75);
        close(out[2], 2);
        close(out[3], 0);
        check(start == 4 && model.calls == (ppi == Ppi::full ? 20 : 4), "unexpected PPI evaluation count");
        close(out[4], ppi == Ppi::off ? 0 : 5.25);
        for (int i : {5, 6, 7}) { close(out[i], ppi == Ppi::full ? 3.75 : 0, i == 6 ? 1e-7 : 1e-9); }
    } else {
        // Equal G4 times, potential and squared-gradient fractions give c=1/24.
        Real energy = 0, G = 0, H = 0, hess = 0, potential = 0;
        for (std::size_t b = 0; b < n; ++b) {
            const Real w = action == Action::chin4a ? (b % 2 ? 4. / 3 : 2. / 3) : 1;
            const Real c = action == Action::chin4a ? (b % 2 ? 1. / 9 : 0) : 1. / 24;
            const Real u = x[b] - (three ? 2 : 1.5);
            close(s.gradient[b], 3 * x[b]);
            close(s.sampling[b], (3 * w + 18 * c) * x[b], 1e-9);
            potential += 1.5 * w * x[b] * x[b] / n;
            energy += 27 * c * x[b] * x[b] / n;
            G += 9 * c * x[b] * u;
            H += 18 * c * u * u;
            hess += 3 * w * u * u / n;
        }
        close(out[0], potential);
        close(out[4], energy);
        close(out[5], G, 1e-9);
        close(out[6], H, 1e-7);
        close(out[7], hess, 1e-9);
    }
    if (action != Action::trotter || ppi == Ppi::full) {
        model.fail = true;
        reject<std::runtime_error>("probe failure", [&] { estimate(p, s, probes); });
    }
    check(saved.q == s.q && saved.p == s.p && saved.position == s.position && saved.energy == s.energy &&
              saved.gradient == s.gradient && saved.sampling == s.sampling && saved.integration == s.integration,
          "probe overwrote propagation");
}

// Atomic units. Use the true centroid of the three opendf PPIFiniteDifference
// configurations. A nonunit imaginary-time step distinguishes sums from means.
struct Polynomial final : AbstractModel {
    bool              quartic = false;
    int               fail_at = -1;
    int               calls   = 0;
    ModelCapabilities capabilities() const override { return {1}; }
    void              evaluate(ConfigurationView cfg, ModelResult out) override {
        if (++calls == fail_at) { throw std::runtime_error("interrupted PPI probe"); }
        out.energy = 0;
        for (std::size_t d = 0; d < cfg.position.size(); ++d) {
            const Real x    = cfg.position[d];
            out.gradient[d] = quartic ? x * x * x : 1.3 * x;
            out.energy += x * out.gradient[d] / (quartic ? 4 : 2);
        }
    }
};

void ppi_polynomial(bool quartic) {
    const Array    mass{1.7, 2.3};
    const Array    x{.4, -.8, 1.2, .6, -.5, 1.1};  // [bead, coordinate], bohr
    const Array    centroid{1.1 / 3, .9 / 3};
    constexpr Real factor = .6 * .6 * .6 / 24;
    // Differentiate A=sum_d g_d^2/m_d along x+alpha*u, u=x-centroid.
    Sample exact{};
    for (std::size_t i = 0; i < x.size(); ++i) {
        const Real u     = x[i] - centroid[i % 2];
        const Real g     = quartic ? std::pow(x[i], 3) : 1.3 * x[i];
        const Real dg    = (quartic ? 3 * x[i] * x[i] : 1.3) * u;
        const Real ddg   = quartic ? 6 * x[i] * u * u : 0;
        const Real scale = factor / mass[i % 2];
        exact[4] += scale * g * g;
        exact[5] += scale * 2 * g * dg;
        exact[6] += scale * 2 * (dg * dg + g * ddg);
        exact[7] += u * dg / 3;
    }
    Settings settings{};
    settings.dt         = .02;
    settings.integrator = "BCOCB";
    settings.beads      = 3;
    settings.thermostat = {1 / 1.8, .2};
    settings.ppi        = Ppi::full;
    Polynomial model;
    model.quartic = quartic;
    PimdParameters p(settings, mass);
    PimdState      s(p);
    Evaluation     primary(model, {2, 1, false, {true}}, 3);
    Evaluation     probes(model, {2, 1, false, {true}}, 3);
    p.transform.to_modes(x, s.q);
    primary.bind(s.position, {}, {s.energy, s.gradient, {}, {}, {}});
    refresh_force(p, s, primary, probes, 0);
    const auto saved = s;
    if (quartic) {
        // Central differences of the cubic gradient and its square have a
        // nonzero second-order term in all three derivative channels here.
        Sample previous{};
        for (Real step : {.004, .002, .001}) {
            p.fd_eps1st    = step;
            p.fd_eps2nd    = step;
            const auto out = estimate(p, s, probes);
            for (int i : {5, 6, 7}) {
                const Real error = std::abs(out[i] - exact[i]);
                if (step < .004) {
                    check(error > .24 * previous[i] && error < .26 * previous[i], "quartic PPI convergence");
                }
                previous[i] = error;
            }
        }
    }
    p.fd_eps1st = 1e-5;
    p.fd_eps2nd = 1e-4;
    // Fail after the first derivative and part of the second probe, then retry.
    model.fail_at = model.calls + 8;
    reject<std::runtime_error>("interrupted PPI probe", [&] { estimate(p, s, probes); });
    check(saved.q == s.q && saved.p == s.p && saved.position == s.position && saved.energy == s.energy &&
              saved.gradient == s.gradient && saved.sampling == s.sampling && saved.integration == s.integration,
          "partial PPI probe changed propagation");
    const auto out = estimate(p, s, probes);
    close(out[4], exact[4], 1e-12);
    close(out[5], exact[5], 1e-9);
    close(out[6], exact[6], 1e-7);
    close(out[7], exact[7], 1e-9);
}

// Synthetic one-ulp separation, as in opendf NearlyEqualLargeGradientsAvoidSubtractingSquares.
// Only the positive displacement of bead 1 changes the supplied gradient.
void ppi_cancellation() {
    struct LargeGradient final : AbstractModel {
        ModelCapabilities capabilities() const override { return {1}; }
        void              evaluate(ConfigurationView cfg, ModelResult out) override {
            out.energy      = 1e8 * cfg.position[0];
            out.gradient[0] = cfg.position[0] > 1 ? std::nextafter(1e8, std::numeric_limits<Real>::infinity()) : 1e8;
        }
    } model;
    const Array mass{1};
    Settings    settings{};
    settings.dt         = .02;
    settings.integrator = "BCOCB";
    settings.beads      = 2;
    settings.thermostat = {.5, .2};
    settings.ppi        = Ppi::full;
    settings.fd_eps1st  = 1;
    PimdParameters p(settings, mass);
    PimdState      s(p);
    s.q = {-1, 2};
    Evaluation primary(model, {1, 1, false, {true}}, 2);
    Evaluation probes(model, {1, 1, false, {true}}, 2);
    primary.bind(s.position, {}, {s.energy, s.gradient, {}, {}, {}});
    refresh_force(p, s, primary, probes, 0);
    const Real ulp = std::ldexp(1., -26);
    close(estimate(p, s, probes)[5], ulp * (2e8 + ulp) * 1.001 / 48, 1e-14);
}

// A cell-only operation changes the force constant from 3 to 4. The central
// square still uses the last force. Both displaced records use the new cell.
void changed_cell() {
    struct CellModel final : AbstractModel {
        int               calls = 0;
        ModelCapabilities capabilities() const override { return {1, true}; }
        void              evaluate(ConfigurationView x, ModelResult y) override {
            ++calls;
            y.gradient[0] = x.cell[0] * x.position[0];
            y.energy      = .5 * y.gradient[0] * x.position[0];
        }
    } model;
    const Array mass{1};
    Settings    settings{};
    settings.dt         = .02;
    settings.integrator = "BCOCB";
    settings.beads      = 2;
    settings.thermostat = {.5, .2};
    settings.ppi        = Ppi::full;
    settings.fd_eps2nd  = .01;
    PimdParameters p(settings, mass);
    PimdState      s(p);
    s.cell = {3};
    s.q    = {-1, 2};
    Evaluation primary(model, {1, 1, true, {true}}, 2), probes(model, {1, 1, true, {true}}, 2);
    primary.bind(s.position, s.cell, {s.energy, s.gradient, {}, {}, {}});
    refresh_force(p, s, primary, probes, 0);
    s.cell[0]      = 4;
    const auto out = estimate(p, s, probes);
    check(model.calls == 10 && s.gradient == Array{-3, 3}, "center refreshed at changed cell");
    close(out[4], .75);
    close(out[5], 64. / 24, 1e-9);
    const Real scale = 1.001 / .01;
    close(out[6], (28 * scale * scale + 64) / 24, 1e-8);
    close(out[7], 4, 1e-9);
}
}  // namespace
int main() {
    ppi_polynomial(false);
    ppi_polynomial(true);
    ppi_cancellation();
    changed_cell();
    for (auto ppi : {Ppi::off, Ppi::free_energy, Ppi::full}) { verify(Action::trotter, ppi); }
    for (auto action : {Action::ti, Action::chin4a, Action::g4t3v}) { verify(action, Ppi::off); }
}
