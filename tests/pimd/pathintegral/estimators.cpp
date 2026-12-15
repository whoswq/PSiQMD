// Closed harmonic paths with prescribed Cartesian coordinates. Unit mass, beta=P,
// V=3*x*x/2, so that the exact Hessian is 3 and every link has unit duration.
#include <cmath>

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
    check(std::abs(value - expected) < tolerance, "incorrect harmonic contraction");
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
    changed_cell();
    for (auto ppi : {Ppi::off, Ppi::free_energy, Ppi::full}) { verify(Action::trotter, ppi); }
    for (auto action : {Action::ti, Action::chin4a, Action::g4t3v}) { verify(action, Ppi::off); }
}
