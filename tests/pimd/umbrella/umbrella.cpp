// Independent force and pressure limits for a single operator insertion.
#include <algorithm>
#include <cmath>
#include <string>

#include "../check.h"
#include "solver/pathintegral/Action.h"
#include "solver/pathintegral/PimdNptIntegrator.h"
#include "solver/pathintegral/PimdNvtIntegrator.h"

namespace {
using namespace psiqmd::pimd;
using namespace psiqmd::pimd::pathintegral;
using input::Json;

void near(Real a, Real b, const char* label, Real tolerance = 1e-12) {
    check(std::abs(a - b) <= tolerance * (1 + std::abs(b)), label);
}

bias::UmbrellaInput window(const System& system, std::size_t beads, bool cyclic, Real center, Real stiffness) {
    const bool periodic            = system.dimension == 3;
    Json       node                = Json::parse(R"({
        "window_id":0, "coordinate_layout":"generalized_coordinates",
        "reaction_coordinate":{"type":"coordinate_component", "coordinate_index":0},
        "bias":{"type":"harmonic"}, "placement":{"type":"cyclic_single_insertion_marginal"}
    })");
    node["bias"]["center"]         = center;
    node["bias"]["force_constant"] = stiffness;
    if (!cyclic) {
        node["placement"] = {
            {"type",       "single_bead_post_quantization"},
            {"bead_index", beads - 1                      }
        };
    }
    if (periodic) {
        node["coordinate_layout"]   = "cartesian_atoms";
        node["reaction_coordinate"] = {
            {"type",  "distance"},
            {"atoms", {0, 1}    }
        };
    }
    return bias::read_umbrella(node, system, beads, periodic, periodic);
}

void cyclic() {
    const System                          system{1, {2}, {}, {}};
    Array                                 x{-.31, .08, .24, -.13};
    const Array                           g{2, 4, 6, 8};
    const Real                            beta = 7.5;
    bias::HarmonicSingleInsertionUmbrella bias(window(system, 4, true, .05, 4), 4, beta, system.physical_mass);
    auto                                  sample = g;
    bias.apply(x, {}, g, sample);
    const auto frame = bias.frame();
    // Explicit four-term sum from opendf cyclic_marginal_umbrella_reference.py.
    near(beta * frame.energy, .5418530377655668, "log-mean-exp");
    auto energy = [&](Array path) {
        Real sum = 0;
        for (Real v : path) { sum += std::exp(-2 * beta * (v - .05) * (v - .05)); }
        return -std::log(sum / 4) / beta;
    };
    for (int i = 0; i < 4; ++i) {
        auto plus  = x;
        auto minus = x;
        plus[i] += 1e-6;
        minus[i] -= 1e-6;
        const Real derivative = (energy(plus) - energy(minus)) / 2e-6;
        check(std::abs((sample[i] - g[i]) / 4 - derivative) < 3e-10, "raw gradient factor");
        near(frame.projection[i], -g[i] / 2, "physical force projection");
    }
    std::rotate(x.begin(), x.begin() + 1, x.end());
    auto shifted = g;
    bias.apply(x, {}, g, shifted);
    near(bias.frame().energy, frame.energy, "cyclic permutation");
    for (int i = 0; i < 4; ++i) {
        const int j = (i + 1) % 4;
        near(shifted[i] - g[i], sample[j] - g[j], "gradient covariance");
    }
    bias::HarmonicSingleInsertionUmbrella strong(window(system, 4, true, 10, 10000), 4, beta, system.physical_mass);
    strong.apply(x, {}, g, shifted);
    near(strong.frame().effective_beads, 1, "concentrated weights");
    near(strong.frame().entropy, 0, "posterior underflow");
}

struct Harmonic final : AbstractModel {
    int               calls = 0;
    ModelCapabilities capabilities() const override { return {1, true, true, false, true, CellVariation::Isotropic}; }
    void              evaluate(ConfigurationView x, ModelResult out) override {
        ++calls;
        out.energy = 0;
        std::fill(out.virial.begin(), out.virial.end(), 0);
        for (std::size_t i = 0; i < x.position.size(); ++i) {
            out.gradient[i] = x.position[i];
            out.energy += .5 * x.position[i] * x.position[i];
            if (!out.virial.empty()) { out.virial[4 * (i % 3)] += x.position[i] * x.position[i]; }
        }
    }
};

// The two bonds have lengths 1 and 3. For z=2, kappa=2, both B_s=1.
// In reduced mode the bond in the coupled row is 1 (staging) or 2 (centroid).
Real pressure(Representation basis, bool scaled, bool reduced, bool cyclic, Real stiffness) {
    const System system{3, Array(6, 1), {}, {}};
    Settings     opt{};
    opt.beads      = 2;
    opt.dt         = .01;
    opt.integrator = "OACDB";
    opt.thermostat = {.5, .2};
    opt.barostat   = BarostatParameters{
        CellMode::Isotropic, CellMeasure::MTK, PressureDrive::kT, .003, 50, {.5, .1}
    };
    opt.ppi      = Ppi::free_energy;
    opt.basis    = basis;
    opt.scaled   = scaled;
    opt.reduced  = reduced;
    opt.umbrella = window(system, 2, cyclic, 2, stiffness);
    PimdParameters p(opt, system.physical_mass);
    PimdState      s(p);
    s.cell        = {10, 0, 0, 0, 10, 0, 0, 0, 10};
    s.npt->volume = 1000;
    s.position    = {0, 0, 0, 1, 0, 0, 0, 0, 0, 3, 0, 0};
    p.transform.to_modes(s.position, s.q);
    Harmonic   model;
    Evaluation force(model,
                     {
                         6, 3, true, {true, false, true}
    },
                     2);
    force.bind(s.position, s.cell, {s.energy, s.gradient, {}, s.virial, {}});
    refresh_force(p, s, force, force, 0);
    initialize_pressure(p, s);
    near(s.umbrella->frame().energy, .5 * stiffness, "one bias");
    near(s.sampling[3] - s.gradient[3], cyclic ? -stiffness : 0, "bead 0");
    near(s.sampling[9] - s.gradient[9], cyclic ? stiffness : 2 * stiffness, "bead 1");
    near(s.umbrella->frame().projection.back(), -3, "unbiased projection");
    check(model.calls == 2, "no extra PES calls");
    return s.npt->int_pressure;
}

void single_bead() {
    const System system{1, {1}, {}, {}};
    Settings     opt{};
    opt.beads      = 1;
    opt.dt         = .15;
    opt.integrator = "BAOAB";
    opt.thermostat = {.5, 1};
    opt.ppi        = Ppi::free_energy;
    // U=x^2/2, B=(x-1)^2. The exact configurational marginal of BAOAB
    // has mean 2/3 and variance 1/6. Use independent trajectory endpoints.
    constexpr int count    = 1024;
    Real          sum      = 0;
    Real          variance = 0;
    for (bool cyclic : {false, true}) {
        opt.umbrella = window(system, 1, cyclic, 1, 2);
        PimdParameters p(opt, system.physical_mass);
        Real           total  = 0;
        Real           spread = 0;
        for (int id = 0; id < count; ++id) {
            PimdTrajectory path{RunState(919, id), PimdState(p)};
            auto&          s = path.state;
            Harmonic       model;
            Evaluation     force(model, {1, 1, false, {true}}, 1);
            force.bind(s.position, {}, {s.energy, s.gradient, {}, {}, {}});
            refresh_force(p, s, force, force, 0);
            for (int n = 0; n < 160; ++n) { integrate_nvt(p, path, force, force); }
            check(model.calls == 161, "one force per BAOAB step");
            total += s.position[0];
            spread += std::pow(s.position[0] - 2. / 3, 2);
        }
        if (cyclic) { check(sum == total && variance == spread, "one-bead placement equivalence"); }
        sum      = total;
        variance = spread;
    }
    check(std::abs(sum / count - 2. / 3) < 5 / std::sqrt(6. * count), "biased harmonic mean");
    check(std::abs(variance / count - 1. / 6) < 5 * std::sqrt(2. / count) / 6, "biased harmonic variance");
}
}  // namespace

int main() {
    cyclic();
    single_bead();
    for (auto basis : {Representation::staging, Representation::normal_mode}) {
        for (bool scaled : {false, true}) {
            if (scaled && basis == Representation::staging) { continue; }
            for (bool reduced : {false, true}) {
                for (bool cyclic : {false, true}) {
                    const Real dp =
                        pressure(basis, scaled, reduced, cyclic, 2) - pressure(basis, scaled, reduced, cyclic, 0);
                    const Real expected =
                        reduced ? (cyclic ? 0 : (basis == Representation::staging ? 2 : 4)) : (cyclic ? 2 : 6);
                    near(-3000 * dp, expected, "biased pressure increment");
                }
            }
        }
    }
}
