// Independent closed-path checks in atomic units. Fixtures from opendf 44dc47bd,
// unitests/test_solvers/test_md/test_chin4a.cpp. See the path-integral theory for the action.
#include <Eigen/Cholesky>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>

#include "../check.h"
#include "core/math/Vector3.h"
#include "solver/pathintegral/Action.h"
#include "solver/pathintegral/Estimator.h"
#include "solver/pathintegral/PimdNptIntegrator.h"

namespace {
using namespace psiqmd::pimd;
using namespace psiqmd::pimd::pathintegral;

void near(Real actual, Real expected, Real tolerance, const std::string& field) {
    if (std::abs(actual - expected) <= tolerance) { return; }
    std::cerr << std::setprecision(16) << field << " expected " << expected << ", got " << actual << ", tolerance "
              << tolerance << '\n';
    throw std::runtime_error(field);
}

/// One-dimensional U(x) = k x^2 / 2.
struct Oscillator final : AbstractModel {
    Real              stiffness = 1;
    ModelCapabilities capabilities() const override { return {1}; }
    void              evaluate(ConfigurationView x, ModelResult out) override {
        out.gradient[0] = stiffness * x.position[0];
        out.energy      = .5 * out.gradient[0] * x.position[0];
    }
};

Settings nonuniform_g4() {
    Settings options{};
    options.beads      = 6;
    options.dt         = .02;
    options.integrator = "BCOCB";
    options.thermostat = {1 / 2.4, .2};
    options.action     = Action::g4t3v;
    options.split_t    = .2;
    options.split_v    = .5;
    options.split_c    = .25;
    return options;
}

// FixedBoxMatchesArchivedPPIMD. For these splits the incoming links are (.6,.6,1.8),
// the potential weights (1.5,.75,.75) and the squared-gradient weights (.095625,.1434375,.1434375).
void fixed_frame(Representation basis, bool scaled) {
    const Array mass{1.7};
    const Array x{.2, -.35, .6, .45, -.15, .8};
    auto        options = nonuniform_g4();
    options.basis       = basis;
    options.scaled      = scaled;
    const PimdParameters p(options, mass);
    PimdState            s(p);
    Oscillator           model;
    model.stiffness = .9;
    Evaluation primary(model, {1, 1, false, {true}}, p.beads);
    Evaluation probes(model, {1, 1, false, {true}}, p.beads);
    p.transform.to_modes(x, s.q);
    primary.bind(s.position, {}, {s.energy, s.gradient, {}, {}, {}});
    refresh_force(p, s, primary, probes, 0);
    const auto out = estimate(p, s, probes);

    // (w k + 2 c tau^2 k^2 / m) x for each bead, before projection and averaging.
    const Array sampling{.272916, -.2439045, .418122, .614061, -.1045305, .557496};
    for (std::size_t i = 0; i < x.size(); ++i) {
        near(s.gradient[i], .9 * x[i], 1e-12, "bare gradient");
        near(s.sampling[i], sampling[i], 1e-9, "G4 sampling gradient");
    }
    if (basis == Representation::staging) {
        const Array staging{.2, -.65, .2, 13. / 24, -.75, .6};
        const Array projected{.25236, -.04065075, .0595243125, .14996295, .107547375, .16461425};
        for (std::size_t i = 0; i < x.size(); ++i) {
            near(s.q[i], staging[i], 1e-12, "G4 staging coordinate");
            near(s.integration[i], projected[i], 1e-9, "G4 staging gradient");
        }
    } else {
        near(s.q[0], 1.55 / (scaled ? 6 : std::sqrt(6.)), 1e-12, "G4 centroid mode");
    }

    // The archive included 2G in V and G in each K, with G = tau^2 mean(c g^2/m).
    // PSiQMD reports those components separately and puts 3G in sc_grad_energy.
    constexpr Real correction = .0023814;
    near(out[0], .0964503 - 2 * correction, 1e-12, "G4 potential");
    near(out[1], -1.177595451851852 - correction, 1e-12, "G4 primitive kinetic energy");
    near(out[2], .2721871333333333 - correction, 1e-9, "G4 centroid-virial kinetic energy");
    near(out[4], 3 * correction, 1e-12, "G4 gradient energy");
}

// DefaultHarmonicTraceMatchesThreeNodeTransferMatrix. The unscaled orthonormal
// map preserves the Cartesian measure. Unit displacements give the columns of
// H = beta Hessian(U_spr + U_act), so Z = [det(H) product(tau l_s)]^(-1/2).
void harmonic_trace(std::size_t beads, Real residual) {
    constexpr Real beta = 4;
    const Array    mass{1};
    Settings       options{};
    options.beads      = beads;
    options.basis      = Representation::normal_mode;
    options.action     = Action::g4t3v;
    options.dt         = .02;
    options.integrator = "BCOCB";
    options.thermostat = {1 / beta, .2};
    const PimdParameters p(options, mass);
    PimdState            s(p);
    Oscillator           model;
    Evaluation           primary(model, {1, 1, false, {true}}, beads);
    Evaluation           probes(model, {1, 1, false, {true}}, beads);
    primary.bind(s.position, {}, {s.energy, s.gradient, {}, {}, {}});
    using Matrix = Eigen::Matrix<Real, Eigen::Dynamic, Eigen::Dynamic>;
    Matrix precision(beads, beads);
    for (std::size_t j = 0; j < beads; ++j) {
        s.q[j] = 1;
        refresh_force(p, s, primary, probes, 0);
        spring_gradient(p, s);
        for (std::size_t i = 0; i < beads; ++i) { precision(i, j) = beta * (s.integration[i] + s.work.spring[i]); }
        s.q[j] = 0;
    }
    check((precision - precision.transpose()).norm() < 1e-11, "asymmetric G4 harmonic precision");
    const Eigen::LLT<Matrix> factor(precision);
    check(factor.info() == Eigen::Success, "G4 harmonic precision is not positive definite");
    const auto cells     = beads / 3;
    const Real interval  = beta / cells;
    const Real log_links = cells * (2 * std::log(interval * .290886) + std::log(interval * .418228));
    const Real log_z     = -.5 * log_links - factor.matrixLLT().diagonal().array().log().sum();
    near(log_z + std::log(2 * std::sinh(beta / 2)), residual, 2e-12,
         "G4 log partition error at B=" + std::to_string(beads));
}

/// Two unit masses in a cubic cell, with U = exp(-1.3 r) at the nearest image.
struct PeriodicPair final : AbstractModel {
    ModelCapabilities capabilities() const override { return {1, true, true, false, true, CellVariation::Isotropic}; }
    void              validate_cell(ConstView cell) const override {
        check(cell[0] > 0 && cell[0] == cell[4] && cell[0] == cell[8], "expected a cubic cell");
    }
    void evaluate(ConfigurationView x, ModelResult out) override {
        Vector3 delta{};
        for (int i = 0; i < 3; ++i) { delta[i] = std::remainder(x.position[i] - x.position[i + 3], x.cell[4 * i]); }
        const Real r = vector3::norm(delta);
        out.energy   = std::exp(-1.3 * r);
        for (int i = 0; i < 3; ++i) {
            out.gradient[i]     = -1.3 * out.energy * delta[i] / r;
            out.gradient[i + 3] = -out.gradient[i];
            if (out.virial.empty()) { continue; }
            for (int j = 0; j < 3; ++j) { out.virial[3 * i + j] = out.gradient[i] * delta[j]; }
        }
    }
};

/// Independent (incoming link, potential weight, squared-gradient weight) per bead.
struct Weights {
    Real link;
    Real potential;
    Real squared;
};

Weights weights(Action action, std::size_t bead) {
    if (action == Action::ti) { return {1, 1, 1. / 24}; }
    if (action == Action::chin4a) { return bead % 2 ? Weights{1, 4. / 3, 1. / 9} : Weights{1, 2. / 3, 0}; }
    return {bead % 3 == 2 ? 1.8 : .6, bead % 3 ? .75 : 1.5, bead % 3 ? .1434375 : .095625};
}

// x[2*b+i] is the x coordinate of atom i on bead b. All pairs interact across
// the x face. The continuous bead path of each individual atom stays in one image.
Real path_energy(const Settings& options, ConstView x, Real log_volume_change) {
    const Real scale = std::exp(log_volume_change / 3);
    const auto n     = options.beads;
    Array      q(x.begin(), x.end());
    for (int atom = 0; atom < 2; ++atom) {
        Real anchor = x[atom];
        if (options.basis == Representation::normal_mode) {
            anchor = 0;
            for (std::size_t b = 0; b < n; ++b) { anchor += x[2 * b + atom] / n; }
        }
        for (std::size_t b = 0; b < n; ++b) {
            const auto i = 2 * b + atom;
            q[i] += (scale - 1) * (options.reduced ? anchor : x[i]);
        }
    }

    constexpr Real tau   = .4;
    Real           total = 0;
    for (std::size_t b = 0; b < n; ++b) {
        const auto w    = weights(options.action, b);
        const auto prev = (b + n - 1) % n;
        for (int atom = 0; atom < 2; ++atom) {
            const Real dx = q[2 * b + atom] - q[2 * prev + atom];
            total += dx * dx / (2 * tau * tau * w.link);
        }
        const Real r = q[2 * b] - q[2 * b + 1] + 4 * scale;
        const Real u = std::exp(-1.3 * r);
        total += w.potential * u + w.squared * tau * tau * 2 * (1.3 * u) * (1.3 * u);
    }
    return total / n;
}

// Embed the opendf periodic pairs along x in three dimensions. Zero momenta
// and Ek isolate the configurational pressure -d(U_spr + U_act)/d(log V) / V.
void periodic_pressure(Action action, Representation basis, bool scaled, bool reduced) {
    auto options       = action == Action::g4t3v ? nonuniform_g4() : Settings{};
    options.action     = action;
    options.beads      = action == Action::g4t3v ? 6 : 2;
    options.basis      = basis;
    options.scaled     = scaled;
    options.reduced    = reduced;
    options.integrator = "OACDB";
    options.dt         = .02;
    options.thermostat = {1 / (.4 * options.beads), .2};
    options.barostat =
        BarostatParameters{CellMode::Isotropic, CellMeasure::MTK, PressureDrive::Ek, .005, 15, options.thermostat};

    const Array          x{.2, 3.6, .5, 3.2, .3, 3.3, .35, 3.7, .4, 3.25, .15, 3.4};
    const Array          mass(6, 1);
    const PimdParameters p(options, mass);
    PimdState            s(p);
    s.cell        = {4, 0, 0, 0, 4, 0, 0, 0, 4};
    s.npt->volume = 64;
    for (std::size_t i = 0; i < 2 * p.beads; ++i) { s.position[3 * i] = x[i]; }
    p.transform.to_modes(s.position, s.q);
    PeriodicPair          model;
    constexpr Derivatives force{true, false, true};
    Evaluation            primary(model, {6, 3, true, force, CacheUse::path}, p.beads);
    Evaluation            probes(model, {6, 3, true, {true}, CacheUse::probe}, p.beads);
    primary.bind(s.position, s.cell, {s.energy, s.gradient, {}, s.virial, {}});
    primary.validate_cell();
    refresh_force(p, s, primary, probes, 0);
    initialize_pressure(p, s);

    constexpr Real    h        = 1e-5;
    const auto        coords   = ConstView(x).first(2 * p.beads);
    const Real        expected = -(path_energy(options, coords, h) - path_energy(options, coords, -h)) / (2 * h * 64);
    const std::string name     = action == Action::ti ? "TI" : action == Action::chin4a ? "Chin" : "G4";
    const auto        mode     = basis == Representation::staging ? " staging" : scaled ? " scaled" : " legacy";
    near(s.npt->int_pressure, expected, 2e-9, name + mode + (reduced ? " reduced" : " allmodes") + " pressure");
}
}  // namespace

int main() {
    fixed_frame(Representation::staging, false);
    fixed_frame(Representation::normal_mode, false);
    fixed_frame(Representation::normal_mode, true);
    // Three-node transfer matrix for beta*hbar*omega = 4, with the default G4 splits.
    harmonic_trace(6, 2.6752615541563e-4);
    harmonic_trace(12, 4.9332899804533e-6);
    harmonic_trace(24, 8.0430497025006e-8);
    for (auto action : {Action::ti, Action::chin4a, Action::g4t3v}) {
        for (bool reduced : {false, true}) {
            periodic_pressure(action, Representation::staging, false, reduced);
            periodic_pressure(action, Representation::normal_mode, false, reduced);
            periodic_pressure(action, Representation::normal_mode, true, reduced);
        }
    }
}
