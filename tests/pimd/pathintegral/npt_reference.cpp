// Single-bead reduction and independent pressure checks in all coupled bases.
#include <cmath>
#include <string>
#include <string_view>

#include "../check.h"
#include "solver/md/MdNptIntegrator.h"
#include "solver/pathintegral/Action.h"
#include "solver/pathintegral/PimdNptIntegrator.h"

namespace {
using namespace psiqmd::pimd;
namespace pi = psiqmd::pimd::pathintegral;

constexpr Real      dt        = .032;
constexpr Real      kT        = .6;
constexpr Real      stiffness = 1.25;
const Array         mass{1.3, 1.3, 1.3};
const Array         box{7, 0, 0, 0, 8, 0, 0, 0, 9};
const LangevinInput particles{kT, .25, 2};
const char*         methods[] = {"OABCD", "OACDB",    "OCDAB",   "ODABC",      "OADBC",
                                 "OABDC", "U_Middle", "U_BCOCB", "GROMACS_vv", "GROMACS_vv_avek"};

void near(Real actual, Real reference, const char* field) {
    check(std::abs(actual - reference) <= 1e-12 * (1 + std::abs(reference)), field);
}
void compare(ConstView actual, ConstView reference, const char* field) {
    check(actual.size() == reference.size(), field);
    for (std::size_t i = 0; i < actual.size(); ++i) { near(actual[i], reference[i], field); }
}

// A cell-dependent test potential with an off-diagonal affine derivative.
class Model final : public AbstractModel {
   public:
    ModelCapabilities capabilities() const override { return {1, true, true, false, true, CellVariation::Triclinic}; }
    void validate_cell(ConstView h) const override { check(matrix3::determinant(matrix3::from_view(h)) > 0, "volume"); }
    void evaluate(ConfigurationView cfg, ModelResult out) override {
        ++calls;
        const auto x = cfg.position;
        out.energy   = .2 * cfg.cell[3];
        for (int i = 0; i < 3; ++i) {
            out.gradient[i] = stiffness * x[i];
            out.energy += .5 * stiffness * x[i] * x[i];
            if (out.virial.empty()) { continue; }
            for (int j = 0; j < 3; ++j) {
                out.virial[3 * i + j] = stiffness * x[i] * x[j] + (i == 1 ? .2 * cfg.cell[3 * j] : 0);
            }
        }
    }
    std::size_t calls = 0;
};

struct Path {
    pi::PimdParameters params;
    pi::PimdTrajectory trajectory;
    Model              model;
    Evaluation         primary;
    Evaluation         probes;

    Path(const pi::Settings& settings)
        : params(settings, mass),
          trajectory{
              RunState(567, 3), pi::PimdState(params)
    },
          primary(model, {3, 3, true, {true, false, true}}, params.beads),
          probes(model, {3, 3, true, {true}}, params.beads) {}

    void initialize() {
        auto& s  = trajectory.state;
        auto& n  = *s.npt;
        s.cell   = box;
        n.volume = 7 * 8 * 9;
        primary.bind(s.position, s.cell, {s.energy, s.gradient, {}, s.virial, {}});
        pi::refresh_force(params, s, primary, probes, 0);
        pi::initialize_pressure(params, s);
    }
};

pi::Settings settings(const std::string& method, CellMode mode, PressureDrive drive, CellMeasure measure) {
    pi::Settings options{};
    options.beads      = 1;
    options.dt         = dt;
    options.integrator = method;
    options.thermostat = particles;
    options.barostat   = BarostatParameters{
        mode, measure, drive, .005, 15, {kT, .35, 3},
             .12
    };
    return options;
}

// The classical reference has its own independently tested event table in md/npt_reference.cpp.
void single_bead(const pi::Settings& options) {
    Path  path(options);
    auto& s                   = path.trajectory.state;
    s.q                       = {3.49, .3, .6};
    s.p                       = {2.1, -.12, .22};
    s.npt->piston_momentum[0] = .64;
    path.initialize();
    const MdParameters params(mass, dt, options.integrator, particles, options.barostat);
    MdTrajectory       md{RunState(567, 3), MdState(3)};
    auto&              ref = md.state;
    ref.cell.cell          = box;
    ref.particles.position = s.q;
    ref.particles.momentum = s.p;
    ref.npt.emplace(options.barostat->mode);
    ref.npt->piston_momentum = s.npt->piston_momentum;
    Model      model;
    Evaluation eval(model, {
                               3, 3, true, {true, false, true}
    });
    eval.bind(ref.particles.position, ref.cell.cell, {ref.force.energy, ref.force.gradient, {}, ref.npt->virial, {}});
    initialize_npt(params, ref, eval);
    for (Step step = 1; step <= 4; ++step) {
        path.trajectory.run.next_step = step;
        md.run.next_step              = step;
        pi::integrate_npt(path.params, path.trajectory, path.primary, path.probes);
        integrate_npt_step(params, md, eval);
        compare(s.q, ref.particles.position, "single-bead position");
        compare(s.p, ref.particles.momentum, "single-bead momentum");
        compare(s.cell, ref.cell.cell, "single-bead cell");
        compare(s.npt->pressure_tensor, ref.npt->pressure_tensor, "single-bead pressure");
        compare(s.npt->piston_momentum, ref.npt->piston_momentum, "single-bead piston");
        compare(s.npt->propagation_piston, ref.npt->propagation_piston, "single-bead piston snapshot");
        compare(s.npt->force_cell, ref.npt->force_cell, "single-bead force cell");
        near(s.npt->pressure_volume, ref.npt->pressure_volume, "single-bead pressure volume");
        check(path.model.calls == model.calls, "single-bead force count");
        check(path.trajectory.run.rng == md.run.rng, "single-bead stream");
    }
}

// Derive all nine entries directly from real-space bead differences and the
// prescribed real-space affine motion. This includes the nonuniform g4T3V links.
void pressure(pi::Settings options) {
    const Array x{.13, -.2, .67, .24, .15, -.56, .32, -.09, .2};
    options.beads = 3;
    Path        path(options);
    auto&       s = path.trajectory.state;
    const auto& p = path.params;
    p.transform.to_modes(x, s.q);
    s.p = {.11, .57, -.63, .54, .63, .41, -.63, -.20, .19};
    path.initialize();
    const Real  volume         = 7 * 8 * 9;
    const auto  coupled        = options.reduced ? 1 : 3;
    const auto& barostat       = *p.barostat;
    Real        expected_trace = 0;
    const Real  tau            = 1 / (kT * 3);
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) {
            Real flux = 0;
            for (int k = 0; k < coupled; ++k) {
                flux += barostat.pin_type == PressureDrive::Ek
                            ? s.p[k * 3 + i] * s.p[k * 3 + j] / p.transform.mass[k * 3 + i]
                            : (i == j ? kT : 0);
            }
            const Real anchor     = p.basis == pi::Representation::staging ? x[j] : (x[j] + x[j + 3] + x[j + 6]) / 3;
            Real       derivative = i == 1 ? .2 * box[3 * j] : 0;
            for (int b = 0; b < 3; ++b) {
                const auto k    = b * 3;
                const auto prev = ((b + 2) % 3) * 3;
                const Real gradient =
                    (p.weights[b] * stiffness + 2 * p.coefficients[b] * tau * tau * stiffness * stiffness / mass[0]) *
                    x[k + i];
                derivative += gradient * (options.reduced ? anchor : x[k + j]) / 3;
                if (!options.reduced) {
                    derivative +=
                        3 * kT * kT * mass[0] * (x[k + i] - x[prev + i]) * (x[k + j] - x[prev + j]) / p.links[b];
                }
            }
            const Real expected = (flux - derivative + (i == j ? .12 / volume : 0)) / volume;
            // Higher-order pressure contains a trace-only central difference.
            if (p.action == pi::Action::trotter) {
                near(s.npt->pressure_tensor[3 * i + j], expected, "path pressure");
            } else if (i == j) {
                expected_trace += expected;
            }
        }
    }
    if (p.action != pi::Action::trotter) {
        check(std::abs(s.npt->int_pressure - expected_trace / 3) < 1e-11, "higher-order pressure");
    }
    pi::integrate_npt(path.params, path.trajectory, path.primary, path.probes);
    validate_npt_state(barostat, s.cell, s.npt.value());
    check(s.npt->force_stage == p.npt_split->force_calls, "last force");
    check(s.npt->pressure_stage == 2 && s.npt->pressure_force_stage == 1, "pressure stage");
}


// Two beads, one atom, motion along x. Use a step where neither bath is due.
// In staging coordinates x0 = q0, x1 = q0 + q1, and the second mass is 2m.
// For the two U methods K is the bare force impulse, S the spring impulse,
// R and M are pure scalings, X a drift, and Y the full Cayley map.
void two_beads(pi::Settings options, std::string_view order) {
    options.beads = 2;
    Path  path(options);
    auto& s                       = path.trajectory.state;
    path.trajectory.run.next_step = 2;
    s.q                           = {.3, 0, 0, -.7, 0, 0};
    s.p                           = {.15, 0, 0, .43, 0, 0};
    s.npt->piston_momentum[0]     = 1.25;
    path.initialize();

    const Real m            = mass[0];
    const Real h            = dt / 2;
    const Real ns           = options.reduced ? 1 : 2;
    const bool kinetic      = options.barostat->pin_type == PressureDrive::Ek;
    const Real spring       = 4 * m * kT * kT;
    Real       u            = s.q[0];
    Real       v            = s.q[3];
    Real       pu           = s.p[0];
    Real       pv           = s.p[3];
    Real       piston       = 1.25;
    Real       volume       = 7 * 8 * 9;
    Real       force_volume = volume;
    Real       pressure     = 0;
    const auto phi          = [](Real z) { return z == 0 ? 1 : std::expm1(z) / z; };
    for (char event : order) {
        const Real a        = piston * h / 15;
        const Real b        = kinetic ? -(1 + 1 / ns) * a : 0;
        const Real gu       = stiffness * (u + v / 2);
        const Real gv       = stiffness * (u + v) / 2;
        const Real internal = options.reduced ? 0 : 1;
        switch (event) {
            case 'A':
                u = u * std::exp(a) + pu * h / m * phi(a);
                v = v * std::exp(internal * a) + pv * h / (2 * m) * phi(internal * a);
                break;
            case 'B':
                pu = pu * std::exp(b) - gu * h * phi(b);
                pv = pv * std::exp(internal * b) - (gv + spring * v) * h * phi(internal * b);
                break;
            case 'C':
                volume *= std::exp(3 * a);
                break;
            case 'D': {
                const Real flux   = kinetic ? pu * pu / m + internal * pv * pv / (2 * m) : 3 * ns * kT;
                const Real virial = gu * u + internal * (gv + spring * v) * v;
                pressure          = (flux - virial + 3 * .12 / force_volume) / (3 * volume);
                piston += h * (3 * volume * (pressure - .005) + flux / ns);
                break;
            }
            case 'F':
                force_volume = volume;
                break;
            case 'R':
                u *= std::exp(a);
                v *= std::exp(internal * a);
                break;
            case 'M':
                pu *= std::exp(b);
                pv *= std::exp(internal * b);
                break;
            case 'K':
                pu -= h * gu;
                pv -= h * gv;
                break;
            case 'S':
                pv -= h * spring * v;
                break;
            case 'X':
                u += dt * pu / m;
                v += dt * pv / (2 * m);
                break;
            case 'Y': {
                // Solve the implicit midpoint equations for the free path directly.
                const Real midpoint = (v + h * pv / (2 * m)) / (1 + h * h * spring / (2 * m));
                u += dt * pu / m;
                v = 2 * midpoint - v;
                pv -= dt * spring * midpoint;
                break;
            }
            default:
                throw std::logic_error("unknown reference substep");
        }
    }
    pi::integrate_npt(path.params, path.trajectory, path.primary, path.probes);
    near(s.q[0], u, "staging anchor");
    near(s.q[3], v, "staging internal position");
    near(s.p[0], pu, "staging anchor momentum");
    near(s.p[3], pv, "staging internal momentum");
    near(s.npt->piston_momentum[0], piston, "two-bead piston");
    near(s.npt->volume, volume, "two-bead volume");
    near(s.npt->int_pressure, pressure, "two-bead pressure");
    near(matrix3::determinant(s.npt->force_cell), force_volume, "two-bead force volume");
}

}  // namespace

int main() {
    constexpr std::string_view order[] = {"DBCAACFBD", "BDCAACFDB",      "BAFDCCDAFB",   "CBAFDDAFBC", "CBDAAFDBC",
                                          "CDBAAFBDC", "KSMDCRXCRFDMSK", "KMDCRYCRFDMK", "DCBAAFBCD",  "DBCAACFBD"};
    for (std::size_t method = 0; method < std::size(methods); ++method) {
        for (auto drive : {PressureDrive::Ek, PressureDrive::kT}) {
            for (bool reduced : {false, true}) {
                auto options    = settings(methods[method], CellMode::Isotropic, drive, CellMeasure::MTK);
                options.reduced = reduced;
                two_beads(options, order[method]);
            }
        }
    }

    for (auto mode : {CellMode::Isotropic, CellMode::Diag, CellMode::Upper}) {
        for (auto measure : {CellMeasure::MTK, CellMeasure::QR}) {
            if (mode != CellMode::Upper && measure == CellMeasure::QR) { continue; }
            for (auto drive : {PressureDrive::Ek, PressureDrive::kT}) {
                for (const auto method : methods) {
                    auto options = settings(method, mode, drive, measure);
                    for (bool reduced : {true, false}) {
                        options.reduced = reduced;
                        single_bead(options);
                        for (auto basis : {pi::Representation::staging, pi::Representation::normal_mode}) {
                            options.basis  = basis;
                            options.scaled = false;
                            pressure(options);
                            if (basis == pi::Representation::normal_mode) {
                                options.scaled = true;
                                pressure(options);
                            }
                        }
                    }
                }
            }
        }
    }
    auto options = settings("U_BCOCB", CellMode::Isotropic, PressureDrive::Ek, CellMeasure::MTK);
    for (auto action : {pi::Action::ti, pi::Action::g4t3v}) {
        options.action = action;
        for (bool reduced : {true, false}) {
            options.reduced = reduced;
            for (auto basis : {pi::Representation::staging, pi::Representation::normal_mode}) {
                options.basis  = basis;
                options.scaled = basis == pi::Representation::normal_mode;
                pressure(options);
            }
        }
    }
}
