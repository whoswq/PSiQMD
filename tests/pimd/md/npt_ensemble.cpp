// One endpoint per independent replica. Analytic moments and uncertainties are
// derived in doc_develop/theory/classical-npt.md, including both cell measures.
#include <algorithm>
#include <array>
#include <cmath>
#include <iomanip>
#include <limits>
#include <string>
#include <vector>

#include "../check.h"
#include "solver/md/MdSolverState.h"
#include "solver/md/NptIntegrator.h"

namespace {
using namespace psiqmd::pimd;

constexpr int  atoms    = 5;
constexpr Real thermal  = .8;   // k_B T in hartree
constexpr Real external = .4;   // hartree/bohr^3
constexpr Real kappa    = 1.2;  // hartree/bohr^2
constexpr Real inertia  = 3.2;  // electron masses times bohr^2
const Array    masses(3 * atoms, 1.5);

// Accumulate first and second raw moments, keeping replicas as the sampling units.
struct Moments {
    Real sum     = 0;
    Real squares = 0;

    void add(Real value) {
        sum += value;
        squares += value * value;
    }

    bool compare(const char* name, int n, Real mean, Real second, Real fourth) const {
        const Real error1 = std::sqrt((second - mean * mean) / n);
        const Real error2 = std::sqrt((fourth - second * second) / n);
        const Real z1     = (sum / n - mean) / error1;
        const Real z2     = (squares / n - second) / error2;
        std::cout << ' ' << name << ' ' << sum / n << ' ' << squares / n << " z " << z1 << ' ' << z2;
        return std::abs(z1) <= 5 && std::abs(z2) <= 5;
    }

    bool gamma(const char* name, int n, Real shape, Real scale) const {
        const Real mean   = scale * shape;
        const Real second = mean * scale * (shape + 1);
        return compare(name, n, mean, second, second * scale * scale * (shape + 2) * (shape + 3));
    }
};

// The ideal gas has U = D = 0. The confining cell potential cancels P_ext V
// and gives independent chi-square diagonal squares and Gaussian shears.
void evaluate(MdState& state, bool isotropic) {
    auto& npt             = *state.npt;
    state.force.energy[0] = 0;
    npt.virial.fill(0);
    std::fill(state.force.gradient.begin(), state.force.gradient.end(), 0);
    if (isotropic) { return; }
    const auto& h         = state.cell.cell;
    const Real  load      = external * h[0] * h[4] * h[8];
    state.force.energy[0] = -load;
    for (Real x : h) { state.force.energy[0] += .5 * kappa * x * x; }
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) {
            for (int k = 0; k < 3; ++k) { npt.virial[3 * i + j] += kappa * h[3 * i + k] * h[3 * j + k]; }
        }
        npt.virial[4 * i] -= load;
    }
}

bool ensemble(const std::string& method, const BarostatParameters& baro, int replicas, int grid, int periods,
              std::uint64_t seed) {
    const bool         iso   = baro.mode == CellMode::Isotropic;
    const bool         upper = baro.mode == CellMode::Upper;
    const bool         qr    = baro.measure == CellMeasure::QR;
    const Real         dt    = 24. / grid;
    const int          steps = grid * periods;
    const MdParameters params(masses, dt, method, LangevinInput{thermal, 1.4}, baro);
    const Real         edge = iso ? std::cbrt((atoms + 1) * thermal / external) : std::sqrt(atoms * thermal / kappa);
    Moments            volume;
    Moments            kinetic;
    Moments            piston;
    std::array<Moments, 3> diagonal{};
    std::array<Moments, 3> shear{};
    constexpr int          tilt[]{1, 2, 5};
    for (int id = 0; id < replicas; ++id) {
        MdTrajectory trajectory{RunState(seed, id), MdState(masses.size())};
        auto&        state                     = trajectory.state;
        auto&        npt                       = state.npt.emplace(baro.mode);
        auto&        h                         = state.cell.cell;
        h                                      = {edge, 0, 0, 0, edge, 0, 0, 0, edge};
        const std::function<void()> refresh    = [&] { evaluate(state, iso); };
        const CellValidator         check_cell = [](ConstView) {};
        initialize_npt(params, state, refresh);
        for (int step = 0; step < steps; ++step) {
            trajectory.run.next_step = step + 1;
            integrate_npt_step(params, trajectory, refresh, check_cell);
        }
        validate_md_values(state);
        validate_npt_state(baro, state);
        kinetic.add(2 * kinetic_energy(params, state) / thermal);
        Real square = 0;
        for (Real value : npt.piston_momentum) { square += value * value; }
        piston.add(square / (inertia * thermal));
        if (iso) {
            volume.add(external * npt.volume / thermal);
        } else {
            for (int i = 0; i < 3; ++i) {
                diagonal[i].add(kappa * h[4 * i] * h[4 * i] / thermal);
                shear[i].add(std::sqrt(kappa / thermal) * h[tilt[i]]);
            }
        }
    }

    std::cout << method << ' '
              << (iso     ? "Iso"
                  : upper ? (qr ? "QR" : "MTK")
                          : "Diag")
              << (baro.pin_type == PressureDrive::Ek ? " Ek " : " kT ") << replicas << ' ' << dt;
    bool ok = kinetic.gamma("K", replicas, 1.5 * atoms, 2);
    ok &= piston.gamma("B", replicas, iso ? .5 : upper ? 3 : 1.5, 2);
    if (iso) {
        ok &= volume.gamma("V", replicas, atoms + 1, 1);
    } else {
        const int   shape[]      = {upper && !qr ? atoms - 1 : atoms + 1, upper ? atoms : atoms + 1,
                                    qr ? atoms - 1 : atoms + 1};
        const char* axes[]       = {"a", "b", "c"};
        const char* components[] = {"xy", "xz", "yz"};
        for (int i = 0; i < 3; ++i) {
            ok &= diagonal[i].gamma(axes[i], replicas, .5 * shape[i], 2);
            if (upper) { ok &= shear[i].compare(components[i], replicas, 0, 1, 3); }
        }
    }
    std::cout << (ok ? " pass" : " FAIL") << std::endl;
    return ok;
}
}  // namespace

int main(int argc, char** argv) {
    try {
        check(argc == 1 || argc == 3 || argc == 5 || argc == 6,
              "usage: test_pimd_npt_ensemble [integrator replicas [seed duration_multiple [steps_per_period]]]");
        const int  replicas = argc == 1 ? 1024 : std::stoi(argv[2]);
        const auto seed     = argc >= 5 ? std::stoull(argv[3]) : 2026;
        const int  periods  = argc >= 5 ? std::stoi(argv[4]) : 1;
        // A single finer grid can extend a completed fixed-duration experiment.
        std::vector<int> grids{400, 800, 1600};
        if (argc == 6) { grids = {std::stoi(argv[5])}; }
        check(grids.back() > 0, "positive steps_per_period required");
        check(periods > 0 && periods <= std::numeric_limits<int>::max() / grids.back(), "invalid duration_multiple");
        check(replicas > 0, "positive replica count required");
        std::cout << std::setprecision(8);
        bool ok = true;
        for (const auto mode : {CellMode::Isotropic, CellMode::Diag, CellMode::Upper}) {
            for (const auto measure : {CellMeasure::MTK, CellMeasure::QR}) {
                if (mode != CellMode::Upper && measure == CellMeasure::QR) { continue; }
                for (const auto drive : {PressureDrive::Ek, PressureDrive::kT}) {
                    const BarostatParameters baro{
                        mode, measure, drive, external, inertia, {thermal, 1.6}
                    };
                    for (const int grid : grids) {
                        if (argc == 1 && mode == CellMode::Isotropic) {
                            ok &= ensemble("OACDB", baro, replicas, grid, periods, seed);
                        }
                        ok &= ensemble(argc == 1 ? "U_Middle" : argv[1], baro, replicas, grid, periods, seed);
                    }
                }
            }
        }
        return ok ? 0 : 1;
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
