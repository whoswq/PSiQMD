// Closed forms for singular generators and repeated eigenvalues of the box flow.
#include <cmath>
#include <limits>
#include <string>

#include "../check.h"
#include "TestEvaluation.h"
#include "solver/barostat/CellUpdate.h"
#include "solver/md/MdNptIntegrator.h"

namespace {
using namespace psiqmd::pimd;

void near(Real actual, long double expected) {
    check(std::abs(actual - expected) <= 1e-12L * (1 + std::abs(expected)), "matrix function");
}

// With zero initial value and unit source, each unit-duration substep isolates phi1(z).
// Integrate the series for exp(s z) over 0 <= s <= 1 independently of the branch.
// For |z| <= 0.5 the tail after z^16/17! is at most (0.5^17/18!) / (1 - 0.5/19) < 1.3e-21.
void isotropic_source(Real z) {
    long double expected = 1;
    long double term     = 1;
    for (int k = 1; k <= 16; ++k) {
        term *= static_cast<long double>(z) / (k + 1);
        expected += term;
    }

    ParticleState atom(3);
    atom.momentum[0] = 1;
    const BarostatParameters baro{
        CellMode::Isotropic, CellMeasure::MTK, PressureDrive::Ek, 0, 1, {1, 1}
    };
    NptState   npt(baro.mode);
    CellUpdate update(baro, npt, 1, 3);
    npt.propagation_piston[0] = z;
    update.drift(atom.position, atom.momentum, Array(3, 1), 1);
    // The kinetic correction gives a momentum exponent of -2 eta for one atom.
    npt.propagation_piston[0] = -.5 * z;
    update.kick(atom.momentum, Array{0, 1, 0});

    // With a wider reference, resolve the final rounding near one in the Taylor branch.
    // Allow for library and division errors outside it and for a same-precision reference.
    constexpr bool    wider     = std::numeric_limits<long double>::digits > std::numeric_limits<Real>::digits;
    const long double factor    = wider && std::abs(z) <= 1e-2 ? 0.55L : 4.L;
    const long double tolerance = z == 0 ? 0 : factor * std::numeric_limits<Real>::epsilon() * expected;
    check(std::abs(atom.position[0] - expected) <= tolerance, "isotropic drift source");
    check(std::abs(atom.momentum[1] + expected) <= tolerance, "isotropic kick source");
}

// Z = r I + N, N^3 = 0. The two shear entries give a nonzero quadratic term.
// The phi1 coefficients are integrals of s^k exp(rs) on the unit interval.
void jordan(Real r, Real x, Real y) {
    const Matrix3     z{r, x, 0, 0, r, y, 0, 0, r};
    const auto        map = matrix3::evolution(z);
    const long double e   = std::exp(static_cast<long double>(r));
    const long double i0  = r == 0 ? 1 : (e - 1) / r;
    const long double i1  = r == 0 ? .5L : (e - i0) / r;
    const long double i2  = r == 0 ? 1.L / 3 : (e - 2 * i1) / r;
    for (int i : {0, 4, 8}) {
        near(map.exponential[i], e);
        near(map.phi1[i], i0);
    }
    for (int i : {1, 5}) {
        near(map.exponential[i], z[i] * e);
        near(map.phi1[i], z[i] * i1);
    }
    near(map.exponential[2], .5L * x * y * e);
    near(map.phi1[2], .5L * x * y * i2);
    for (int i : {3, 6, 7}) { check(map.exponential[i] == 0 && map.phi1[i] == 0, "lost triangular structure"); }
}

void shear() {
    // A_xy = 3, dt = 1/2. The source term includes the half-shear of the velocity or gradient.
    const Matrix3 piston{0, 6, 0, 0, 0, 0, 0, 0, 0};
    const Array   mass(3, 2);
    ParticleState atom(3);
    atom.position = {2, -1, 3};
    atom.momentum = {4, 8, 2};
    const BarostatParameters baro{
        CellMode::Upper, CellMeasure::MTK, PressureDrive::Ek, 0, 2, {1, 1}
    };
    NptState npt(baro.mode);
    npt.propagation_piston.assign(piston.begin(), piston.end());
    CellUpdate update(baro, npt, .5, 3);
    update.drift(atom.position, atom.momentum, mass, .5);
    near(atom.position[0], 2 - 1.5 + 1 + 1.5);
    near(atom.position[1], 1);
    near(atom.position[2], 3.5);
    update.kick(atom.momentum, Array{2, 4, -1});
    near(atom.momentum[0], 4 - 12 - 1 + 1.5);
    near(atom.momentum[1], 6);
    near(atom.momentum[2], 2.5);
}

// A single shear mode isolates which affine derivative the second pressure
// kick uses. See the limiting calculation in doc_proposals/solvers/flexible-sampling.md.
void shear_step(const std::string& method) {
    constexpr Real           dt = .125;
    constexpr Real           u  = .37;
    constexpr Real           v  = -.8;
    const Array              mass(3, 1);
    const LangevinInput      bath{1, 1.6};
    const BarostatParameters baro{CellMode::Upper, CellMeasure::MTK, PressureDrive::kT, 0, 1, bath};
    const MdParameters       params(mass, dt, method, bath, baro);
    MdTrajectory             trajectory{RunState(2026, 11), MdState(3)};
    auto&                    state = trajectory.state;
    auto&                    npt   = state.npt.emplace(CellMode::Upper);
    const bool               vv    = method == "GROMACS_vv" || method == "GROMACS_vv_avek";
    const Real               c     = std::exp(-bath.gamma * dt);
    auto                     rng   = trajectory.run.rng;
    npt.piston_momentum[1]         = v;
    if (vv) {
        // Choose the initial piston so the first half bath leaves exactly
        // the specified xy mode, with the other five active entries at zero.
        for (int i = 0; i < 9; ++i) {
            const Real draw = gaussian(rng);
            if (i / 3 <= i % 3) {
                auto& p = npt.piston_momentum[i];
                p       = (p - std::sqrt(1 - c) * draw) / std::sqrt(c);
            }
        }
    }
    state.cell.cell = {1, u, 0, 0, 1, 0, 0, 0, 1};
    TestEvaluation model(state, [&] {
        // U = 2 log V + (h_xy/h_xx)^2/2 along the unit-diagonal shear.
        // The diagonal derivative cancels (N+1) kT. No other mode moves
        // before the last force, even though all nine bath draws are made.
        const Real x          = state.cell.cell[1];
        state.force.energy[0] = .5 * x * x;
        npt.virial            = {2, x, 0, 0, 2, 0, 0, 0, 2};
    });
    initialize_npt(params, state, model.evaluation);
    const bool late_cell = method == "OADBC" || method == "OABDC" || method == "ODABC";
    // Start immediately after the half shear following the previous force.
    if (late_cell) { state.cell.cell[1] += .5 * dt * v; }
    const Real first_source = method == "ODABC" ? u + dt * v : u;
    const Real half         = v - .5 * dt * first_source;
    const Real next         = u + dt * (late_cell ? v : half);
    integrate_npt_step(params, trajectory, model.evaluation);
    if (vv) {
        const Real source   = method == "GROMACS_vv" ? (u + next) / 2 : next;
        const Real snapshot = half - .5 * dt * source;
        near(state.cell.cell[1], next);
        near(npt.force_cell[1], source);
        near(npt.pressure_virial[1], source);
        near(npt.propagation_piston[1], snapshot);
        for (int i = 0; i < 7; ++i) { gaussian(rng); }  // Two particle half baths and B_xx.
        near(npt.piston_momentum[1], std::sqrt(c) * snapshot + std::sqrt(1 - c) * gaussian(rng));
        return;
    }

    Real noise;
    if (method == "U_Middle") {
        // Two independent half baths act on the live piston. Both cell
        // half steps still use the momentum from the first pressure kick.
        gaussian(rng);
        const Real first = gaussian(rng);
        for (int i = 0; i < 11; ++i) { gaussian(rng); }  // Seven piston entries, three particles and B_xx.
        noise = std::sqrt(1 - c) * (std::sqrt(c) * first + gaussian(rng));
    } else {
        for (int i = 0; i < 4; ++i) { gaussian(rng); }  // Three particle components and B_xx.
        noise = std::sqrt(1 - c * c) * gaussian(rng);
    }
    const Real source = method == "OCDAB" ? u : next;
    near(npt.force_cell[1], next);
    near(npt.pressure_virial[1], source);
    near(npt.piston_momentum[1], c * half + noise - .5 * dt * source);
}
}  // namespace

int main() {
    constexpr Real cutoff = 1e-2;
    for (Real z : {0., 1e-18, 1e-15, 1e-12, 1e-8, 1e-6, 1e-4, std::nextafter(cutoff, 0.), cutoff,
                   std::nextafter(cutoff, 1.), 0.5}) {
        isotropic_source(z);
        isotropic_source(-z);
    }
    jordan(0, 0, 0);
    jordan(0, -1, 2);
    jordan(0, 128, -32);
    // Scaling for the shear must not erase the repeated nonzero dilation.
    jordan(.7, 1e6, -2e5);
    jordan(-.35, 1e16, .125);
    jordan(1.5, .7, -.3);
    jordan(-2, -.5, .9);
    jordan(16, -1.25, 4);
    shear();
    for (const char* method :
         {"OABCD", "OACDB", "U_Middle", "OCDAB", "OADBC", "OABDC", "ODABC", "GROMACS_vv", "GROMACS_vv_avek"}) {
        shear_step(method);
    }
    const Matrix3 z{1e-15, 0, 0, 0, -1e-15, 0, 0, 0, -40};
    const auto    map = matrix3::evolution(z);
    for (int i : {0, 4, 8}) {
        near(map.exponential[i], std::exp(z[i]));
        near(map.phi1[i], std::expm1(z[i]) / z[i]);
    }
    reject("nonfinite", [] { matrix3::evolution({std::numeric_limits<Real>::infinity()}); });
    reject("nonfinite", [] { matrix3::evolution({1024}); });
    reject("singular", [] { matrix3::inverse({1, 0, 0, 0, 0, 0, 0, 0, 1}); });
    reject("positive volume", [] { validated_volume(CellMode::Isotropic, Matrix3{-1, 0, 0, 0, 1, 0, 0, 0, 1}); });
    reject("positive diagonal", [] { validated_volume(CellMode::Upper, Matrix3{-1, 0, 0, 0, -1, 0, 0, 0, 1}); });
    reject("upper triangular", [] { validated_volume(CellMode::Upper, Matrix3{1, 0, 0, 1e-15, 1, 0, 0, 0, 1}); });
    reject("Diag", [] { validated_volume(CellMode::Diag, Matrix3{1, 1e-15, 0, 0, 1, 0, 0, 0, 1}); });
}
