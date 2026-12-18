// Single-bead BAOAB and OBABO references in atomic units. The thermostat temperature denotes k_B T.
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <string>

#include "../check.h"
#include "TestEvaluation.h"
#include "solver/md/MdNptIntegrator.h"
#include "solver/md/MdNvtIntegrator.h"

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

void incompatible_steps() {
    const Array              mass(3, 1);
    const BarostatParameters barostat{CellMode::Isotropic, CellMeasure::MTK, PressureDrive::kT, 0, 1, bath};
    const MdParameters       nve(mass, 0.1, "velocity_verlet");
    const MdParameters       nvt(mass, 0.1, "BAOAB", bath);
    const MdParameters       npt(mass, 0.1, "OACDB", bath, barostat);
    MdTrajectory             trajectory{RunState(2026, 0), MdState(3)};
    auto&                    state = trajectory.state;
    const auto               rng   = trajectory.run.rng;
    state.force.gradient[0]        = 1;
    TestEvaluation model(state, [] { throw std::runtime_error("unexpected evaluation"); });

    reject("NVE", [&] { integrate_nve_step(nvt, state, model.evaluation); });
    reject("NVE", [&] { integrate_nve_step(npt, state, model.evaluation); });
    reject("NVT", [&] { integrate_nvt_step(nve, trajectory, model.evaluation); });
    reject("NVT", [&] { integrate_nvt_step(npt, trajectory, model.evaluation); });
    reject("NPT", [&] { integrate_npt_step(nve, trajectory, model.evaluation); });
    reject("NPT", [&] { integrate_npt_step(nvt, trajectory, model.evaluation); });
    check(state.particles.momentum[0] == 0 && trajectory.run.rng == rng, "wrong step changed trajectory");
}

// Independent scalar Box-Muller reference, two words per normal in component order.
Real normal(RandomEngine& rng) {
    const Real u = (rng() + 0.5) * 0x1p-32;
    const Real v = (rng() + 0.5) * 0x1p-32;
    return std::sqrt(-2 * std::log(u)) * std::cos(2 * std::acos(-1.) * v);
}

// Start near an MT twist and resume between bath calls. Compare every
// component to the original scalar update, including the partial last block.
void block_replay() {
    auto          stream    = make_random_engine(91, 3);
    auto          reference = stream;
    GaussianBlock draws;
    for (int block = 0; block < 12; ++block) {
        gaussian_block(stream, draws);
        for (const Real draw : draws) { check(draw == gaussian(reference), "blocked Gaussian changed value"); }
        check(stream == reference, "blocked Gaussian draw count");
    }

    for (const std::size_t n : {1, 63, 64, 65, 131, 18432}) {
        const Array    mass(n, 2);
        const Langevin thermostat(mass, 0.125, bath);
        const Langevin single({mass.data(), 1}, 0.125, bath);
        auto           scalar = make_random_engine(2026, n);
        scalar.discard(RandomEngine::state_size - 3);
        auto  rng = scalar;
        Array expected(n, 0.25);
        auto  actual = expected;
        for (int call = 0; call < 3; ++call) {
            for (auto& p : expected) { single.apply({&p, 1}, scalar); }
            thermostat.apply(actual, rng);
            check(actual == expected, "blocked Langevin differs from scalar update");
            check(rng == scalar, "blocked Langevin changed random stream");
            rng = deserialize_engine(serialize_engine(rng));
        }
    }
}

// Five free coordinates with distinct masses isolate the bath duration and draw order.
void thermal_draws(const std::string& method) {
    std::array<std::uint32_t, RandomEngine::state_size> words{};
    for (std::size_t i = 0; i < words.size(); ++i) { words[i] = 112 + 217 * i; }
    std::seed_seq seed(words.begin(), words.end());
    RandomEngine  reference(seed);
    auto          initial_rng = reference;

    const Array        mass{1, 2, 3, 4, 5};
    constexpr Real     dt = 0.025;
    const MdParameters params(mass, dt, method, bath);
    MdTrajectory       trajectory{RunState(0, 0), MdState(mass.size())};
    trajectory.run.rng = reference;
    auto& state        = trajectory.state;
    Array sampled(mass.size());
    sample_momenta(mass, temperature, sampled, initial_rng);

    const bool side  = method == "OBABO";
    const Real decay = std::exp(-bath.gamma * (side ? dt / 2 : dt));
    const Real scale = std::sqrt(1 - decay * decay);
    Array      first(mass.size());
    Array      position(mass.size());
    for (std::size_t i = 0; i < mass.size(); ++i) {
        const Real p0               = -0.5 + (i + 5) * 1.3 / 9;
        state.particles.momentum[i] = p0;
        const Real draw             = std::sqrt(mass[i] * temperature) * normal(reference);
        check(std::abs(sampled[i] - draw) < 1e-13, "Maxwell momentum or draw order");
        first[i]    = decay * p0 + scale * draw;
        position[i] = dt / mass[i] * (side ? first[i] : (p0 + first[i]) / 2);
    }
    check(initial_rng == reference, "Maxwell draw count");

    int            calls = 0;
    TestEvaluation model(state, [&] {
        ++calls;
        check(trajectory.run.rng == reference, "expected one bath before evaluation");
        for (std::size_t i = 0; i < mass.size(); ++i) {
            check(std::abs(state.particles.momentum[i] - first[i]) < 1e-13, "momentum at force evaluation");
            check(std::abs(state.particles.position[i] - position[i]) < 1e-13, "drift at force evaluation");
        }
        state.force.energy[0] = 0;
        std::fill(state.force.gradient.begin(), state.force.gradient.end(), 0);
    });
    integrate_nvt_step(params, trajectory, model.evaluation);
    check(calls == 1, "NVT force count");
    for (std::size_t i = 0; i < mass.size(); ++i) {
        Real p = first[i];
        if (side) { p = decay * p + scale * std::sqrt(mass[i] * temperature) * normal(reference); }
        check(std::abs(state.particles.momentum[i] - p) < 1e-13, "final thermal momentum");
        check(std::abs(state.particles.position[i] - position[i]) < 1e-13, "final drift");
    }
    check(trajectory.run.rng == reference, "NVT random engine at the step boundary");

    // A failed evaluation must stop OBABO before its second draw group.
    reference.discard(2 * mass.size());
    reject<std::runtime_error>("force failed", [&] {
        TestEvaluation broken(state, [] { throw std::runtime_error("force failed"); });
        integrate_nvt_step(params, trajectory, broken.evaluation);
    });
    check(trajectory.run.rng == reference, "NVT drew noise after a failed evaluation");
}

void obabo_drift_rounding() {
    // The first bath gives 0.5 < p < 1. A full drift advances one ulp, two rounded half drifts would not.
    constexpr Real     dt = std::numeric_limits<Real>::epsilon();
    const MdParameters params(unit_mass, dt, "OBABO", LangevinInput{1, 1 / dt});
    MdTrajectory       trajectory{RunState(2026, 0), MdState(1)};
    trajectory.run.rng = RandomEngine{};
    auto& atom         = trajectory.state.particles;
    atom.position[0]   = 1;
    atom.momentum[0]   = 1;
    TestEvaluation model(trajectory.state, [] {});
    integrate_nvt_step(params, trajectory, model.evaluation);
    check(atom.position[0] == 1 + dt, "OBABO requires one full drift");
}

struct Point {
    Real x;
    Real p;
};

// Fix the additive noise for probes of the deterministic linear map.
Point probe(const MdParameters& params, Point start, std::uint32_t seed = RandomEngine::default_seed) {
    MdTrajectory trajectory{RunState(0, 0), MdState(1)};
    trajectory.run.rng          = RandomEngine(seed);
    auto& state                 = trajectory.state;
    state.particles.position[0] = start.x;
    state.particles.momentum[0] = start.p;
    oscillator(state);
    int            calls = 0;
    TestEvaluation model(state, [&] {
        ++calls;
        oscillator(state);
    });
    integrate_nvt_step(params, trajectory, model.evaluation);
    check(calls == 1 && state.force.gradient[0] == state.particles.position[0], "NVT final force refresh");
    return {state.particles.position[0], state.particles.momentum[0]};
}

// Unit mass and stiffness. The Verlet invariant is (p^2 + a*x^2)/2.
// OBABO preserves its Gibbs distribution, BAOAB the same distribution scaled by a.
Point stationary_variances(const std::string& method, Real dt) {
    const Real a = 1 - dt * dt / 4;
    return method == "OBABO" ? Point{temperature / a, temperature} : Point{temperature, temperature * a};
}

void covariance(const std::string& method, Real dt) {
    const MdParameters params(unit_mass, dt, method, bath);
    const Point        zero = probe(params, {0, 0});
    const Point        pos  = probe(params, {1, 0});
    const Point        mom  = probe(params, {0, 1});
    const Point        x{pos.x - zero.x, pos.p - zero.p};
    const Point        p{mom.x - zero.x, mom.p - zero.p};

    // Recover both columns of the OBABO noise map from two independent pairs of known draws.
    RandomEngine first;
    const Real   u = normal(first);
    Point        b1{zero.x / u, zero.p / u};
    Point        b2{};
    if (method == "OBABO") {
        const Point  other = probe(params, {0, 0}, 2026);
        RandomEngine second(2026);
        const Real   v   = normal(first);
        const Real   s   = normal(second);
        const Real   t   = normal(second);
        const Real   det = u * t - v * s;
        b1               = {(t * zero.x - v * other.x) / det, (t * zero.p - v * other.p) / det};
        b2               = {(u * other.x - s * zero.x) / det, (u * other.p - s * zero.p) / det};
    }

    // Relative Frobenius norm of A C A^T + B B^T - C, matching the opendf single-bead test.
    const auto [xx, pp] = stationary_variances(method, dt);
    const Real dx       = xx * x.x * x.x + pp * p.x * p.x + b1.x * b1.x + b2.x * b2.x - xx;
    const Real dp       = xx * x.p * x.p + pp * p.p * p.p + b1.p * b1.p + b2.p * b2.p - pp;
    const Real cross    = xx * x.x * x.p + pp * p.x * p.p + b1.x * b1.p + b2.x * b2.p;
    const Real residual = std::sqrt(dx * dx + dp * dp + 2 * cross * cross) / std::hypot(xx, pp);
    std::cout << method << " dt " << dt << " relative covariance residual " << residual << '\n';
    check(residual < 2e-11, "NVT covariance identity");
}

void equilibrium(const std::string& method, Real dt) {
    // For all three steps the two eigenvalues have modulus exp(-gamma*dt/2).
    // From rest the transient covariance after 80 atomic time units is of order exp(-29.6).
    const Step         steps = static_cast<Step>(std::lround(80 / dt));
    const MdParameters params(unit_mass, dt, method, bath);
    constexpr int      replicas = 8192;
    Real               xx = 0, pp = 0, xp = 0;
    Real               x = 0, p = 0;
    for (std::uint64_t id = 0; id < replicas; ++id) {
        MdTrajectory   trajectory{RunState(2026, id), MdState(1)};
        auto&          state = trajectory.state;
        TestEvaluation model(state, [&] { oscillator(state); });
        model.evaluation.evaluate();
        for (Step step = 1; step <= steps; ++step) { integrate_nvt_step(params, trajectory, model.evaluation); }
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
    const auto [vx, vp] = stationary_variances(method, dt);
    const Real se       = std::sqrt(2.0 / replicas);
    std::cout << method << " dt " << dt << " second moments x " << xx / replicas << " (SE " << vx * se << "), p "
              << pp / replicas << " (SE " << vp * se << ")\n";
    check(std::abs(x / replicas) < 5 * std::sqrt(vx / replicas), "harmonic mean position");
    check(std::abs(p / replicas) < 5 * std::sqrt(vp / replicas), "harmonic mean momentum");
    check(std::abs(xx / replicas - vx) < 5 * vx * se, "harmonic position variance");
    check(std::abs(pp / replicas - vp) < 5 * vp * se, "finite-step harmonic momentum variance");
    check(std::abs(xp / replicas) < 5 * std::sqrt(vx * vp / replicas), "harmonic position-momentum covariance");
}
}  // namespace

int main() {
    try {
        incompatible_steps();
        block_replay();
        obabo_drift_rounding();
        // Direct affine maps at h = 0.8 with default mt19937 normals 0.42190827281960575 and 0.22646761490333558.
        const auto middle = probe(MdParameters(unit_mass, 0.8, "BAOAB", bath), {0.375, -0.625});
        check(std::abs(middle.x + 0.03945524509192769) < 1e-13, "fixed-noise harmonic BAOAB position");
        check(std::abs(middle.p + 0.24535601469304824) < 1e-13, "fixed-noise harmonic BAOAB momentum");
        const auto side = probe(MdParameters(unit_mass, 0.8, "OBABO", bath), {0.375, -0.625});
        check(std::abs(side.x - 0.014797586424046383) < 1e-13, "fixed-noise harmonic OBABO position");
        check(std::abs(side.p + 0.26525436464998636) < 1e-13, "fixed-noise harmonic OBABO momentum");
        for (const auto* method : {"BAOAB", "OBABO"}) {
            thermal_draws(method);
            for (Real dt : {0.8, 0.4, 0.2}) {
                covariance(method, dt);
                equilibrium(method, dt);
            }
        }
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
