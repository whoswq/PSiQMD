// Unit angular frequency, scaled real modes, hbar = 1. Each mode is a separate
// linear Gaussian process, with a known invariant covariance at finite dt.
#include <algorithm>
#include <cmath>
#include <string>
#include <vector>

#include "../check.h"
#include "solver/pathintegral/Action.h"
#include "solver/pathintegral/PimdNvtIntegrator.h"

namespace {
using namespace psiqmd::pimd;
using namespace psiqmd::pimd::pathintegral;

constexpr Real mass         = 1.6;
constexpr Real default_beta = 4;
const Array    masses{mass};

struct Harmonic final : AbstractModel {
    int               calls = 0;
    ModelCapabilities capabilities() const override { return {1}; }
    void              evaluate(ConfigurationView x, ModelResult y) override {
        ++calls;
        y.energy      = .5 * mass * x.position[0] * x.position[0];
        y.gradient[0] = mass * x.position[0];
    }
};

PimdParameters settings(std::size_t n, Real dt, const std::string& split, Real beta = default_beta) {
    Settings setup{};
    setup.beads      = n;
    setup.dt         = dt;
    setup.integrator = split;
    setup.basis      = Representation::normal_mode;
    setup.scaled     = true;
    setup.thermostat = {1 / beta, 1};
    return PimdParameters(setup, masses);
}

struct Point {
    Real x;
    Real p;
};

Real frequency(std::size_t n, std::size_t k, Real beta) { return 2 * n * std::sin(std::acos(-1.) * k / n) / beta; }

// The OU step keeps the Maxwell covariance. At the middle of BAOAB/BCOCB
// this fixes the boundary momentum variance, at the ends of OBABO/OBCBO
// it fixes the boundary coordinate variance via the off-diagonal ratio.
Point stationary(const PimdParameters& params, std::size_t k) {
    const Real beta   = 1 / params.thermostat.temperature;
    const Real omega  = frequency(params.beads, k, beta);
    const Real w2     = 1 + omega * omega;
    const Real b      = params.integrator.find('C') == std::string::npos ? w2 : 1;
    const Real a      = 1 - .25 * params.dt * params.dt * b;
    const bool middle = params.integrator[0] == 'B';
    return {1 / (beta * mass * w2 * (middle ? 1 : a)), mass * (middle ? a : 1) / beta};
}

void close(Real actual, Real expected, const char* message) {
    check(std::abs(actual - expected) <= 2e-11 * (1 + std::abs(expected)), message);
}

Real normal(RandomEngine& rng) {
    const Real u = (rng() + .5) * 0x1p-32;
    const Real v = (rng() + .5) * 0x1p-32;
    return std::sqrt(-2 * std::log(u)) * std::cos(2 * std::acos(-1.) * v);
}

// Independent scalar step. A Cayley rotation of duration h has angle
// 2 atan(omega*h/2). The middle split uses half of that angle on each leg.
Point reference(const PimdParameters& params, std::size_t k, Point start, Point draw) {
    const bool side   = params.integrator[0] == 'O';
    const bool cayley = params.integrator.find('C') != std::string::npos;
    const Real beta   = 1 / params.thermostat.temperature;
    const Real omega  = frequency(params.beads, k, beta);
    const Real h      = params.dt;
    const Real decay  = std::exp(-(k ? omega : 1) * h * (side ? .5 : 1));
    const Real sigma  = std::sqrt((1 - decay * decay) * mass / beta);
    const Real kick   = .5 * h * mass * (cayley ? 1 : 1 + omega * omega);
    auto [x, p]       = start;
    if (side) { p = decay * p + sigma * draw.x; }
    p -= kick * x;
    const auto legs = side ? 1 : 2;
    for (int i = 0; i < legs; ++i) {
        if (i == 1) { p = decay * p + sigma * draw.x; }
        if (cayley && k) {
            const Real angle = 2 * std::atan(omega * h / 2) / legs;
            const Real old   = x;
            x                = std::cos(angle) * x + std::sin(angle) * p / (mass * omega);
            p                = std::cos(angle) * p - std::sin(angle) * old * (mass * omega);
        } else {
            x += h * p / (legs * mass);
        }
    }
    p -= kick * x;
    if (side) { p = decay * p + sigma * draw.p; }
    return {x, p};
}

// Probe the production transition with two deterministic inputs and two
// independent Gaussian pairs. Recover the noise columns from the latter.
struct Probe {
    std::vector<Point> result;
    std::vector<Point> noise;
};

Probe probe(const PimdParameters& params, Point start, Step id) {
    Harmonic       model;
    const auto     n = params.beads;
    Evaluation     force(model, {1, 1, false, {true}}, n);
    PimdTrajectory path{RunState(83, id), PimdState(params)};
    auto&          s = path.state;
    std::fill(s.q.begin(), s.q.end(), start.x);
    std::fill(s.p.begin(), s.p.end(), start.p);
    force.bind(s.position, {}, {s.energy, s.gradient, {}, {}, {}});
    refresh_force(params, s, force, force, 0);
    auto  rng = path.run.rng;
    Probe result;
    result.noise.resize(n);
    for (auto& noise : result.noise) { noise.x = normal(rng); }
    if (params.integrator[0] == 'O') {
        for (auto& noise : result.noise) { noise.p = normal(rng); }
    }
    integrate_nvt(params, path, force, force);
    check(path.run.rng == rng && model.calls == int(2 * n), "NVT force or draw count");
    for (std::size_t k = 0; k < n; ++k) {
        const auto expected = reference(params, k, start, result.noise[k]);
        close(s.q[k], expected.x, "mode position after split");
        close(s.p[k], expected.p, "mode momentum after split");
        close(s.integration[k], mass * s.q[k], "final harmonic force");
        result.result.push_back({s.q[k], s.p[k]});
    }
    force.unbind();
    return result;
}

Real equilibrium_variance(const PimdParameters& params, bool check_transient = true) {
    const auto origin    = probe(params, {0, 0}, 1);
    const auto other     = probe(params, {0, 0}, 2);
    const auto pos       = probe(params, {1, 0}, 1);
    const auto mom       = probe(params, {0, 1}, 1);
    Real       total     = 0;
    Real       residual2 = 0;
    for (std::size_t k = 0; k < params.beads; ++k) {
        const auto [q, p] = origin.result[k];
        const auto [r, s] = other.result[k];
        const auto [u, v] = origin.noise[k];
        const auto [a, b] = other.noise[k];
        const Point x{pos.result[k].x - q, pos.result[k].p - p};
        const Point y{mom.result[k].x - q, mom.result[k].p - p};
        Point       z1{q / u, p / u};
        Point       z2{};
        if (params.integrator[0] == 'O') {
            const Real det = u * b - a * v;
            z1             = {(q * b - r * v) / det, (p * b - s * v) / det};
            z2             = {(r * u - q * a) / det, (s * u - p * a) / det};
        }
        // Test stationarity directly. At h*omega=160 the highest modes need
        // much longer to relax from rest than in the small-bead cases.
        const Point target = stationary(params, k);
        const Real  rx     = (x.x * x.x * target.x + y.x * y.x * target.p + z1.x * z1.x + z2.x * z2.x) / target.x - 1;
        const Real  rp     = (x.p * x.p * target.x + y.p * y.p * target.p + z1.p * z1.p + z2.p * z2.p) / target.p - 1;
        const Real  cross =
            (x.x * x.p * target.x + y.x * y.p * target.p + z1.x * z1.p + z2.x * z2.p) / std::sqrt(target.x * target.p);
        residual2 += rx * rx + rp * rp + 2 * cross * cross;
        if (!check_transient) {
            total += target.x;
            continue;
        }
        // Iterate C <- A C A^T + G G^T from rest past the slow centroid transient.
        Real xx = 0;
        Real pp = 0;
        Real xp = 0;
        for (int step = 0; step < 100 / params.dt; ++step) {
            const Real nx = x.x * x.x * xx + 2 * x.x * y.x * xp + y.x * y.x * pp + z1.x * z1.x + z2.x * z2.x;
            const Real np = x.p * x.p * xx + 2 * x.p * y.p * xp + y.p * y.p * pp + z1.p * z1.p + z2.p * z2.p;
            xp            = x.x * x.p * xx + (x.x * y.p + x.p * y.x) * xp + y.x * y.p * pp + z1.x * z1.p + z2.x * z2.p;
            xx            = nx;
            pp            = np;
        }
        close(xx, target.x, "coordinate variance");
        close(pp, target.p, "momentum variance");
        close(xp, 0, "cross covariance");
        total += xx;
    }
    check(std::sqrt(residual2) < 3e-9, "normalized mode covariance residual");
    return total;
}

void sample(const PimdParameters& params) {
    constexpr int replicas = 1024;
    Harmonic      model;
    Evaluation    force(model, {1, 1, false, {true}}, params.beads);
    Real          sum = 0;
    for (int id = 0; id < replicas; ++id) {
        PimdTrajectory path{RunState(189, id), PimdState(params)};
        auto&          s = path.state;
        force.bind(s.position, {}, {s.energy, s.gradient, {}, {}, {}});
        refresh_force(params, s, force, force, 0);
        for (; path.run.next_step <= 40 / params.dt; ++path.run.next_step) {
            integrate_nvt(params, path, force, force);
        }
        // One bead-averaged observation per independent endpoint.
        for (Real x : s.position) { sum += x * x / params.beads; }
        force.unbind();
    }
    Real target   = 0;
    Real variance = 0;
    for (std::size_t k = 0; k < params.beads; ++k) {
        const auto vx = stationary(params, k).x;
        target += vx;
        variance += 2 * vx * vx;
    }
    const Real se = std::sqrt(variance / replicas);
    std::cout << params.integrator << " endpoint x^2 " << sum / replicas << " target " << target << " SE " << se
              << '\n';
    check(std::abs(sum / replicas - target) < 5 * se, "sampled path variance");
}
}  // namespace

int main() {
    // opendf 44dc47bd, ScaledCayleyHarmonicCovarianceAt128BeadsAndStiffSprings.
    for (auto split : {"BCOCB", "OBCBO"}) { equilibrium_variance(settings(128, .5, split, .8), false); }
    for (auto split : {"BAOAB", "BCOCB", "OBABO", "OBCBO"}) {
        const auto params = settings(4, .25, split);
        check(params.nvt_split && !params.npt_split && params.nvt_split->name == params.integrator,
              "wrong fixed-cell sequence");
        equilibrium_variance(params);
        sample(params);
    }
    // Refine dt at fixed P and P at fixed dt. The BCOCB configurational
    // moment is independent of dt, so the latter isolates Trotter error.
    const Real finite = equilibrium_variance(settings(4, .15, "BCOCB"));
    const Real coarse = equilibrium_variance(settings(4, .30, "OBABO")) - finite;
    const Real fine   = equilibrium_variance(settings(4, .15, "OBABO")) - finite;
    check(coarse / fine > 4 && coarse / fine < 4.5, "second-order time-step bias");
    const Real exact = .5 / (mass * std::tanh(default_beta / 2));
    const Real e3    = exact - equilibrium_variance(settings(3, .15, "BCOCB"));
    const Real e6    = exact - equilibrium_variance(settings(6, .15, "BCOCB"));
    const Real e12   = exact - equilibrium_variance(settings(12, .15, "BCOCB"));
    std::cout << "time-step error ratio " << coarse / fine << ", bead error ratios " << e3 / e6 << ' ' << e6 / e12
              << '\n';
    check(e3 / e6 > 3 && e3 / e6 < e6 / e12 && e6 / e12 < 4 && e12 > 0, "second-order bead convergence");
}
