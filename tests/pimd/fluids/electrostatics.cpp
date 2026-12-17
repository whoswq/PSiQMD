// Independent Ewald checks using the four-site cell of opendf 44dc47bd,
// unitests/test_forcefield/test_electrostatics.cpp. All quantities are in atomic units.
#include <array>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <stdexcept>

#include "../check.h"
#include "model/electrostatics/coulomb_pair.h"
#include "model/electrostatics/ewald.h"
#include "model/electrostatics/pme.h"

namespace {
using namespace psiqmd::pimd;
using namespace psiqmd::pimd::electrostatics;

const long double pi = std::acos(-1.L);

/// A neutral cell with lattice vectors in columns. Charge derivatives allow nonneutral displacements.
struct Frame {
    Cell                 h{18, 2, 1, 0, 19, 3, 0, 0, 20};                                   ///< [3,3] bohr
    std::array<Real, 12> x{1.1, 2.3, 3.7, 5.3, 7.1, 9.2, 8.8, 4.1, 6.9, 12.2, 13.4, 14.6};  ///< [4,3] bohr
    std::array<Real, 4>  q{1., -.8, .6, -.8};                                               ///< [4] elementary charge

    SitesView sites() const { return {x.data(), q.data(), q.size()}; }
};

void near(long double value, long double expected, long double tolerance, const char* label, int index = 0) {
    if (!(std::abs(value - expected) <= tolerance)) {
        std::cerr << std::setprecision(17) << label << "[" << index << "] got " << value << " expected " << expected
                  << " tolerance " << tolerance << '\n';
        throw std::runtime_error(label);
    }
}

// The integral for (dU/dr)/r of -qq erf(alpha r)/r stays regular at r=0.
// Composite Simpson quadrature avoids subtracting terms of order 1/r^2.
long double excluded_slope(long double r, long double qq, long double alpha) {
    constexpr int n   = 2000;
    long double   sum = 0;
    for (int i = 0; i <= n; ++i) {
        const long double t      = static_cast<long double>(i) / n;
        const long double z      = alpha * r * t;
        const int         weight = i == 0 || i == n ? 1 : (i % 2 ? 4 : 2);
        sum += weight * t * t * std::exp(-z * z);
    }
    return 4 * qq * alpha * alpha * alpha * sum / (3 * n * std::sqrt(pi));
}

void pairs() {
    constexpr Real qq    = -.76;
    constexpr Real alpha = .31;
    for (Real r : {0., 1e-9, 1e-5, .1, 1., 7.}) {
        const auto        p = coulomb_pair(r, qq, alpha, Coulomb::ExcludedCorrection);
        const long double z = static_cast<long double>(alpha) * r;
        near(p.energy, r ? -qq * std::erf(z) / r : -2 * qq * alpha / std::sqrt(pi), 2e-13, "excluded energy");
        near(p.gradient_over_r, excluded_slope(r, qq, alpha), 2e-12, "excluded slope");
        if (r == 0) { continue; }
        for (auto mode : {Coulomb::Full, Coulomb::Screened}) {
            const auto        value     = coulomb_pair(r, qq, alpha, mode);
            const long double energy    = qq * (mode == Coulomb::Full ? 1.L : std::erfc(z)) / r;
            const long double screening = mode == Coulomb::Full ? 0 : 2 * qq * alpha * std::exp(-z * z) / std::sqrt(pi);
            const long double slope     = -(energy + screening) / r / r;
            near(value.energy, energy, 2e-13L * (1 + std::abs(energy)), "Coulomb energy");
            near(value.gradient_over_r, slope, 2e-12L * (1 + std::abs(slope)), "Coulomb slope");
        }
    }
}

using Vector = std::array<long double, 3>;
Vector cross(const Vector& a, const Vector& b) {
    return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]};
}

// Expand |rho|^2 into pair cosines and keep both signs of every nonzero k.
long double density_squared(const Frame& f, const Vector& k) {
    long double sum = 0;
    for (int i = 0; i < 4; ++i) {
        sum += static_cast<long double>(f.q[i]) * f.q[i];
        for (int j = 0; j < i; ++j) {
            long double phase = 0;
            for (int d = 0; d < 3; ++d) { phase += k[d] * (static_cast<long double>(f.x[3 * i + d]) - f.x[3 * j + d]); }
            sum += 2.L * f.q[i] * f.q[j] * std::cos(phase);
        }
    }
    return sum;
}

constexpr EwaldConfig config{.31, 6, 1.23};
long double           energy(const Frame& f) {
    const auto&       h = f.h;
    const Vector      a{h[0], h[3], h[6]};
    const Vector      b{h[1], h[4], h[7]};
    const Vector      c{h[2], h[5], h[8]};
    const auto        u      = cross(b, c);
    const auto        v      = cross(c, a);
    const auto        w      = cross(a, b);
    const long double volume = a[0] * u[0] + a[1] * u[1] + a[2] * u[2];
    const long double alpha  = config.alpha;
    const int         n      = config.kmax;
    long double       sum    = 0;
    for (int i = -n; i <= n; ++i) {
        for (int j = -n; j <= n; ++j) {
            for (int l = -n; l <= n; ++l) {
                if (i == 0 && j == 0 && l == 0) { continue; }
                Vector      k{};
                long double square = 0;
                for (int d = 0; d < 3; ++d) {
                    k[d] = 2 * pi * (i * u[d] + j * v[d] + l * w[d]) / volume;
                    square += k[d] * k[d];
                }
                sum += std::exp(-square / (4 * alpha * alpha)) * density_squared(f, k) / square;
            }
        }
    }
    sum *= 2 * pi / volume;
    for (Real q : f.q) { sum -= alpha * q * q / std::sqrt(pi); }
    return config.coulomb * sum;
}

// Simultaneous left strain of the cell and positions holds fractional coordinates fixed.
Frame strain(const Frame& f, int a, int b, Real step) {
    Frame result = f;
    for (int j = 0; j < 3; ++j) { result.h[3 * a + j] += step * f.h[3 * b + j]; }
    for (int i = 0; i < 4; ++i) { result.x[3 * i + a] += step * f.x[3 * i + b]; }
    return result;
}

void derivatives(const Frame& f) {
    DirectEwald backend;
    const auto& result = backend.evaluate(f.sites(), f.h, config, true);
    check(result.gradient.size() == f.x.size() && result.charge_gradient.size() == f.q.size(),
          "Ewald derivative shapes");
    near(result.energy(), energy(f), 3e-13, "Ewald energy");
    for (Real step : {4e-5, 2e-5, 1e-5}) {
        for (int i = 0; i < 12; ++i) {
            auto plus  = f;
            auto minus = f;
            plus.x[i] += step;
            minus.x[i] -= step;
            near(result.gradient[i], (energy(plus) - energy(minus)) / (2 * step), 2e-10, "dU/dx", i);
        }
        for (int i = 0; i < 4; ++i) {
            auto plus  = f;
            auto minus = f;
            plus.q[i] += step;
            minus.q[i] -= step;
            near(result.charge_gradient[i], (energy(plus) - energy(minus)) / (2 * step), 2e-10, "dU/dq", i);
        }
        // This low-level interface returns force virial W = -dU/dstrain.
        for (int i = 0; i < 9; ++i) {
            const auto plus  = energy(strain(f, i / 3, i % 3, step));
            const auto minus = energy(strain(f, i / 3, i % 3, -step));
            near(result.virial[i], (minus - plus) / (2 * step), 3e-9, "force virial", i);
        }
    }
}

void empty_modes(const Frame& f) {
    DirectEwald backend;
    for (auto empty : {
             EwaldConfig{.31, 0, 1.23},
             EwaldConfig{0,   1, 1.23},
             EwaldConfig{0,   0, 1.23}
    }) {
        backend.evaluate(f.sites(), f.h, config, true);
        const auto&       result = backend.evaluate(f.sites(), f.h, empty, true);
        const long double factor = -empty.coulomb * empty.alpha / std::sqrt(pi);
        long double       self   = 0;
        check(result.charge_gradient.size() == f.q.size(), "missing self gradient");
        for (int i = 0; i < 4; ++i) {
            self += factor * f.q[i] * f.q[i];
            near(result.charge_gradient[i], 2 * factor * f.q[i], 1e-15, "self derivative", i);
        }
        near(result.self, self, 1e-15, "self energy");
        near(result.reciprocal, 0, 0, "empty reciprocal sum");
        for (Real value : result.gradient) { near(value, 0, 0, "empty gradient"); }
        for (Real value : result.virial) { near(value, 0, 0, "empty virial"); }
        check(backend.evaluate(f.sites(), f.h, config).charge_gradient.empty(), "stale charge derivatives");
    }
}

// Sum a symmetric real-space image cube. Only the same site at image zero is excluded.
long double image_energy(const Frame& f, long double alpha) {
    long double sum = 0;
    for (int x = -2; x <= 2; ++x) {
        for (int y = -2; y <= 2; ++y) {
            for (int z = -2; z <= 2; ++z) {
                for (int i = 0; i < 4; ++i) {
                    for (int j = 0; j < 4; ++j) {
                        if (i == j && x == 0 && y == 0 && z == 0) { continue; }
                        long double square = 0;
                        for (int d = 0; d < 3; ++d) {
                            const long double delta = static_cast<long double>(f.x[3 * i + d]) - f.x[3 * j + d] +
                                                      x * f.h[3 * d] + y * f.h[3 * d + 1] + z * f.h[3 * d + 2];
                            square += delta * delta;
                        }
                        const auto r = std::sqrt(square);
                        sum += .5L * f.q[i] * f.q[j] * std::erfc(alpha * r) / r;
                    }
                }
            }
        }
    }
    return sum;
}

void split_independence(const Frame& f) {
    DirectEwald backend;
    const auto  total = [&](Real alpha) {
        return image_energy(f, alpha) + backend.evaluate(f.sites(), f.h, {alpha, 12, 1}).energy();
    };
    const auto target = total(.22);
    near(total(.31), target, 2e-12, "neutral Ewald split");
    near(total(.4), target, 2e-12, "neutral Ewald split");
}

#if PSIPIMD_ENABLE_HELPME
void compare(const ReciprocalResult& value, const ReciprocalResult& target, Real tolerance) {
    near(value.reciprocal, target.reciprocal, tolerance, "PME reciprocal");
    near(value.self, target.self, tolerance, "PME self");
    check(value.gradient.size() == 12 && target.gradient.size() == 12, "PME gradient size");
    for (int i = 0; i < 12; ++i) { near(value.gradient[i], target.gradient[i], tolerance, "PME gradient", i); }
    for (int i = 0; i < 9; ++i) { near(value.virial[i], target.virial[i], tolerance, "PME virial", i); }
}

void mesh(const Frame& f) {
    PmeConfig settings{
        .31, 1., 6, {32, 36, 40},
           8, 1
    };
    PmeBackend backend(settings);
    const auto coarse = backend.evaluate(f.sites(), f.h);
    // An integer mesh translation preserves all spline offsets.
    auto shifted = f;
    for (int i = 0; i < 4; ++i) {
        for (int d = 0; d < 3; ++d) {
            shifted.x[3 * i + d] += f.h[3 * d] / 32 + 3 * f.h[3 * d + 1] / 36 - 2 * f.h[3 * d + 2] / 40;
        }
    }
    compare(backend.evaluate(shifted.sites(), f.h), coarse, 3e-12);

    DirectEwald direct;
    const auto& target = direct.evaluate(f.sites(), f.h, {settings.alpha, settings.kmax, settings.coulomb});
    settings.grid      = {64, 72, 80};
    backend.configure(settings);
    const auto fine = backend.evaluate(f.sites(), f.h);
    compare(fine, target, 2e-7);
    check(std::abs(fine.energy() - target.energy()) <= std::abs(coarse.energy() - target.energy()) + 1e-13,
          "PME refinement");
    settings.alpha = -1;
    reject("PME configuration", [&] { backend.configure(settings); });
    compare(backend.evaluate(f.sites(), f.h), fine, 2e-12);
}
#endif
}  // namespace

int main() {
    const Frame frame;
    pairs();
    derivatives(frame);
    empty_modes(frame);
    split_independence(frame);
#if PSIPIMD_ENABLE_HELPME
    mesh(frame);
#endif
}
