// Compare the factored fixed-charge sum against direct k.r phases.
// The Python reference separately enumerates both signs of each mode.
#include <cmath>

#include "../check.h"
#include "model/electrostatics/ewald.h"
#include "model/electrostatics/pme.h"

namespace {
using namespace psiqmd::pimd;
using namespace psiqmd::pimd::electrostatics;

void near(Real value, Real expected) {
    check(std::abs(value - expected) < 2e-12 * (1 + std::abs(expected)), "reciprocal sum mismatch");
}

void compare(const ReciprocalResult& value, const ReciprocalResult& reference) {
    near(value.reciprocal, reference.reciprocal);
    near(value.self, reference.self);
    check(value.gradient.size() == reference.gradient.size(), "Cartesian gradient shape");
    check(value.charge_gradient == reference.charge_gradient, "unexpected charge gradient");
    for (std::size_t i = 0; i < value.gradient.size(); ++i) { near(value.gradient[i], reference.gradient[i]); }
    for (int i = 0; i < 9; ++i) { near(value.virial[i], reference.virial[i]); }
}

// Cross the site block boundary in both directions, changing the harmonic
// and padding widths. Keep a separate unblocked evaluator as the oracle.
void check_blocks() {
    const Cell  h{22, 1.5, -.4, -2, 24, 3, .7, -.5, 21};
    DirectEwald direct;
    DirectEwald blocked;
    for (int n : {32, 17, 16, 15, 0, 1, 33}) {
        Array q(n);
        Array x(3 * n);
        for (int i = 0; i < n; ++i) {
            q[i] = .2 * (i % 5 - 2);
            for (int j = 0; j < 3; ++j) { x[3 * i + j] = 15 * std::sin(2.1 * i + .7 * j); }
        }
        const SitesView sites{x.data(), q.data(), q.size()};
        for (int k : {3, 4, 6, 7, 8, 10, 11}) {
            const EwaldConfig config{.32, k, 1.2};
            const auto&       expected = direct.evaluate(sites, h, config);
            compare(blocked.evaluate(sites, h, config, false, {true, false, true}), expected);
            compare(blocked.evaluate(sites, h, config, false, {false, true, true}), expected);
        }
    }
}

#if PSIPIMD_ENABLE_HELPME
// Two workers use helPME's partitioned spread, inverse and probe. Compare
// with single-worker stencils on wrapped sites and non-tile-sized meshes.
void check_mesh(SitesView sites) {
    for (int order : {4, 5, 6, 8}) {
        for (int k : {0, 1, 7}) {
            PmeConfig config{.32, 1.2, order, {19, 22, 25}, k, 1};
            PmeBackend single(config);
            config.threads = 2;
            PmeBackend parallel(config);
            for (const Cell& h : {
                     Cell{22, 0, 0,  0,  25, 0, 0, 0,   19},
                     Cell{23, 1, -2, .5, 24, 3, 1, -.5, 21}
            }) {
                const auto& expected = parallel.evaluate(sites, h);
                compare(single.evaluate(sites, h), expected);
                compare(single.evaluate(sites, h), expected);
            }
        }
    }
}
#endif
}  // namespace

int main() {
    const Array     q{-.82, .41, .41, -.84, .42, .42};
    Array           x{1, 4, -2, 1.42, 4.2, -2, 1, 5, -2.3, 5, -1, 6.9, 4.4, -1.1, 7.4, 5.3, -.4, 7};
    const SitesView sites{x.data(), q.data(), q.size()};
    check_blocks();
#if PSIPIMD_ENABLE_HELPME
    check_mesh(sites);
#endif
    DirectEwald model;
    for (const Cell& h : {
             Cell{22, 0, 0,  0,  25, 0, 0, 0,   19},
             Cell{23, 1, -2, .5, 24, 3, 1, -.5, 21}
    }) {
        for (int k : {1, 7, 10, 32, 33, 0}) {
            const EwaldConfig config{.4, k, 1};
            const auto        reference = model.evaluate(sites, h, config);
            compare(model.evaluate(sites, h, config, false, {false, false, true}), reference);
            compare(model.evaluate(sites, h, config, false, {true, true, true}), reference);
            x[1] += .05;
        }
        const EwaldConfig config{.25, 5, 1};
        const auto        reference = model.evaluate(sites, h, config, true);
        compare(model.evaluate(sites, h, config, true, {false, false, true}), reference);
        reject("splitting parameter", [&] { model.evaluate(sites, h, {1e-200, 4, 1}); });
        compare(model.evaluate(sites, h, config, true), reference);
    }
}
