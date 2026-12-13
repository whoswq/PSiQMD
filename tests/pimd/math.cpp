#include <cmath>

#include "check.h"
#include "core/math/constants.h"
#include "core/math/random.h"

int main() {
    using namespace psiqmd::pimd;
    using namespace units;
    check(fs == 41.34137333518211 && au_2_ang == 0.52917721042605914 && au_2_ev == 27.211386033116707 &&
              au_2_K == 315775.01172361453,
          "unit conversion");
    check(mass_h == 1.00782503207 / 0.00054857996886022891 && mass_c == 12. / au_2_amu &&
              mass_n == 14.00307400478 / au_2_amu && mass_o == 15.99491461956 / au_2_amu,
          "isotope masses");
    RandomEngine engine(421), reference(421);
    for (int i = 0; i < 32; ++i) {
        const double u1       = std::ldexp(reference() + .5, -32);
        const double u2       = std::ldexp(reference() + .5, -32);
        const double expected = std::sqrt(-2 * std::log(u1)) * std::cos(6.283185307179586476925286766559 * u2);
        check(std::abs(gaussian(engine) - expected) < 1e-14 && engine == reference, "Box-Muller order");
        auto restored = deserialize_engine(serialize_engine(engine));
        auto copy     = engine;
        for (int j = 0; j < 24; ++j) { check(gaussian(restored) == gaussian(copy), "odd/even replay"); }
    }
    auto words   = serialize_engine(engine);
    words.back() = 625;
    reject("cursor", [&] { deserialize_engine(words); });
    reject("state", [] { deserialize_engine({}); });
    Real          mean = 0;
    Real          m2   = 0;
    constexpr int n    = 200000;
    for (int i = 1; i <= n; ++i) {
        const Real x     = gaussian(engine);
        const Real delta = x - mean;
        mean += delta / i;
        m2 += delta * (x - mean);
    }
    check(std::abs(mean) < 1e-2 && std::abs(m2 / (n - 1) - 1) < 2e-2, "normal moments");
}
