#include <cmath>
#include <limits>

#include "../check.h"
#include "core/math/constants.h"
#include "core/math/physics.h"
#include "core/math/random.h"

namespace {
using namespace psiqmd::pimd;
using namespace units;

void conversions() {
    // Independent decimal arithmetic with the original SI inputs, using
    // a0 = hbar^2/(m_e k_e e^2), E_h = k_e e^2/a0 and the PSiQMD fs convention.
    const auto verify = [](Quantity kind, const char* symbol, Real per_atomic) {
        const Unit unit(kind, symbol);
        check(std::abs(from_atomic(1, unit) / per_atomic - 1) < 2e-14, symbol);
        check(std::abs(to_atomic(per_atomic, unit) - 1) < 2e-14, symbol);
        check(std::abs(from_atomic(to_atomic(2.5, unit), unit) - 2.5) < 5e-14, symbol);
    };
    constexpr Real ang  = 0.52917721042605892;
    constexpr Real time = 41.34137333518211;
    verify(Quantity::length, "Å", ang);
    verify(Quantity::length, "angstrom", ang);
    verify(Quantity::length, "nm", ang / 10);
    verify(Quantity::length, "m", ang * 1e-10);
    verify(Quantity::area, "Å^2", ang * ang);
    verify(Quantity::volume, "nm^3", ang * ang * ang / 1000);
    verify(Quantity::time, "fs", 1 / time);
    verify(Quantity::time, "ps", 1e-3 / time);
    verify(Quantity::time, "ns", 1e-6 / time);
    verify(Quantity::time, "s", 1e-15 / time);
    verify(Quantity::frequency, "Hz", time * 1e15);
    verify(Quantity::angular_frequency, "rad/s", time * 1e15);
    verify(Quantity::friction, "ps^-1", time * 1000);
    verify(Quantity::mass, "amu", 0.00054857996886022891);
    verify(Quantity::mass, "kg", 9.1093835611e-31);
    verify(Quantity::energy, "J", 4.359744652448997e-18);
    verify(Quantity::energy, "eV", 27.211386033116707);
    verify(Quantity::energy, "kJ/mol", 2625.499640082658);
    verify(Quantity::energy, "kcal/mol", 627.5094742071363);
    verify(Quantity::temperature, "K", 315775.01172361463);
    verify(Quantity::temperature, "cm^-1", 219474.63146818128);
    verify(Quantity::velocity, "m/s", 2187691.2616693934);
    verify(Quantity::velocity, "Å/ps", 21876.912616693934);
    verify(Quantity::force, "N", 8.238723373855831e-8);
    verify(Quantity::force, "eV/Å", 27.211386033116707 / ang);
    verify(Quantity::force, "kcal/mol/Å", 627.5094742071363 / ang);
    verify(Quantity::pressure, "Pa", 29421015305321.51);
    verify(Quantity::pressure, "bar", 294210153.0532151);
    verify(Quantity::pressure, "atm", 29421015305321.51 / 101325);
    verify(Quantity::pressure, "GPa", 29421.01530532151);
    verify(Quantity::density, "kg/m^3", 6.1473167476131803);
    verify(Quantity::density, "g/cm^3", 0.00614731674761318);
    check(to_atomic(0.00002, {Quantity::time, "ps"}) == 0.02 * time, "ps rounding");
    check(to_atomic(10, {Quantity::friction, "ps^-1"}) == 0.01 * (1 / time), "rate rounding");
    reject("Hz", [] { Unit(Quantity::angular_frequency, "Hz"); });
    reject("cm^-1", [] { Unit(Quantity::friction, "cm^-1"); });
    reject("K", [] { Unit(Quantity::energy, "K"); });
    reject("finite", [] { to_atomic(std::numeric_limits<Real>::max(), {Quantity::time, "fs"}); });
    reject("finite", [] { from_atomic(std::numeric_limits<Real>::infinity(), {Quantity::length, "au"}); });
}
}  // namespace

int main() {
    conversions();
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
