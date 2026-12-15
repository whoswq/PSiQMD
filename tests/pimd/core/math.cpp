#include <cmath>
#include <limits>

#include "../check.h"
#include "core/math/Matrix3.h"
#include "core/math/Vector3.h"
#include "core/math/constants.h"
#include "core/math/physics.h"
#include "core/math/random.h"
#include "core/types/array.h"

namespace {
using namespace psiqmd::pimd;
using namespace units;

void vector_operations() {
    Real       packed[]{0, 0, 0, 1, 2, -2};
    const auto x = vector3::load(packed + 3);
    packed[3]    = 0;
    check(x == Vector3{1, 2, -2}, "owned xyz triple from a flat buffer");
    const Vector3 y{4, -1, 2};
    check(vector3::dot(x, y) == -2 && vector3::squared_norm(x) == 9 && vector3::norm(x) == 3,
          "dot product and Euclidean norm");
    check(vector3::cross(x, y) == Vector3{2, -10, -9} && vector3::cross(y, x) == Vector3{-2, 10, 9},
          "right-handed cross product");
    check(vector3::cross(x, x) == Vector3{} && vector3::norm(Vector3{}) == 0,
          "collinear cross product and zero length");
}

void matrix_operations() {
    constexpr Matrix3 h{1, 2, 3, 4, 5, 6, 7, 8, 10};
    static_assert(matrix3::trace(h) == 16, "matrix trace sums the three diagonal entries");
    Array      packed(h.begin(), h.end());
    const auto copy = matrix3::from_view(packed);
    packed[0]       = 0;
    check(copy == h, "own the nine row-major entries");
    reject("3 by 3", [&] { matrix3::from_view(ConstView(packed).first(8)); });

    check(matrix3::determinant(h) == -3, "signed determinant");
    check(matrix3::transpose(h) == Matrix3{1, 4, 7, 2, 5, 8, 3, 6, 10}, "transpose a nonsymmetric matrix");
    check(matrix3::multiply(h, matrix3::transpose(h)) == Matrix3{14, 32, 53, 32, 77, 128, 53, 128, 213},
          "row-major matrix product");
    check(matrix3::transform(h, {1, 2, -2}) == Vector3{-1, 2, 3}, "row-major matrix times column vector");
    check(matrix3::inverse({1, 2, 3, 0, 1, 4, 5, 6, 0}) == Matrix3{-24, 18, 5, 20, -15, -4, -5, 4, 1},
          "exact inverse of an integer matrix with determinant one");
}

void conversions() {
    // Independent decimal arithmetic from the NIST 2022 table, using the
    // published atomic units of length, time and energy at their listed precision.
    const auto verify = [](Quantity kind, const char* symbol, Real per_atomic) {
        const Unit unit(kind, symbol);
        check(std::abs(from_atomic(1, unit) / per_atomic - 1) < 2e-14, symbol);
        check(std::abs(to_atomic(per_atomic, unit) - 1) < 2e-14, symbol);
        check(std::abs(from_atomic(to_atomic(2.5, unit), unit) - 2.5) < 5e-14, symbol);
    };
    constexpr Real ang  = 0.529177210544;
    constexpr Real time = 41.341373335170154;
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
    verify(Quantity::mass, "amu", 0.0005485799090441);
    verify(Quantity::mass, "kg", 9.1093837139e-31);
    verify(Quantity::energy, "J", 4.3597447222060e-18);
    verify(Quantity::energy, "eV", 27.211386245981166);
    verify(Quantity::energy, "kJ/mol", 2625.499639479163);
    verify(Quantity::energy, "kcal/mol", 627.50947406289746);
    verify(Quantity::temperature, "K", 315775.0248039871);
    verify(Quantity::temperature, "cm^-1", 219474.6313631411);
    verify(Quantity::velocity, "m/s", 2187691.262156344);
    verify(Quantity::velocity, "Å/ps", 21876.91262156344);
    verify(Quantity::force, "N", 8.238723503841245e-8);
    verify(Quantity::force, "eV/Å", 27.211386245981166 / ang);
    verify(Quantity::force, "kcal/mol/Å", 627.50947406289746 / ang);
    verify(Quantity::pressure, "Pa", 29421015756393.353);
    verify(Quantity::pressure, "bar", 294210157.56393353);
    verify(Quantity::pressure, "atm", 29421015756393.353 / 101325);
    verify(Quantity::pressure, "GPa", 29421.015756393353);
    verify(Quantity::density, "kg/m^3", 6.147316846617457);
    verify(Quantity::density, "g/cm^3", 0.006147316846617457);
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
    vector_operations();
    matrix_operations();
    conversions();
    using namespace psiqmd::pimd;
    using namespace units;
    check(planck == 6.62607015e-34 && boltzmann == 1.380649e-23 && elementary_charge == 1.602176634e-19 &&
              avogadro == 6.02214076e23 && speed_of_light == 299792458.,
          "SI defining constants");
    check(proton_mass == 1.67262192595e-27 && neutron_mass == 1.67492750056e-27 && amu_mass == 1.66053906892e-27 &&
              vacuum_permittivity == 8.8541878188e-12,
          "CODATA 2022 masses and vacuum permittivity");
    check(std::abs(hbar / 1.0545718176461565e-34 - 1) < 2e-15 &&
              std::abs(coulomb_constant / 8.987551786170797e9 - 1) < 2e-15,
          "reduced Planck and Coulomb constants");
    // One u times Avogadro's constant differs slightly from one gram per mole.
    const Real acceleration = au_2_amu * std::pow(au_2_ang / 10 / au_2_ps, 2) / (au_2_j_per_mol / 1000);
    check(std::abs(acceleration - 0.9999999989513651) < 2e-14, "force per u to nm/ps^2");
    check(mass_h == 1.00782503207 / 0.0005485799090441 && mass_c == 12. / au_2_amu &&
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
