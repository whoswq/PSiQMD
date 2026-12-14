// Check the historical mass tables and the distinction between defaults and explicit isotope labels.
#include "core/math/element.h"

#include <array>
#include <cmath>
#include <string>
#include <utility>

#include "../check.h"

int main() {
    using namespace psiqmd::pimd;
    constexpr std::array<int, 7> widths{2, 8, 8, 18, 18, 32, 32};
    int                          z = 0;
    for (std::size_t row = 0; row < widths.size(); ++row) {
        for (int position = 1; position <= widths[row]; ++position) {
            const auto& atom = element(++z);
            check(atom.atomic_number == z && atom.period == static_cast<int>(row + 1) &&
                      atom.position_in_period == position,
                  "periodic table order");
            check(&element(atom.symbol) == &atom, "element lookup and uniqueness");
            check(std::isfinite(atom.average_mass_amu) && atom.average_mass_amu > 0 &&
                      std::isfinite(atom.default_mass_amu) && atom.default_mass_amu > 0,
                  "positive element masses");
            check(resolve_isotope(atom.symbol).mass_amu == atom.default_mass_amu, "bare symbol mass");
        }
    }

    const auto data = isotope_table();
    check(data.size() == 354, "opendf isotope coverage");
    std::pair<int, int> previous{};
    for (const auto& entry : data) {
        const auto& atom = element(entry.atomic_number);
        const auto  key  = std::pair{entry.atomic_number, entry.mass_number};
        check(previous < key && entry.atomic_number <= previous.first + 1, "isotope order, uniqueness and coverage");
        previous = key;
        check(std::isfinite(entry.mass_amu) && entry.mass_amu > 0 && std::round(entry.mass_amu) == entry.mass_number,
              "isotope mass number");
        const auto tag    = std::to_string(entry.mass_number) + std::string(atom.symbol);
        const auto result = resolve_isotope(tag);
        check(&result.element == &atom && result.mass_amu == entry.mass_amu, "isotope lookup");
    }
    check(previous.first == 118, "missing last element");

    // Independent spot checks against opendf d26e2b6e utils/elements.h.
    check(element("h").average_mass_amu == 1.007947 && resolve_isotope("H").mass_amu == 1.00782503207 &&
              resolve_isotope("1H").mass_amu == 1.00782503223 && resolve_isotope("2h").mass_amu == 2.01410177812,
          "hydrogen mass choices");
    check(element("cU").atomic_number == 29 && element(29).symbol == "Cu" && element("CU").average_mass_amu == 63.5463,
          "copper symbol");
    check(resolve_isotope("13C").mass_amu == 13.00335483507 && resolve_isotope("18O").mass_amu == 17.99915961286 &&
              resolve_isotope("294OG").mass_amu == 294.21392 && element(118).default_mass_amu == 293.214670,
          "explicit isotope table");

    for (int invalid : {-1, 0, 119}) {
        reject(std::to_string(invalid).c_str(), [&] { element(invalid); });
    }
    reject("2H", [] { element("2H"); });
    reject("element", [] { element(""); });
    reject("element", [] { resolve_isotope(std::string_view("1H\0", 3)); });
    for (const char* invalid : {"NU", "Xx", "0H", "01H", "+2H", "-1H", "4H", "18", "2 H", "H2", "2H ", "3.0H",
                                "99999999999999999H", "295Og"}) {
        reject(invalid, [&] { resolve_isotope(invalid); });
    }
}
