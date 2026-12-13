#include "core/math/physics.h"

#include <cmath>
#include <stdexcept>
#include <string>

#include "core/math/constants.h"

namespace psiqmd::pimd::units {
namespace {

struct Scale {
    Quantity         quantity;
    std::string_view symbol;
    Real             value;
};

constexpr Real atomic_volume = au_2_m * au_2_m * au_2_m;
constexpr Real angstrom_area = au_2_ang * au_2_ang;

// External units per atomic unit, except for time and rates. These pass through
// fs and fs^-1 first to preserve the historical order of operations on restart.
constexpr Scale scales[] = {
    {Quantity::length,            "bohr",         1                                   },
    {Quantity::length,            "angstrom",     au_2_ang                            },
    {Quantity::length,            "Å",            au_2_ang                            },
    {Quantity::length,            "nm",           au_2_ang / 10                       },
    {Quantity::length,            "m",            au_2_m                              },
    {Quantity::area,              "bohr^2",       1                                   },
    {Quantity::area,              "angstrom^2",   angstrom_area                       },
    {Quantity::area,              "Å^2",          angstrom_area                       },
    {Quantity::area,              "nm^2",         angstrom_area / 100                 },
    {Quantity::area,              "m^2",          au_2_m * au_2_m                     },
    {Quantity::volume,            "bohr^3",       1                                   },
    {Quantity::volume,            "angstrom^3",   angstrom_area * au_2_ang            },
    {Quantity::volume,            "Å^3",          angstrom_area * au_2_ang            },
    {Quantity::volume,            "nm^3",         angstrom_area * au_2_ang / 1000     },
    {Quantity::volume,            "m^3",          atomic_volume                       },
    {Quantity::time,              "fs",           1                                   },
    {Quantity::time,              "ps",           1000                                },
    {Quantity::time,              "ns",           1e6                                 },
    {Quantity::time,              "s",            1e15                                },
    {Quantity::frequency,         "Hz",           1e15                                },
    {Quantity::angular_frequency, "rad/s",        1e15                                },
    {Quantity::mass,              "amu",          au_2_amu                            },
    {Quantity::mass,              "kg",           electron_mass                       },
    {Quantity::energy,            "hartree",      1                                   },
    {Quantity::energy,            "eV",           au_2_ev                             },
    {Quantity::energy,            "J",            au_2_joule                          },
    {Quantity::energy,            "kJ/mol",       au_2_j_per_mol / 1000               },
    {Quantity::energy,            "kcal/mol",     au_2_kcal_per_mol                   },
    {Quantity::energy,            "cm^-1",        au_2_wn                             },
    {Quantity::velocity,          "Å/ps",         au_2_ang_per_ps                     },
    {Quantity::velocity,          "angstrom/ps",  au_2_ang_per_ps                     },
    {Quantity::velocity,          "m/s",          au_2_ang_per_ps * 100               },
    {Quantity::force,             "hartree/bohr", 1                                   },
    {Quantity::force,             "eV/Å",         au_2_ev / au_2_ang                  },
    {Quantity::force,             "kcal/mol/Å",   au_2_kcal_per_mol / au_2_ang        },
    {Quantity::force,             "N",            au_2_newton                         },
    {Quantity::pressure,          "Pa",           au_2_pascal                         },
    {Quantity::pressure,          "bar",          au_2_pascal / 1e5                   },
    {Quantity::pressure,          "atm",          au_2_pascal / 101325                },
    {Quantity::pressure,          "GPa",          au_2_pascal / 1e9                   },
    {Quantity::density,           "kg/m^3",       electron_mass / atomic_volume       },
    {Quantity::density,           "g/cm^3",       electron_mass / atomic_volume / 1000},
};

bool rate(Quantity q) {
    return q == Quantity::frequency || q == Quantity::angular_frequency || q == Quantity::friction;
}

Real checked(Real value) {
    if (!std::isfinite(value)) { throw std::invalid_argument("unit conversion requires a finite result"); }
    return value;
}

}  // namespace

Unit::Unit(Quantity quantity, std::string_view symbol) : scale_(1) {
    if (symbol == (rate(quantity) ? "au^-1" : "au")) { return; }
    if (rate(quantity) && (symbol == "fs^-1" || symbol == "ps^-1")) {
        conversion_ = Conversion::rate;
        scale_      = symbol == "ps^-1" ? 1000 : 1;
        return;
    }
    if (quantity == Quantity::temperature) {
        if (symbol == "K") {
            conversion_ = Conversion::kelvin;
            scale_      = au_2_K;
            return;
        }
        quantity = Quantity::energy;
    }
    for (const auto& entry : scales) {
        if (quantity == entry.quantity && symbol == entry.symbol) {
            if (quantity == Quantity::time) { conversion_ = Conversion::time; }
            if (rate(quantity)) { conversion_ = Conversion::rate; }
            scale_ = entry.value;
            return;
        }
    }
    throw std::invalid_argument("unknown or incompatible unit '" + std::string(symbol) + "'");
}

Real to_atomic(Real value, Unit unit) {
    if (unit.conversion_ == Unit::Conversion::time) { return checked((value * unit.scale_) * fs); }
    if (unit.conversion_ == Unit::Conversion::rate) { return checked((value / unit.scale_) * au_2_fs); }
    if (unit.conversion_ == Unit::Conversion::kelvin) { return checked(value * (1 / unit.scale_)); }
    return checked(value / unit.scale_);
}

Real from_atomic(Real value, Unit unit) {
    if (unit.conversion_ == Unit::Conversion::time) { return checked((value / fs) / unit.scale_); }
    if (unit.conversion_ == Unit::Conversion::rate) { return checked((value * fs) * unit.scale_); }
    return checked(value * unit.scale_);
}

}  // namespace psiqmd::pimd::units
