// Resolve the unit once during setup. All internal values use Hartree atomic units.
#pragma once

#include <string_view>

#include "core/types/scalar.h"

namespace psiqmd::pimd::units {

// Temperature denotes k_B T. Frequency counts cycles, angular frequency counts radians,
// and friction is an inverse time. Only energy and temperature accept spectroscopic cm^-1.
enum class Quantity {
    length,
    area,
    volume,
    time,
    frequency,
    angular_frequency,
    friction,
    mass,
    energy,
    temperature,
    velocity,
    force,
    pressure,
    density
};

// A checked conversion for a single physical quantity. Symbols are case sensitive.
class Unit {
   public:
    Unit(Quantity quantity, std::string_view symbol);
    friend Real to_atomic(Real value, Unit unit);
    friend Real from_atomic(Real value, Unit unit);

   private:
    enum class Conversion { linear, time, rate, kelvin };
    Conversion conversion_ = Conversion::linear;
    Real       scale_;
};

Real to_atomic(Real value, Unit unit);
Real from_atomic(Real value, Unit unit);

}  // namespace psiqmd::pimd::units
