// Neutral atom masses for system preparation. All table values are in atomic mass units (amu).
#pragma once

#include <string_view>

#include "core/types/scalar.h"
#include "core/types/tcb/span.hpp"

namespace psiqmd::pimd {

// Historical opendf data. The average column includes nominal masses for some elements.
// The default is the separate non-averaged column, even when an isotope has a newer mass.
struct Element {
    int              atomic_number;
    std::string_view symbol;
    int              period;
    int              position_in_period;  // One-based ordinal within the full row, including the f block.
    Real             average_mass_amu;
    Real             default_mass_amu;
};

// One explicitly tabulated neutral isotope identified by (Z, A).
struct Isotope {
    int  atomic_number;
    int  mass_number;
    Real mass_amu;
};

// The base element and the mass selected by the input label.
struct ResolvedIsotope {
    const Element& element;
    Real           mass_amu;
};

// References and views borrow immutable program-lifetime data. Invalid lookups throw std::invalid_argument.
const Element&           element(int atomic_number);
const Element&           element(std::string_view symbol);  // ASCII, case insensitive
tcb::span<const Isotope> isotope_table();

// A bare symbol selects the default. A decimal mass prefix such as 2H selects an explicit isotope.
ResolvedIsotope resolve_isotope(std::string_view label);

}  // namespace psiqmd::pimd
