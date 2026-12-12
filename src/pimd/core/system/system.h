// Fixed Cartesian system and independent, optional initial data. Atomic units throughout.
#pragma once

#include <array>
#include <string>

#include "core/types/array.h"

namespace psiqmd::pimd {

// Read-only after setup. D = d * atom count. Topology indices start at zero.
struct System {
    std::size_t                             dimension;
    Array                                   physical_mass;  // [D] electron masses, particle then Cartesian component
    std::vector<std::string>                atom_types;     // [atoms] optional type labels
    std::vector<std::array<std::size_t, 2>> bonds;          // [bonds,2] optional connectivity

    std::size_t ndof() const { return physical_mass.size(); }
    void        validate() const;
};

// A source of Cartesian coordinates, before any method-specific transformation.
// A reader may supply one configuration or a path. There is no implicit bead replication.
struct InitialConfiguration {
    Array position;  // [configurations,D] bohr
    Array momentum;  // [configurations,D] atomic momentum, or empty
    Array cell;      // [d,d] bohr, row-major, lattice vectors in columns, or empty

    void validate(const System& system, std::size_t configurations = 1) const;
};

}  // namespace psiqmd::pimd
