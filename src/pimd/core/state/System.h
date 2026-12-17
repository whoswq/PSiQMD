#pragma once

/**
 * @file System.h
 * @brief Physical system and initial Cartesian data for MD and PIMD.
 *
 * Model and input readers supply data in atomic units and in atom order. For Natom atoms
 * in d dimensions, each configuration has D = Natom * d coordinates. Component a
 * of atom i has zero-based offset i * d + a within a configuration.
 */

#include <array>
#include <cstddef>
#include <string>
#include <vector>

#include "core/types/array.h"

namespace psiqmd::pimd {

/// Physical masses and topology shared by all beads. Solvers borrow this data read-only after setup.
struct System {
    std::size_t dimension;      ///< Spatial dimension d > 0.
    Array       physical_mass;  ///< [D] Positive finite mass in electron masses for each Cartesian component.

    // Optional topology data in input order. Nbond counts bonded pairs.
    std::vector<std::string>                atom_types;        ///< [Natom] Element symbols or topology names.
    std::vector<std::array<std::size_t, 2>> bonds;             ///< [Nbond, 2] Distinct atom indices in [0, Natom).
    std::vector<int>                        atomic_numbers{};  ///< [Natom] Topology atomic numbers, 0 if unknown.

    /// Number of Cartesian degrees of freedom D per configuration.
    std::size_t ndof() const { return physical_mass.size(); }

    /// @throws std::invalid_argument for invalid dimensions, masses or inconsistent topology.
    void validate() const;
};

/// One Cartesian configuration or a full path before the solver transforms coordinates.
/// The solver handles replication when the reader supplies a single configuration.
struct InitialConfiguration {
    Array position;  ///< [configurations, D] Positions in bohr, with the coordinate index varying fastest.
    Array momentum;  ///< [configurations, D] Momenta in atomic units, same order as position, or empty.

    Array cell;  ///< [d, d] Shared cell in bohr, row-major with lattice vectors in columns, or empty.

    /// Validate exactly `configurations` Cartesian configurations against `system`.
    /// @throws std::invalid_argument for an invalid system, zero configurations, wrong shape or nonfinite value.
    /// @throws std::overflow_error if an array size exceeds the range of std::size_t.
    void validate(const System& system, std::size_t configurations = 1) const;
};

}  // namespace psiqmd::pimd
