// Independently owned phase spaces. Compose only the blocks required by the method.
#pragma once

#include "core/types/array.h"

namespace psiqmd::pimd {

inline std::size_t phase_size(std::size_t beads, std::size_t ndof) {
    if (!beads || !ndof) { throw std::invalid_argument("phase space requires positive bead and coordinate counts"); }
    return checked_product(beads, ndof);
}

// Classical phase space in atomic units. The System owns physical masses.
struct ParticleState {
    explicit ParticleState(std::size_t ndof) : position(phase_size(1, ndof)), momentum(ndof) {}
    Array position;  // [D] bohr
    Array momentum;  // [D] canonical momentum
};

// Periodic geometry shared by every bead of a path.
struct CellState {
    Array cell;  // [d,d] bohr, row-major with lattice vectors in columns
};

// Raw physical results for a batch of configurations. Positions belong to the caller.
struct PhysicalResults {
    PhysicalResults(std::size_t beads, std::size_t ndof) : gradient(phase_size(beads, ndof)), energy(beads) {}
    Array gradient;  // [B,D] positive Cartesian gradient in hartree/bohr
    Array energy;    // [B] unweighted U in hartree
};

}  // namespace psiqmd::pimd
