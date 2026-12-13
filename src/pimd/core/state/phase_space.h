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

// The method fixes the representation, normalization and sampling masses at setup.
// These are the propagated variables, with coordinate index contiguous in each row.
struct RingPolymerState {
    RingPolymerState(std::size_t beads, std::size_t ndof) : q(phase_size(beads, ndof)), p(q.size()) {}
    Array q;  // [B,D] bead, staging or normal-mode coordinates in atomic units
    Array p;  // [B,D] conjugate momenta in the same representation
};

struct CellState {
    Array cell;  // [d,d] bohr, row-major with lattice vectors in columns
};

}  // namespace psiqmd::pimd
