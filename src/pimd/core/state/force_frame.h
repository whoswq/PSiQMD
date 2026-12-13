// Force data at a specified propagation stage. Reading never triggers an evaluation.
#pragma once

#include "core/state/phase_space.h"

namespace psiqmd::pimd {

// Raw physical results for a batch of configurations. Positions belong to the caller.
struct PhysicalResults {
    PhysicalResults(std::size_t beads, std::size_t ndof) : gradient(phase_size(beads, ndof)), energy(beads) {}
    Array gradient;  // [B,D] positive Cartesian gradient in hartree/bohr
    Array energy;    // [B] unweighted U in hartree
};

}  // namespace psiqmd::pimd
