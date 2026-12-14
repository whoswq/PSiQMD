// Atomic-unit inputs, results and configuration for direct Ewald and PME.
#pragma once

#include <array>
#include <cmath>
#include <cstddef>
#include <vector>

#include "core/types/scalar.h"

namespace psiqmd::pimd::electrostatics {

// Row-major 3 x 3 cell in bohr with lattice vectors as columns.
using Cell = std::array<Real, 9>;

// Only axis-aligned boxes reach the reciprocal kernels.
inline bool orthorhombic(const Cell& cell) {
    for (int i = 0; i < 9; ++i) {
        if (!std::isfinite(cell[i]) || (i % 4 == 0 ? cell[i] <= 0 : cell[i] != 0)) { return false; }
    }
    const Real volume = cell[0] * cell[4] * cell[8];
    return volume > 0 && std::isfinite(volume);
}

// Read-only site data borrowed from the caller for one evaluation.
struct SitesView {
    const Real* coordinates;  // [3 * size] Cartesian xyz triples in bohr
    const Real* charges;      // [size] charges in units of e
    std::size_t size;         // number of sites
};

// Owned reciprocal and self contributions. The force field handles exclusions.
struct ReciprocalResult {
    // Energy components in Hartree.
    Real reciprocal = 0.0;
    Real self       = 0.0;

    // Derivatives for N sites, including the explicit cell dependence in the virial.
    std::vector<Real>   gradient;         // [3 * N] dU/dr in Hartree/bohr
    std::array<Real, 9> virial{};         // [3 x 3] row-major force virial W_ab in Hartree
    std::vector<Real>   charge_gradient;  // [N] dU/dq in Hartree/e when requested, otherwise empty

    Real energy() const { return reciprocal + self; }
};

// Direct Ewald sums over integer triples in [-kmax, kmax]^3 except the origin.
struct EwaldConfig {
    Real alpha;    // Ewald splitting parameter in bohr^-1
    int  kmax;     // maximum absolute index on each reciprocal axis
    Real coulomb;  // Coulomb prefactor in Hartree bohr/e^2
};

// Independent OpenMP choices for the two direct Ewald loops.
struct DirectExecution {
    bool parallel_density = false;  // one structure factor per mode
    bool parallel_sites   = false;  // one gradient per site
};

// Parameters that determine when the compressed PME plans must be rebuilt.
struct PmeConfig {
    Real alpha;    // Ewald splitting parameter in bohr^-1
    Real coulomb;  // Coulomb prefactor in Hartree bohr/e^2

    // Charge interpolation and reciprocal grid.
    int                spline_order;
    std::array<int, 3> grid;     // mesh size along each lattice vector
    int                kmax;     // maximum absolute index on each reciprocal axis
    int                threads;  // helPME thread count

    bool operator==(const PmeConfig& other) const {
        return alpha == other.alpha && coulomb == other.coulomb && spline_order == other.spline_order &&
               grid == other.grid && kmax == other.kmax && threads == other.threads;
    }
};

}  // namespace psiqmd::pimd::electrostatics
