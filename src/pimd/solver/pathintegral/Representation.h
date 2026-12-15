#pragma once

/**
 * @file Representation.h
 * @brief Coordinate and cotangent maps for a closed path in atomic units.
 */

#include "core/types/array.h"

namespace psiqmd::pimd::pathintegral {

/// The propagation variables are beads, staging deviations or real normal modes.
enum class Representation { primitive, staging, normal_mode };

/// For x = F q the canonical momenta satisfy p = F^T bead_p.
/// All maps overwrite disjoint [P,D] arrays with D contiguous Cartesian components.
struct Transform {
    /// links[s] is the incoming interval at bead s in units of beta/P.
    Transform(Representation basis, bool scaled, ConstView links, ConstView physical_mass, Real beta);

    Array mass;    ///< [P,D] sampling masses in electron masses
    Array omega2;  ///< [P] squared spring frequencies in inverse atomic time squared, Fourier for primitive
    Array modes;   ///< [P,P] orthonormal rows for normal modes or primitive Cayley, empty for staging

    void to_beads(ConstView q, View x) const;
    void to_modes(ConstView x, View q) const;
    void momentum_to_beads(ConstView p, View bead_p) const;
    void momentum_from_beads(ConstView bead_p, View p) const;
    /// Multiply the positive sampling gradient by F^T/P, accounting for the bead average once.
    void project_gradient(ConstView sampling, View integration) const;

    /// Use the actual normal basis from a file, allowing rotations in degenerate eigenspaces.
    void restore_modes(ConstView saved);

    /// Orthogonal change of basis used inside the primitive Cayley step, without any scale factor.
    void rotate(ConstView source, View destination, bool transpose) const;

   private:
    Representation basis_;        ///< Basis used by q and p
    std::size_t    ndof_;         ///< D, number of components per bead
    Real           scale_;        ///< sqrt(P) for scaled normal coordinates, otherwise 1
    Array          links_;        ///< [P] incoming relative link lengths
    Array          bridge_;       ///< [P] staging coefficient multiplying the next bead
    Array          eigenvalues_;  ///< [P] dimensionless eigenvalues of the weighted cyclic Laplacian
};

}  // namespace psiqmd::pimd::pathintegral
