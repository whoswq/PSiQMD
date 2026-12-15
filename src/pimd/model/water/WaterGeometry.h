#pragma once

/**
 * @file WaterGeometry.h
 * @brief Intramolecular terms and the linear transformation to charge sites, in atomic units.
 */

#include "WaterInput.h"
#include "core/math/Vector3.h"
#include "model/support/PeriodicCell.h"

namespace psiqmd::pimd::water {

/// Radial stretch evaluated at one O-H bond.
struct Bond {
    Real energy;      ///< Stretch energy, hartree
    Real derivative;  ///< Positive dU/dr, hartree/bohr
};

/// Compute intramolecular energy and add requested atom gradients and affine derivatives.
/// Overwrite [N,3] oxygen positions and [3N,3] charge positions (O/H/H or M/H/H), all in bohr.
Real prepare_geometry(const Parameters& p, ConstView atoms, const PeriodicCell& cell, View oxygen, View sites,
                      View gradient, View virial);

/// Add dU/d(site) to dU/d(atom) by the transpose of the instantaneous site Jacobian.
void project_gradient(const Parameters& p, ConstView site_gradient, View gradient);

/// Positive derivative with respect to a common left strain of the positions and lattice.
inline void add_affine(View virial, const Vector3& derivative, const Vector3& displacement) {
    for (int a = 0; a < 3; ++a) {
        for (int b = 0; b < 3; ++b) { virial[3 * a + b] += derivative[a] * displacement[b]; }
    }
}

}  // namespace psiqmd::pimd::water
