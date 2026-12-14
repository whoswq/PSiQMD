#pragma once

/**
 * @file nonbonded_kernels.h
 * @brief Per-pair Lennard-Jones and force scatter for the
 *        general force field. All atomic units.
 *
 * Each term accumulates energy into `E` and (dU/dr)/r into `dEdr_over_r`, so a
 * pair can sum LJ and Coulomb before a single scatter step distributes the
 * gradient and virial.
 *
 * Coulomb primitives are owned by ../electrostatics/coulomb_pair.h.
 */

#include "core/math/Vector3.h"

namespace psiqmd::pimd::generalff {
namespace nonbonded {

/// U_LJ = C12/r^12 - C6/r^6.
inline void lj_term(Real r2, Real C12, Real C6, Real& E, Real& dEdr_over_r) {
    const Real inv2  = 1.0 / r2;
    const Real inv6  = inv2 * inv2 * inv2;
    const Real inv12 = inv6 * inv6;
    E += C12 * inv12 - C6 * inv6;
    dEdr_over_r += (-12.0 * C12 * inv12 + 6.0 * C6 * inv6) * inv2;
}

/// Distribute a pair's accumulated (dU/dr)/r into the gradient and virial.
/// `d` is the displacement r_i - r_j; force on i is -(dU/dr)/r * d.
inline void scatter_pair(int i, int j, const Vector3& d, Real dEdr_over_r, Real* dV, Real* vir) {
    if (dV == nullptr) { return; }
    Vector3 Fi;  // Force on atom i, hartree/bohr.
    for (int a = 0; a < 3; ++a) {
        const Real g = dEdr_over_r * d[a];
        dV[3 * i + a] += g;
        dV[3 * j + a] -= g;
        Fi[a] = -g;
    }
    if (vir != nullptr) {
        for (int a = 0; a < 3; ++a) {
            for (int b = 0; b < 3; ++b) { vir[a * 3 + b] += d[a] * Fi[b]; }
        }
    }
}

}  // namespace nonbonded
}  // namespace psiqmd::pimd::generalff
