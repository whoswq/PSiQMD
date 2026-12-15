#pragma once

/**
 * @file LennardJonesGemd.h
 * @brief Two-cell LJ potential with a shared Cartesian array and one transfer coordinate per site.
 */

#include <array>

#include "core/math/Matrix3.h"
#include "core/types/array.h"
#include "model/support/neighbor_list.h"

namespace psiqmd::pimd {

/// Physical parameters in atomic units. The transfer coordinate Xi is dimensionless.
struct GemdParameters {
    Real epsilon;                 ///< LJ well depth in hartree
    Real sigma;                   ///< LJ zero crossing in bohr
    Real soft_cutoff;             ///< Start of the cubic switch, bohr
    Real r_cutoff;                ///< Outer cutoff in bohr
    Real ghost_cutoff;            ///< Constant continuation below this radius, bohr
    Real xi_barrier_height;       ///< Transfer barrier in hartree
    Real xi_barrier_steepness;    ///< Inverse barrier width
    Real xi_wall_k;               ///< Harmonic wall coefficient outside [0,1], hartree
    bool tail_correction = true;  ///< Include the switched attractive tail in each cell
};

/// The Cartesian gradients sum both cells. The virial of each cell is its own
/// contribution to the derivative under a common left strain of cells and sites.
struct GemdResult {
    Real                   energy;       ///< Hartree, including transfer barriers and walls
    Array                  gradient;     ///< [N,3] dU/dR in hartree/bohr
    Array                  xi_gradient;  ///< [N] dU/dXi in hartree
    std::array<Matrix3, 2> virial;       ///< [cell,3,3] row-major affine derivatives in hartree
};

/// The site weights are Xi in box 1 and 1-Xi in box 2. This is a two-cell
/// potential for GEMD callers, independent of the single-cell MD interface.
class LennardJonesGemd {
   public:
    explicit LennardJonesGemd(const GemdParameters& params);

    /// Borrow positions [N,3] and cells in bohr and Xi [N] for this call.
    /// Inputs must not refer to the preceding result. At Xi=0 or Xi=1 the
    /// returned derivative is from the inner barrier, not the outer wall.
    /// The model owns the result until the next call, including a failed call.
    const GemdResult& evaluate(ConstView position, ConstView xi, const Matrix3& box1, const Matrix3& box2);

   private:
    void accumulate(int index, ConstView position, ConstView xi, const PeriodicCell& box);

    GemdParameters              params_;
    Real                        tail_coefficient_;  ///< Tail energy times volume per squared effective site count
    std::array<NeighborList, 2> lists_;
    GemdResult                  result_{};
};

}  // namespace psiqmd::pimd
