#pragma once

/**
 * @file HarmonicSingleInsertionUmbrella.h
 * @brief One harmonic insertion on a closed path, evaluated on its owning trajectory leader.
 */

#include <optional>

#include "solver/bias/UmbrellaInput.h"

namespace psiqmd::pimd::bias {

/// Last force stage. Scalar arrays have one entry for fixed placement or one per bead for cyclic.
struct UmbrellaFrame {
    Array coordinate;           ///< CV values in bead order
    Array projection;           ///< Physical force projection -J M^-1 grad(U), without posterior weights
    Real  energy          = 0;  ///< Bias B in hartree, included once in the sampling potential
    Real  affine          = 0;  ///< dB/dlambda for joint exp(lambda) scaling of beads and cell
    Real  component_mean  = 0;  ///< Posterior mean of the candidate energies, hartree
    Real  effective_beads = 0;  ///< Inverse sum of squared posterior weights
    Real  entropy         = 0;  ///< Posterior entropy with natural logarithms
    Real  max_weight      = 0;  ///< Largest posterior probability
};

/**
 * For displacement d_s from the center, let B_s = kappa d_s^2/2.
 * Fixed placement uses B = B_s0. Cyclic placement uses
 * B = -log(mean_s exp(-beta B_s))/beta and posterior weights proportional to exp(-beta B_s).
 * Both use grad_s B = weight_s kappa d_s grad_s xi, with a delta weight for fixed placement.
 */
class HarmonicSingleInsertionUmbrella {
   public:
    HarmonicSingleInsertionUmbrella(const UmbrellaInput& window, std::size_t beads, Real beta, ConstView physical_mass);

    /// Add N_bead * grad(B) to the unaveraged positive sampling gradient.
    /// All three [beads,ndof] arrays must be disjoint. Discard the stage on failure.
    void apply(ConstView position, ConstView cell, ConstView gradient, View sampling);

    /// Borrow the force-stage results until the next apply call.
    const UmbrellaFrame& frame() const { return frame_; }

   private:
    Real displacement(Real value) const;
    void normalize();

    std::shared_ptr<const cv::ScalarCollectiveVariable> coordinate_;
    std::size_t                                         first_;  ///< First participating bead
    std::size_t                                         beads_;  ///< Full path size, including unselected beads
    Real                                                beta_;   ///< Inverse thermal energy in hartree^-1
    Real                                                center_;
    Real                                                stiffness_;
    Array inverse_mass_;  ///< [ndof] inverse physical masses in atomic units

    std::optional<cv::GeometryContext> geometry_;
    Array                              cell_;       ///< Last cell used for CV geometry, empty for vacuum
    cv::Workspace                      work_;       ///< One reusable sparse Jacobian
    Array                              component_;  ///< Candidate energies in hartree
    Array                              weights_;    ///< Normalized insertion probabilities
    UmbrellaFrame                      frame_;
};
}  // namespace psiqmd::pimd::bias
