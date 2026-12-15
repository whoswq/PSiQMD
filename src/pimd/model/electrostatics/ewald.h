// Direct reciprocal Ewald evaluation with a per-context wave vector cache.
#pragma once

#include <complex>
#include <vector>

#include "core/math/Vector3.h"
#include "types.h"

namespace psiqmd::pimd::electrostatics {

// Sum factor * |rho(k)|^2 for rho(k) = sum_i q_i exp(i k.r_i), then add self energy.
// Each instance owns the mutable cache for one force-field evaluation context.
// No background, surface or zero-mode term is added. Exclusions are model-owned.
class DirectEwald {
   public:
    // Check the cubic reciprocal range before allocating one mode per conjugate pair.
    static std::size_t mode_count(int kmax);

    // Borrow the current result until the next evaluation. Optional dU/dq includes self energy.
    const ReciprocalResult& evaluate(SitesView sites, const Cell& cell, const EwaldConfig& config,
                                     bool charge_derivatives = false, DirectExecution execution = {});

   private:
    // One representative of a conjugate pair of reciprocal modes.
    struct Mode {
        Vector3 k;       // Cartesian wave vector in bohr^-1
        Real    factor;  // energy weight including both signs of k, in Hartree/e^2
        Real    outer;   // coefficient of k_a k_b in the virial, in bohr^2
    };

    void weight_moments(int pitch, int stride);
    void factored_sum(SitesView sites, DirectExecution execution);
    void direct_sum(SitesView sites, bool charge_derivatives, DirectExecution execution);
    void configure(const Cell& cell, const EwaldConfig& config);

    // Cache keyed by cell and Ewald parameters.
    std::vector<Mode>               modes_;    // one entry per retained +/-k pair
    std::vector<std::complex<Real>> density_;  // [modes] structure factors in units of e
    Matrix3                         reciprocal_{};
    Array            harmonics_;  ///< [site block, 6, width, lane] real harmonics and angular derivatives
    Array            packed_;     ///< Charged X[width,N], Y[pitch,N], Z[N,stride] for padded panels
    Array            moments_;    ///< [width,pitch,stride] charge moments in the real product basis
    Array            field_;      ///< Same layout as moments_, half the energy derivative w.r.t. moments
    ReciprocalResult result_;
    Cell             cell_{};
    EwaldConfig      config_{};
    bool             initialized_ = false;
};

}  // namespace psiqmd::pimd::electrostatics
