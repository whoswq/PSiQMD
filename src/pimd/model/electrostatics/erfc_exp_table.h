// Tabulated real-space Ewald functions for the pair kernels.
#pragma once

#include <cmath>
#include <cstddef>
#include <vector>

#include "core/math/constants.h"
#include "core/types/scalar.h"

namespace psiqmd::pimd {

// Interpolate erfc(alpha*r) and exp(-alpha^2*r^2) on [0, r_cut] using cubic
// Hermite polynomials. A grid in r keeps both node derivatives finite at zero.
// Each interval stores four coefficients per function for Horner evaluation.
class ErfcExpTable {
   public:
    // Rebuild with positive r_cut and n_intervals. Use the caller's length unit
    // for r and r_cut and its inverse for alpha.
    void build(const Real alpha, const Real r_cut, const int n_intervals = 1024) {
        const Real two_alpha_over_sqrtpi = 2.0 * alpha / std::sqrt(psiqmd::pimd::units::pi);
        const Real alpha2                = alpha * alpha;
        alpha_                           = alpha;
        r_cut_                           = r_cut;
        n_                               = n_intervals;
        h_                               = r_cut / static_cast<Real>(n_);
        inv_h_                           = 1.0 / h_;
        coeff_.assign(static_cast<std::size_t>(n_) * 8u, 0.0);
        for (int i = 0; i < n_; ++i) {
            const Real r0 = static_cast<Real>(i) * h_;
            const Real r1 = static_cast<Real>(i + 1) * h_;
            // erfc(alpha r) and its r-derivative; exp(-alpha^2 r^2) and its derivative.
            const Real ef0 = std::erfc(alpha * r0);
            const Real ef1 = std::erfc(alpha * r1);
            const Real ed0 = -two_alpha_over_sqrtpi * std::exp(-alpha2 * r0 * r0);
            const Real ed1 = -two_alpha_over_sqrtpi * std::exp(-alpha2 * r1 * r1);
            const Real xf0 = std::exp(-alpha2 * r0 * r0);
            const Real xf1 = std::exp(-alpha2 * r1 * r1);
            const Real xd0 = -2.0 * alpha2 * r0 * xf0;
            const Real xd1 = -2.0 * alpha2 * r1 * xf1;
            Real*      c   = &coeff_[static_cast<std::size_t>(i) * 8u];
            hermite_coeffs(ef0, ef1, ed0, ed1, h_, c);
            hermite_coeffs(xf0, xf1, xd0, xd1, h_, c + 4);
        }
    }

    // Cache lookup and direct coefficient access for vectorized pair loops.
    bool matches(const Real alpha, const Real r_cut) const {
        return n_ > 0 && std::abs(alpha_ - alpha) < 1e-15 && std::abs(r_cut_ - r_cut) < 1e-15;
    }
    bool valid() const { return n_ > 0; }
    // Borrowed storage remains valid until the next build or destruction.
    const Real* coeff() const { return coeff_.data(); }
    Real        inv_h() const { return inv_h_; }
    int         n() const { return n_; }

    // Evaluate erfc(alpha*r) and exp(-alpha^2 r^2) at r in [0, r_cut].
    inline void eval(const Real r, Real& erfc_out, Real& exp_out) const {
        Real t   = r * inv_h_;
        int  idx = static_cast<int>(t);
        if (idx < 0) { idx = 0; }
        if (idx >= n_) { idx = n_ - 1; }
        t -= static_cast<Real>(idx);
        const Real* c = &coeff_[static_cast<std::size_t>(idx) * 8u];
        erfc_out      = ((c[3] * t + c[2]) * t + c[1]) * t + c[0];
        exp_out       = ((c[7] * t + c[6]) * t + c[5]) * t + c[4];
    }

   private:
    static void hermite_coeffs(const Real f0, const Real f1, const Real d0, const Real d1, const Real h, Real* c) {
        // Cubic Hermite on s in [0,1] with node values f0,f1 and r-derivatives d0,d1.
        const Real delta = f1 - f0;
        c[0]             = f0;
        c[1]             = d0 * h;
        c[2]             = 3.0 * delta - (2.0 * d0 + d1) * h;
        c[3]             = -2.0 * delta + (d0 + d1) * h;
    }

    // Uniform grid and interpolation data.
    std::vector<Real> coeff_;        // [8 * n_] erfc coefficients followed by exp in each interval
    Real              alpha_ = 0.0;  // inverse length
    Real              r_cut_ = 0.0;  // cutoff distance
    Real              h_     = 0.0;  // grid spacing
    Real              inv_h_ = 0.0;  // inverse grid spacing
    int               n_     = 0;    // number of intervals
};

}  // namespace psiqmd::pimd
