#include "LennardJonesModel.h"

#include <algorithm>
#include <stdexcept>

#include "core/math/constants.h"

namespace psiqmd::pimd::pair {

// The omitted attractive integral includes the switching interval. With
// x = width/start its numerator is x + x/(1+x) - 2 log(1+x), of order x^3.
// Expand after dividing by x^3 to preserve the narrow-width limit of 1/3.
Real switched_tail(Real n, Real epsilon, Real sigma, Real start, Real cutoff) {
    const Real x = (cutoff - start) / start;
    Real       integral;
    if (x < 0.25) {
        Real sum = 0;
        for (int k = 28; k >= 0; --k) { sum = (k + 1.) / (k + 3.) - x * sum; }
        integral = sum / (start * start * start);
    } else {
        const Real width = cutoff - start;
        integral         = (x + width / cutoff - 2 * std::log1p(x)) / (width * width * width);
    }
    const Real sigma3 = sigma * sigma * sigma;
    return -8 * units::pi * n * n * epsilon * sigma3 * sigma3 * integral;
}


LennardJones::LennardJones(const input::Json& section, Parameters& params) {
    params.read_sites(section, default_mass);
    input::fields(section, "model",
                  {"type", "natom", "mass", "cell", "density", "neighbor_skin", "epsilon", "sigma", "r_cutoff",
                   "soft_cutoff", "hard_cutoff", "hard_cutoff_include_repulsive_tail", "tail_correction"});
    using input::Json;
    using units::Quantity;
    epsilon_         = input::quantity(section.value("epsilon", Json(1)), "model.epsilon", Quantity::energy);
    const Real sigma = input::quantity(section.value("sigma", Json(1)), "model.sigma", Quantity::length);
    sigma2_          = sigma * sigma;
    if (!(sigma2_ > 0 && std::isfinite(sigma2_))) {
        throw std::invalid_argument("unrepresentable squared model.sigma");
    }

    params.cutoff        = input::quantity(section.value("r_cutoff", Json(3)), "model.r_cutoff", Quantity::length);
    const bool hard      = section.value("hard_cutoff", false);
    const bool repulsive = section.value("hard_cutoff_include_repulsive_tail", true);
    const Real soft = input::quantity(section.value("soft_cutoff", Json(2.75)), "model.soft_cutoff", Quantity::length);
    if (!hard && !(soft < params.cutoff)) {
        throw std::invalid_argument("model.soft_cutoff must be shorter than r_cutoff for switched LJ");
    }
    start_  = hard ? params.cutoff : soft;
    start2_ = start_ * start_;
    width_  = params.cutoff - start_;

    if (section.value("tail_correction", true)) {
        if (hard) {
            params.tail = hard_tail(params.count, epsilon_, sigma, params.cutoff, repulsive);
        } else {
            params.tail.energy = switched_tail(params.count, epsilon_, sigma, start_, params.cutoff);
        }
    }
    params.prepare(section, std::clamp(0.5 * (params.cutoff - soft) + 0.1, 0.25, 1.));
    auto& metadata          = params.metadata;
    metadata["epsilon"]     = epsilon_;
    metadata["sigma"]       = sigma;
    metadata["hard_cutoff"] = hard;
    if (hard) {
        metadata["hard_cutoff_include_repulsive_tail"] = repulsive;
    } else {
        metadata["soft_cutoff"] = start_;
    }
}

}  // namespace psiqmd::pimd::pair
