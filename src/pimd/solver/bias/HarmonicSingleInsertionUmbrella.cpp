// Single-insertion convention from opendf 5cb1cca7, common/pimd/sampling_bias.cpp.
#include "solver/bias/HarmonicSingleInsertionUmbrella.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

#include "core/types/NumericalFailure.h"

namespace psiqmd::pimd::bias {

HarmonicSingleInsertionUmbrella::HarmonicSingleInsertionUmbrella(const UmbrellaInput& window, std::size_t beads,
                                                                 Real beta, ConstView physical_mass)
    : coordinate_(window.coordinate),
      first_(window.bead.value_or(0)),
      beads_(beads),
      beta_(beta),
      center_(window.center),
      stiffness_(window.stiffness),
      inverse_mass_(physical_mass.size()),
      work_(coordinate_->capacity()),
      component_(window.bead ? 1 : beads),
      weights_(component_.size(), 1),
      frame_{Array(component_.size()), Array(component_.size())} {
    if (first_ >= beads || !(beta > 0 && std::isfinite(beta)) || physical_mass.empty()) {
        throw std::invalid_argument("invalid umbrella path or inverse temperature");
    }
    for (std::size_t i = 0; i < physical_mass.size(); ++i) {
        inverse_mass_[i] = 1 / physical_mass[i];
        if (!(inverse_mass_[i] > 0 && std::isfinite(inverse_mass_[i]))) {
            throw std::invalid_argument("invalid umbrella physical mass");
        }
    }
}

Real HarmonicSingleInsertionUmbrella::displacement(Real value) const {
    Real       delta  = value - center_;
    const Real period = coordinate_->period();
    if (period) {
        delta                = std::remainder(delta, period);
        const Real tolerance = 32 * std::numeric_limits<Real>::epsilon() * std::max(1., period);
        if (std::abs(std::abs(delta) - .5 * period) <= tolerance) {
            throw std::domain_error("ambiguous harmonic umbrella displacement at half a period");
        }
    }
    if (!std::isfinite(delta)) { throw NumericalFailure("nonfinite umbrella displacement"); }
    return delta;
}

void HarmonicSingleInsertionUmbrella::normalize() {
    // The largest shifted Boltzmann factor is 1 even when all unshifted factors underflow.
    const Real minimum = *std::min_element(component_.begin(), component_.end());
    Real       sum     = 0;
    for (std::size_t s = 0; s < weights_.size(); ++s) {
        weights_[s] = std::exp(-beta_ * (component_[s] - minimum));
        sum += weights_[s];
    }
    frame_.energy         = minimum + std::log(Real(weights_.size()) / sum) / beta_;
    frame_.component_mean = 0;
    frame_.entropy        = 0;
    frame_.max_weight     = 0;
    Real squared          = 0;
    for (std::size_t s = 0; s < weights_.size(); ++s) {
        auto& weight = weights_[s];
        weight /= sum;
        squared += weight * weight;
        frame_.component_mean += weight * component_[s];
        if (weight > 0) { frame_.entropy -= weight * std::log(weight); }
        frame_.max_weight = std::max(frame_.max_weight, weight);
    }
    frame_.effective_beads = 1 / squared;
    if (!std::isfinite(frame_.energy) || !std::isfinite(frame_.component_mean)) {
        throw NumericalFailure("nonfinite umbrella energy");
    }
}

void HarmonicSingleInsertionUmbrella::apply(ConstView position, ConstView cell, ConstView gradient, View sampling) {
    const auto d    = inverse_mass_.size();
    const auto size = checked_product(beads_, d);
    if (position.size() != size || gradient.size() != size || sampling.size() != size) {
        throw std::invalid_argument("umbrella expects full bead-major paths");
    }
    if (!geometry_ || !std::equal(cell.begin(), cell.end(), cell_.begin(), cell_.end())) {
        geometry_.emplace(cell);
        cell_.assign(cell.begin(), cell.end());
    }

    for (std::size_t s = 0; s < component_.size(); ++s) {
        coordinate_->evaluate(position.subspan((first_ + s) * d, d), *geometry_, work_);
        frame_.coordinate[s] = work_.value();
        const Real delta     = displacement(work_.value());
        component_[s]        = .5 * stiffness_ * delta * delta;
        if (!std::isfinite(component_[s])) { throw NumericalFailure("nonfinite umbrella component"); }
    }
    normalize();

    // Reuse one sparse Jacobian. The fixed insertion already has its derivatives in work_.
    frame_.affine = 0;
    for (std::size_t s = 0; s < component_.size(); ++s) {
        const auto offset = (first_ + s) * d;
        if (component_.size() > 1) { coordinate_->evaluate(position.subspan(offset, d), *geometry_, work_); }
        const Real scale = weights_[s] * stiffness_ * displacement(frame_.coordinate[s]);
        frame_.affine += scale * work_.affine();
        Real projection = 0;
        for (const auto& entry : work_.entries()) {
            const auto k = offset + entry.index;
            projection -= entry.derivative * inverse_mass_[entry.index] * gradient[k];
            // Transform::project_gradient averages the raw buffer over all beads.
            sampling[k] += beads_ * scale * entry.derivative;
            if (!std::isfinite(sampling[k])) { throw NumericalFailure("nonfinite umbrella gradient"); }
        }
        if (!std::isfinite(projection) || !std::isfinite(frame_.affine)) {
            throw NumericalFailure("nonfinite umbrella projection or affine derivative");
        }
        frame_.projection[s] = projection;
    }
}
}  // namespace psiqmd::pimd::bias
