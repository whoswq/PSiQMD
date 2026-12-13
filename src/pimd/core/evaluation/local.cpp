#include "core/evaluation/local.h"

#include <cmath>
#include <functional>
#include <iterator>
#include <stdexcept>
#include <string>

namespace psiqmd::pimd {
namespace {

void validate_layout(const EvaluationLayout& layout) {
    if (!layout.dimension || !layout.ndof || layout.ndof % layout.dimension) {
        throw std::invalid_argument("evaluation requires positive dimension d and positive ndof divisible by d");
    }
    if (layout.request.cell_derivative && !layout.has_cell) {
        throw std::invalid_argument("cell_derivative requires an explicit cell");
    }
}

EvaluateConfiguration bind_evaluation(const Potential& potential, const EvaluationLayout& layout, bool distributed) {
    if (!potential.evaluate) { throw std::invalid_argument("missing potential evaluation function"); }
    const auto& caps = potential.capabilities;
    if (caps.max_derivative_order < 0) { throw std::invalid_argument("negative max_derivative_order"); }
    if (layout.request.gradient && caps.max_derivative_order < 1) {
        throw std::invalid_argument("potential lacks the requested gradient");
    }
    if (layout.request.hessian && caps.max_derivative_order < 2) {
        throw std::invalid_argument("potential lacks the requested Hessian");
    }
    if (layout.has_cell && !caps.explicit_cell) {
        throw std::invalid_argument("potential does not support an explicit cell");
    }
    if (layout.request.virial && !caps.virial) {
        throw std::invalid_argument("potential lacks the requested virial (affine strain derivative)");
    }
    if (layout.request.cell_derivative && !caps.cell_derivative) {
        throw std::invalid_argument("potential lacks the requested explicit cell_derivative");
    }
    if (distributed && !caps.independent_ranks) {
        throw std::invalid_argument("potential cannot evaluate independently on multiple ranks");
    }
    if (!potential.bind) { return potential.evaluate; }
    auto evaluate = potential.bind(layout);
    if (!evaluate) { throw std::invalid_argument("missing bound potential evaluation function"); }
    return evaluate;
}

void require_size(ConstView view, std::size_t expected, const char* name) {
    if (view.size() != expected) {
        throw std::invalid_argument(std::string(name) + " has " + std::to_string(view.size()) + " elements, expected " +
                                    std::to_string(expected));
    }
    if (expected && !view.data()) { throw std::invalid_argument(std::string(name) + " has null storage"); }
}

bool overlaps(ConstView a, ConstView b) {
    // std::less gives a total order even for pointers into unrelated arrays.
    const std::less<const Real*> before;
    return !a.empty() && !b.empty() && before(a.begin(), b.end()) && before(b.begin(), a.end());
}

void require_finite(ConstView view, const char* name) {
    for (Real value : view) {
        if (!std::isfinite(value)) { throw std::domain_error(std::string("nonfinite evaluation ") + name); }
    }
}

}  // namespace

EvaluationSizes::EvaluationSizes(const EvaluationLayout& layout, std::size_t beads) {
    validate_layout(layout);
    const auto& request = layout.request;
    const auto  tensor  = layout.has_cell || request.virial ? checked_product(layout.dimension, layout.dimension) : 0;
    position            = checked_product(beads, layout.ndof);
    cell                = layout.has_cell ? tensor : 0;
    energy              = beads;
    gradient            = request.gradient ? position : 0;
    hessian             = request.hessian ? checked_product(position, layout.ndof) : 0;
    virial              = request.virial ? checked_product(beads, tensor) : 0;
    cell_derivative     = request.cell_derivative ? checked_product(beads, tensor) : 0;
}

EvaluationBuffers::EvaluationBuffers(const EvaluationSizes& n)
    : energy(n.energy),
      gradient(n.gradient),
      hessian(n.hessian),
      virial(n.virial),
      cell_derivative(n.cell_derivative) {}

void validate_potential(const Potential& potential, const EvaluationLayout& layout, bool distributed) {
    validate_layout(layout);
    bind_evaluation(potential, layout, distributed);
}

void validate_storage(const EvaluationSizes& n, ConstView position, ConstView cell, ResultsView results) {
    require_size(position, n.position, "position");
    require_size(cell, n.cell, "cell");
    require_size(results.energy, n.energy, "energy");
    require_size(results.gradient, n.gradient, "gradient");
    require_size(results.hessian, n.hessian, "hessian");
    require_size(results.virial, n.virial, "virial");
    require_size(results.cell_derivative, n.cell_derivative, "cell_derivative");

    const ConstView outputs[] = {results.energy, results.gradient, results.hessian, results.virial,
                                 results.cell_derivative};
    for (std::size_t i = 0; i < std::size(outputs); ++i) {
        if (overlaps(outputs[i], position) || overlaps(outputs[i], cell)) {
            throw std::invalid_argument("evaluation output overlaps an input");
        }
        for (std::size_t j = 0; j < i; ++j) {
            if (overlaps(outputs[i], outputs[j])) { throw std::invalid_argument("evaluation outputs overlap"); }
        }
    }
}

void validate_inputs(ConstView position, ConstView cell) {
    require_finite(position, "position");
    require_finite(cell, "cell");
}

LocalEvaluator::LocalEvaluator(const Potential& potential, const EvaluationLayout& layout, std::size_t beads,
                               bool distributed)
    : sizes_(layout, beads),
      ndof_(layout.ndof),
      gradient_width_(beads ? sizes_.gradient / beads : 0),
      hessian_width_(beads ? sizes_.hessian / beads : 0),
      virial_width_(beads ? sizes_.virial / beads : 0),
      derivative_width_(beads ? sizes_.cell_derivative / beads : 0) {
    evaluate_ = bind_evaluation(potential, layout, distributed);
}

void LocalEvaluator::evaluate(ConstView position, ConstView cell, ResultsView results) const {
    validate_storage(sizes_, position, cell, results);
    validate_inputs(position, cell);
    evaluate_validated(position, cell, results);
}

void LocalEvaluator::evaluate_validated(ConstView position, ConstView cell, ResultsView results) const {
    for (std::size_t i = 0; i < sizes_.energy; ++i) {
        evaluate_({position.subspan(i * ndof_, ndof_), cell},
                  {results.energy[i], results.gradient.subspan(i * gradient_width_, gradient_width_),
                   results.hessian.subspan(i * hessian_width_, hessian_width_),
                   results.virial.subspan(i * virial_width_, virial_width_),
                   results.cell_derivative.subspan(i * derivative_width_, derivative_width_)});
    }

    // Check the partition before its results can be published or gathered.
    require_finite(results.energy, "energy");
    require_finite(results.gradient, "gradient");
    require_finite(results.hessian, "hessian");
    require_finite(results.virial, "virial");
    require_finite(results.cell_derivative, "cell_derivative");
}

}  // namespace psiqmd::pimd
