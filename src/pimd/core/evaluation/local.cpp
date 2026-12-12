#include "core/evaluation/local.h"

#include <cmath>
#include <functional>
#include <iterator>
#include <stdexcept>
#include <string>
#include <utility>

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

void validate_capabilities(const Potential& potential, const EvaluationLayout& layout, bool distributed) {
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
}

void require_size(ConstView view, std::size_t expected, const char* name) {
    if (view.size() != expected) {
        throw std::invalid_argument(std::string(name) + " has " + std::to_string(view.size()) + " elements, expected " +
                                    std::to_string(expected));
    }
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
    validate_capabilities(potential, layout, distributed);
}

void validate_buffers(const EvaluationSizes& n, ConstView position, ConstView cell, ResultsView results) {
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
    require_finite(position, "position");
    require_finite(cell, "cell");
}

LocalEvaluator::LocalEvaluator(Potential potential, const EvaluationLayout& layout, std::size_t beads, bool distributed)
    : potential_(std::move(potential)), sizes_(layout, beads), ndof_(layout.ndof) {
    validate_capabilities(potential_, layout, distributed);
}

void LocalEvaluator::evaluate(ConstView position, ConstView cell, ResultsView results) const {
    validate_buffers(sizes_, position, cell, results);
    const auto beads = sizes_.energy;
    if (!beads) { return; }

    // Empty optional fields have zero-width rows. Each model call sees just one bead.
    const MatrixView<const Real> positions(position, beads, ndof_);
    const auto rows        = [beads](View field) { return MatrixView<Real>(field, beads, field.size() / beads); };
    const auto gradients   = rows(results.gradient);
    const auto hessians    = rows(results.hessian);
    const auto virials     = rows(results.virial);
    const auto derivatives = rows(results.cell_derivative);
    for (std::size_t i = 0; i < beads; ++i) {
        potential_.evaluate({positions.row(i), cell},
                            {results.energy[i], gradients.row(i), hessians.row(i), virials.row(i), derivatives.row(i)});
    }

    // Check the partition before its results can be published or gathered.
    require_finite(results.energy, "energy");
    require_finite(results.gradient, "gradient");
    require_finite(results.hessian, "hessian");
    require_finite(results.virial, "virial");
    require_finite(results.cell_derivative, "cell_derivative");
}

}  // namespace psiqmd::pimd
