#include "core/evaluation/Evaluation.h"

#include <algorithm>
#include <cmath>
#include <functional>
#include <iterator>
#include <stdexcept>
#include <string>

#include "core/types/NumericalFailure.h"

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
        if (!std::isfinite(value)) { throw NumericalFailure(std::string("nonfinite evaluation ") + name); }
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

void validate_potential(AbstractModel& model, const EvaluationLayout& layout, bool distributed) {
    validate_layout(layout);
    const auto caps = model.capabilities();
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
    model.validate_layout(layout);
}

static void validate_storage(const EvaluationSizes& n, ConstView position, ConstView cell, ResultsView results) {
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

Evaluation::Evaluation(AbstractModel& model, const EvaluationLayout& layout, std::size_t beads, bool distributed)
    : model_(model), layout_(layout), sizes_(layout, beads), width_(layout, 1), batch_size_(model.batch_size()) {
    validate_potential(model, layout, distributed);
}

// A failed request prevents reuse until the solver completes a coordinated cache reset.
void Evaluation::begin_request() const {
    if (!failed_) { return; }
    if (*failed_) { throw std::logic_error("cannot reuse a failed evaluation"); }
    *failed_ = true;
}

void Evaluation::bind(ConstView position, ConstView cell, ResultsView output) {
    begin_request();
    validate_storage(sizes_, position, cell, output);
    bound_ = Arrays{position, cell, output};
    if (failed_) { *failed_ = false; }
}

void Evaluation::validate_cell() const {
    begin_request();
    model_.validate_cell(bound_.value().cell);
    if (failed_) { *failed_ = false; }
}

void Evaluation::evaluate() const {
    begin_request();
    run(bound_.value(), false);
}

void Evaluation::evaluate(ConstView position, ConstView cell, ResultsView output) const {
    begin_request();
    validate_storage(sizes_, position, cell, output);
    run({position, cell, output}, true);
}

void Evaluation::run(const Arrays& arrays, bool checked) const {
    // Reject a bad bead before any evaluation. Bound single-bead requests
    // rely on scheduled state checks unless numerical recovery is enabled.
    const bool check_values = checked || sizes_.energy > 1 || check_each_request_;
    if (check_values) {
        require_finite(arrays.position, "position");
        require_finite(arrays.cell, "cell");
    }
    if (distribution_) {
        distribution_->dispatch(arrays);
    } else {
        evaluate_beads(arrays);
        if (check_values) { check_results(arrays.output); }
    }
    if (failed_) { *failed_ = false; }
}

void Evaluation::evaluate_beads(const Arrays& arrays, std::size_t first) const {
    const auto& [position, cell, results] = arrays;
    if (batch_size_) {
        // The views here already describe this rank's slice. Only scalar cache keys
        // use the global offset. A rank with no beads still participates in the gather.
        for (std::size_t i = 0; i < results.energy.size();) {
            const auto count = std::min(batch_size_, results.energy.size() - i);
            const auto chunk = [i, count](View values, std::size_t width) {
                return width ? values.subspan(i * width, count * width) : View{};
            };
            model_.evaluate_batch(position.subspan(i * width_.position, count * width_.position), cell,
                                  {results.energy.subspan(i, count), chunk(results.gradient, width_.gradient),
                                   chunk(results.hessian, width_.hessian), chunk(results.virial, width_.virial),
                                   chunk(results.cell_derivative, width_.cell_derivative)});
            i += count;
        }
        return;
    }
    for (std::size_t i = 0; i < results.energy.size(); ++i) {
        const auto key =
            layout_.cache == CacheUse::shared ? 0 : 3 * (first + i) + static_cast<std::size_t>(layout_.cache);
        model_.evaluate({position.subspan(i * width_.position, width_.position), cell, key, first + i, layout_.cache},
                        {results.energy[i], results.gradient.subspan(i * width_.gradient, width_.gradient),
                         results.hessian.subspan(i * width_.hessian, width_.hessian),
                         results.virial.subspan(i * width_.virial, width_.virial),
                         results.cell_derivative.subspan(i * width_.cell_derivative, width_.cell_derivative)});
    }
}

void Evaluation::check_results(ResultsView results) {
    require_finite(results.energy, "energy");
    require_finite(results.gradient, "gradient");
    require_finite(results.hessian, "hessian");
    require_finite(results.virial, "virial");
    require_finite(results.cell_derivative, "cell_derivative");
}

}  // namespace psiqmd::pimd
