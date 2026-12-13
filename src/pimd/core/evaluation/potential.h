// Model boundary for a single physical configuration. No MPI, trajectory or method state.
#pragma once

#include <functional>
#include <memory>
#include <utility>

#include "core/types/array.h"

namespace psiqmd::pimd {

// Aggregate the requirements of the action and estimators before allocating storage.
struct Derivatives {
    bool gradient        = false;
    bool hessian         = false;
    bool virial          = false;
    bool cell_derivative = false;
};

struct EvaluationLayout {
    std::size_t ndof;
    std::size_t dimension;
    bool        has_cell;
    Derivatives request;
};

// Atomic units. D Cartesian coordinates, d spatial dimensions. Borrowed for one call.
struct ConfigurationView {
    ConstView position;  // [D] bohr, particle then component
    ConstView cell;      // [d,d] bohr, row-major with lattice vectors in columns, or empty
};

// Overwrite energy and each nonempty, disjoint row-major output. Never retain views.
// If evaluation throws, the caller must discard all outputs of the request.
struct PotentialResult {
    Real& energy;           // U, hartree
    View  gradient;         // [D] positive dU/dR, hartree/bohr
    View  hessian;          // [D,D] second Cartesian derivatives, hartree/bohr^2
    View  virial;           // [d,d] affine strain derivative, hartree
    View  cell_derivative;  // [d,d] explicit dU/dh at fixed R, hartree/bohr
};

struct PotentialCapabilities {
    int  max_derivative_order = 0;
    bool explicit_cell        = false;
    bool virial               = false;
    bool cell_derivative      = false;
    bool independent_ranks    = true;
};

using EvaluateConfiguration = std::function<void(ConfigurationView, PotentialResult)>;

// One dynamic dispatch per configuration. Copies of a binding share its private resources.
struct Potential {
    PotentialCapabilities capabilities;
    EvaluateConfiguration evaluate;
    // Optional specialization for a fixed, validated layout. Direct callers use evaluate.
    std::function<EvaluateConfiguration(const EvaluationLayout&)> bind = {};
};

template <class Model>
Potential bind_potential(Model model) {
    auto owner = std::make_shared<Model>(std::move(model));
    return {owner->capabilities(),
            [owner](ConfigurationView input, PotentialResult output) { owner->evaluate(input, output); }};
}

}  // namespace psiqmd::pimd
