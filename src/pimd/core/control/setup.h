// Resolve names and merge physical requirements before allocating a trajectory.
// The caller supplies registries for one method family. No global mutable registry.
#pragma once

#include <map>
#include <string>

#include "core/evaluation/local.h"

namespace psiqmd::pimd {

// Use a separate table for each typed operation. Filter for the selected method,
// representation and flow during setup. An estimator may require more than the action.
template <class Function>
struct Component {
    Function    function;
    Derivatives required;
};

template <class Function>
using Registry = std::map<std::string, Component<Function>>;

template <class Function>
Function select_component(const Registry<Function>& registry, const char* field, const std::string& name,
                          Derivatives& request) {
    const auto found = registry.find(name);
    if (found == registry.end() || !found->second.function) {
        throw std::invalid_argument(std::string("unsupported ") + field + " " + name);
    }
    const auto& required = found->second.required;
    request.gradient |= required.gradient;
    request.hessian |= required.hessian;
    request.virial |= required.virial;
    request.cell_derivative |= required.cell_derivative;
    return found->second.function;
}

}  // namespace psiqmd::pimd
