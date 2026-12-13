// Resolve names and merge physical requirements before allocating a trajectory.
// The caller supplies registries for one method family. No global mutable registry.
#pragma once

#include "core/evaluation/local.h"
#include "core/io/input.h"

namespace psiqmd::pimd {

// Only static system data and parsed model parameters reach a potential factory.
using PotentialFactory  = std::function<Potential(const System&, const std::map<std::string, Real>&)>;
using PotentialRegistry = std::map<std::string, PotentialFactory>;

using SpeciesRegistry = std::map<std::string, std::function<Potential(Species, const System&)>>;

inline Potential make_potential(const System& system, const ModelInput& model, const PotentialRegistry& registry,
                                const SpeciesRegistry& molecular = {}) {
    system.validate();
    if (model.species) {
        const auto factory = molecular.find(model.type);
        if (factory == molecular.end() || !factory->second || !model.parameters.empty()) {
            throw std::invalid_argument("unsupported molecular model.type or parameters " + model.type);
        }
        return factory->second(*model.species, system);
    }
    const auto found = registry.find(model.type);
    if (found == registry.end() || !found->second) { throw std::invalid_argument("unknown model.type " + model.type); }
    return found->second(system, model.parameters);
}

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
