// A model reader normalizes its own parameters without creating a live force field.
// Factories capture typed parameters by value and never retain the input document.
#pragma once

#include <map>

#include "core/evaluation/potential.h"
#include "core/io/input.h"

namespace psiqmd::pimd {

struct ModelDefinition {
    input::Json                             parameters;  // Complete canonical model section in atomic units
    std::function<Potential(const System&)> make_potential;
    // Optional providers. Import defaults to exact equality of normalized parameters.
    std::function<System()>                 default_system;
    std::function<Array()>                  reference_position;
    std::function<bool(const input::Json&)> accepts_import;
};

using ModelReader   = ModelDefinition (*)(const input::Json& section);
using ModelRegistry = std::map<std::string, ModelReader>;

}  // namespace psiqmd::pimd
