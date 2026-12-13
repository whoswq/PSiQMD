// Model selection for input preparation and checkpoint decoding.
#pragma once

#include "core/evaluation/model.h"

namespace psiqmd::pimd {

const ModelRegistry& registered_models();
ModelDefinition      read_model(const input::Json& section, const ModelRegistry& models = registered_models());
// Declarative inputs can describe an unbound scalar model before a factory is provided.
ModelDefinition read_model_definition(const input::Json& section);
System          read_model_system(const input::Json& section, const ModelDefinition& model);

}  // namespace psiqmd::pimd
