// Create one model for a named JSON type and resolve its physical system.
#pragma once

#include <memory>

#include "core/evaluation/AbstractModel.h"

namespace psiqmd::pimd {

std::unique_ptr<AbstractModel> create_model(const input::Json& section);
System                         read_model_system(const input::Json& section, const AbstractModel& model);

}  // namespace psiqmd::pimd
