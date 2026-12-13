// Read a molecular PES selector and bind the corresponding system and potential factories.
#pragma once

#include "core/evaluation/model.h"

namespace psiqmd::pimd {

ModelDefinition read_smallmol(const input::Json& section);

}  // namespace psiqmd::pimd
