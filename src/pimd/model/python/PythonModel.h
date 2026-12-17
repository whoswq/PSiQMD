#pragma once

/**
 * @file PythonModel.h
 * @brief Construct a rank-local Python force field or fixed-cell OpenMM model in atomic units.
 */

#include <memory>

#include "core/evaluation/AbstractModel.h"

namespace psiqmd::pimd {

class PythonRuntime;

/// Keep one interpreter alive across sequential models or construction retries.
/// A single model acquires its own handle automatically. Use the calling thread throughout.
std::shared_ptr<PythonRuntime> acquire_python_runtime();

/// Select BOpyff, NPTpyff or pyopenmm from the model section.
std::unique_ptr<AbstractModel> create_python_model(const input::Json& section);

}  // namespace psiqmd::pimd
