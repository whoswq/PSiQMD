#pragma once

/**
 * @file ModelFactory.h
 * @brief Construct a rank-local potential and resolve its physical system for MD and PIMD.
 *
 * Startup passes the JSON `model` and `system` sections separately. The solver
 * receives the validated system in atomic units and in the model's atom order.
 */

#include <memory>
#include <string>

#include "core/evaluation/AbstractModel.h"
#include "core/io/input.h"
#include "core/state/System.h"

namespace psiqmd::pimd {

/// Workspace settings supplied by startup to keep file-based drivers on separate ranks independent.
struct ModelContext {
    std::string directory = ".";  ///< Run output directory containing the driver workspaces.
    int         rank      = 0;    ///< Zero-based MPI WORLD rank, or zero for a serial run.
};

/// Create the potential selected by `model.type` in the JSON `model` section.
/// The caller owns the model and must keep it alive while a solver borrows it.
/// @throws std::invalid_argument if the model type is unknown or its backend is disabled.
std::unique_ptr<AbstractModel> create_model(const input::Json& section, const ModelContext& context = {});

/// Resolve the JSON `system` section and validate it against the model.
/// The returned system owns its masses and topology. Isotope overrides apply only to this copy.
/// @throws std::invalid_argument if a supplied `system.reader` differs from `model.type`.
System read_model_system(const input::Json& section, const AbstractModel& model);

}  // namespace psiqmd::pimd
