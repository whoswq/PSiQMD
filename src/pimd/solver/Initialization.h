// Cartesian starting data and optional per-trajectory file source, shared across methods.
#pragma once

#include "core/control/Schedule.h"
#include "core/evaluation/AbstractModel.h"

namespace psiqmd::pimd {

// Use either an explicit Cartesian configuration or a source file, with optional momentum replacement.
struct Initialization {
    std::optional<InitialConfiguration> initial;
    std::string                         restart_file;
    bool                                read_momentum = true;
    bool                                restore_rng   = false;
    std::optional<Real>                 thermal_energy;   // k_B T in hartree for Maxwell sampling
    Array                               import_momentum;  // [D] explicit replacement in atomic units
};

// Fill fresh options. The optional model supplies reference coordinates only during parsing.
void     read_start(const input::Json& root, Initialization& options, const System& system, const AbstractModel* model,
                    std::optional<Real> bath_temperature);
Schedule read_schedule(const input::Json& control, const input::Json& output);
}  // namespace psiqmd::pimd
