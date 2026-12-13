// Cartesian preparation options shared by single-bead and path input readers.
#pragma once

#include "core/io/input.h"
#include "core/io/restart.h"

namespace psiqmd::pimd {

struct Initialization {
    std::optional<InitialConfiguration> initial;
    RestartInput                        restart;
    std::optional<Real>                 thermal_energy;   // k_B T in hartree for Maxwell sampling
    Array                               import_momentum;  // [D] atomic momentum to use instead of the imported one
};

void read_start(const input::Json& root, Initialization& options, const System& system,
                const std::function<Array()>& reference, std::optional<Real> bath_temperature);
// Apply the method-specific frame policy before validating the resulting schedule.
Schedule read_schedule(const input::Json& control, const input::Json& output);

}  // namespace psiqmd::pimd
