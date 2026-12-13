// PIMD startup protocol and group-leader execution.
#pragma once

#include <chrono>
#include <optional>
#include <string>

#include "core/control/calculation.h"
#include "core/parallel/runtime.h"

namespace psiqmd::pimd {

// Process-local options. WORLD rank zero reads input and owns the startup log.
struct Options {
    std::string                input;
    std::string                directory;
    std::optional<std::string> mode;
    bool                       overwrite;
    bool                       verbose;
    bool                       timing;
};

// All WORLD ranks enter with an active session and return the same status for
// recoverable setup and output errors. Structured solver inputs also run trajectories.
bool initialize(const MpiSession& session, const Options& options, std::chrono::steady_clock::time_point start,
                PrepareCalculation prepare);

}  // namespace psiqmd::pimd
