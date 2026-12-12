// PIMD startup protocol and root-only output.
#pragma once

#include <chrono>
#include <optional>
#include <string>

#include "core/parallel/runtime.h"

namespace psiqmd::pimd {

// Process-local options. Only WORLD rank zero accesses the filesystem.
struct Options {
    std::string                input;
    std::string                directory;
    std::optional<std::string> mode;
    bool                       overwrite;
    bool                       verbose;
    bool                       timing;
};

// All WORLD ranks enter with an active session and return the same status for
// recoverable setup and output errors. A successful return completes setup only.
bool initialize(const MpiSession& session, const Options& options, std::chrono::steady_clock::time_point start);

}  // namespace psiqmd::pimd
