// PIMD startup protocol and root-only output.
#pragma once

#include <chrono>

#include "parallel.h"
#include "parameters.h"

namespace psiqmd::pimd {

// All WORLD ranks enter with an active session and return the same status for
// recoverable setup and output errors. A successful return completes setup only.
bool initialize(const MpiSession& session, const Options& options, std::chrono::steady_clock::time_point start);

}  // namespace psiqmd::pimd
