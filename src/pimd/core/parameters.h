// PIMD command line and the subset of input needed to schedule a run.
#pragma once

#include <optional>
#include <string>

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

// Validated values shared by all ranks. Ranks per trajectory determines the group layout.
struct RunConfig {
    int  ntraj                = 1;
    int  nbead                = 1;
    int  ranks_per_trajectory = 1;
    bool verbose              = false;
};

// Help returns without starting MPI. gflags handles version and invalid flag exits.
std::optional<Options> parse_options(int& argc, char**& argv);

// Read the input once on WORLD rank zero. Keep the original bytes and resolved mode
// on that rank for the snapshot and log. No scientific fields are interpreted.
RunConfig read_input(const Options& options, int world_size, std::string& snapshot, std::string& mode);

}  // namespace psiqmd::pimd
