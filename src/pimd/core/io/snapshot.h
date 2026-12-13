// Binary input and snapshot storage. The caller selects the single rank that accesses files.
#pragma once

#include <string>

namespace psiqmd::pimd {

// Return the original bytes for parsing and publication.
std::string read_snapshot(const std::string& path);

// Create the directory or require explicit reuse. Replace only a regular input.json.
// A write failure can leave a partial file and is reported before returning to startup.
void write_snapshot(const std::string& directory_name, bool overwrite, const std::string& snapshot);

}  // namespace psiqmd::pimd
