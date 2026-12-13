#include "core/io/snapshot.h"

#include <filesystem>
#include <fstream>
#include <iterator>
#include <stdexcept>

namespace psiqmd::pimd {
namespace fs = std::filesystem;

std::string read_snapshot(const std::string& path) {
    std::ifstream input(path, std::ios::binary);
    if (!input) { throw std::runtime_error("cannot open input file"); }
    return {std::istreambuf_iterator<char>(input), std::istreambuf_iterator<char>()};
}

void write_snapshot(const std::string& directory_name, bool overwrite, const std::string& snapshot) {
    const fs::path directory(directory_name);
    if (!fs::create_directories(directory) && !overwrite) {
        throw std::runtime_error("directory " + directory_name + " already exists, use -w to reuse it");
    }
    const auto path   = directory / "input.json";
    const auto status = fs::symlink_status(path);
    if (fs::exists(status) && !fs::is_regular_file(status)) {
        throw std::runtime_error("expected a regular file at " + path.string());
    }
    std::ofstream output(path, std::ios::binary);
    output << snapshot;
    output.close();
    if (!output) { throw std::runtime_error("cannot write " + path.string()); }
}

}  // namespace psiqmd::pimd
