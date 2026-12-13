// Startup counts and shared input helpers from the original JSON bytes. No file access.
#pragma once

#include <nlohmann/json.hpp>
#include <optional>
#include <string_view>

#include "core/state/system.h"

namespace psiqmd::pimd {

// Missing trajectory and bead counts default to one. Only hybrid mode supplies a rank count.
struct LayoutCounts {
    int                ntraj;
    int                nbead;
    std::optional<int> ranks_per_trajectory;
    bool               calculation = false;
};

// Extract only the layout from the original JSON bytes, leaving the snapshot intact.
LayoutCounts parse_layout(const std::string& snapshot);

namespace input {
using Json = nlohmann::json;
enum class InputMode { startup, run };
Json          read_json(const std::string& snapshot);
void          fields(const Json& object, const char* section, std::initializer_list<std::string_view> supported);
std::string   name(const Json& value, const char* key);
std::uint64_t integer(const Json& value, const std::string& key);
int           count(const Json& value, const std::string& key);
LayoutCounts  read_layout(const Json& root, InputMode mode);
Step          interval(const Json& object, const char* key);
Real          number(const Json& value, const char* key);
Array         array(const Json& value, const char* key);
std::vector<std::string> names(const Json& value, const char* key);
System                   read_system(const Json& section);
Real quantity(const Json& value, const char* key, const char* au, const char* alternative, Real scale);
Real temperature(const Json& value);
}  // namespace input

}  // namespace psiqmd::pimd
