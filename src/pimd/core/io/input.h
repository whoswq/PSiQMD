// Startup counts and shared input helpers from the original JSON bytes. No file access.
#pragma once

#include <nlohmann/json.hpp>
#include <optional>
#include <string_view>

#include "core/math/physics.h"
#include "core/state/System.h"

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
// Convert the complete array using one unit, or accept a plain atomic-unit array.
Array quantity_array(const Json& value, const char* key, units::Quantity kind);
Real  quantity(const Json& value, const char* key, units::Quantity kind);
// Resolve one label per atom against optional base labels. Returns a validated system.
System isotope_system(System system, const Json& labels);
}  // namespace input

}  // namespace psiqmd::pimd
