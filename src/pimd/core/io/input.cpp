#include "core/io/input.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <locale>
#include <nlohmann/json.hpp>
#include <set>
#include <sstream>
#include <string_view>

#include "core/math/constants.h"

namespace psiqmd::pimd {

namespace input {
Json read_json(const std::string& snapshot) {
    // A raw NUL can otherwise end the parser before the end of the file.
    if (snapshot.find('\0') != std::string::npos) { throw std::invalid_argument("unexpected NUL byte in JSON"); }
    // Reject an ambiguous seed or method before the DOM can overwrite an earlier key.
    std::vector<std::set<std::string>> keys;
    auto root = Json::parse(snapshot, [&](int, Json::parse_event_t event, const Json& value) {
        if (event == Json::parse_event_t::object_start) {
            keys.emplace_back();
        } else if (event == Json::parse_event_t::object_end) {
            keys.pop_back();
        } else if (event == Json::parse_event_t::key) {
            const auto& key = value.get_ref<const std::string&>();
            if (!keys.back().insert(key).second) { throw std::invalid_argument("duplicate input key " + key); }
        }
        return true;
    });
    if (!root.is_object()) { throw std::invalid_argument("expected a JSON object"); }
    return root;
}

void fields(const Json& object, const char* section, std::initializer_list<std::string_view> supported) {
    if (!object.is_object()) { throw std::invalid_argument(std::string(section) + " must be an object"); }
    for (const auto& [key, value] : object.items()) {
        if (std::find(supported.begin(), supported.end(), key) == supported.end()) {
            throw std::invalid_argument(std::string("unsupported field ") + section + "." + key);
        }
    }
}

std::string name(const Json& value, const char* key) {
    if (!value.is_string() || value.get_ref<const std::string&>().empty()) {
        throw std::invalid_argument(std::string(key) + " must be a nonempty string");
    }
    return value.get<std::string>();
}

std::uint64_t integer(const Json& value, const std::string& key) {
    if (!value.is_number_unsigned()) { throw std::invalid_argument(key + " must be an unsigned integer"); }
    return value.get<std::uint64_t>();
}

int count(const Json& value, const std::string& key) {
    const auto result = integer(value, key);
    if (!result || result > std::numeric_limits<int>::max()) {
        throw std::invalid_argument(key + " must be positive and fit MPI int");
    }
    return static_cast<int>(result);
}

// Legacy inputs can name a solver with a string. Only an actual structured
// count conflicts with solver_parm, even if both spellings give the same value.
static std::optional<int> layout_count(const Json& root, const char* section, const char* key) {
    const bool structured = root.contains(section) && root.at(section).contains(key);
    if (root.contains("solver_parm")) {
        if (structured) {
            throw std::invalid_argument(std::string("cannot combine solver_parm with ") + section + "." + key);
        }
        section = "solver_parm";
        if (!root.at(section).contains(key)) { return std::nullopt; }
    } else if (!structured) {
        return std::nullopt;
    }
    return count(root.at(section).at(key), std::string(section) + "." + key);
}

LayoutCounts read_layout(const Json& root, InputMode mode) {
    if (root.contains("solver_parm") && !root.at("solver_parm").is_object()) {
        throw std::invalid_argument("solver_parm must be a JSON object");
    }
    const auto trajectories = layout_count(root, "control", "ntraj");
    const auto beads        = layout_count(root, "solver", "nbead");
    const auto ranks        = layout_count(root, "parallel", "ranks_per_trajectory");
    if (mode == InputMode::run) {
        if (root.contains("solver_parm")) { throw std::invalid_argument("run input cannot use solver_parm"); }
        if (!trajectories) { throw std::invalid_argument("run input requires control.ntraj"); }
        if (!beads) { throw std::invalid_argument("run input requires solver.nbead"); }
    }
    const auto scientific_solver =
        root.contains("solver") && (root.at("solver").contains("integrator") || root.at("solver").contains("action") ||
                                    root.at("solver").contains("representation"));
    const bool calculation =
        (root.contains("solver") && root.at("solver").contains("method")) ||
        (!root.contains("solver_parm") &&
         (scientific_solver || root.contains("model") || root.contains("initialization") || root.contains("restart") ||
          root.contains("thermostat") || root.contains("system") || root.contains("estimators") ||
          (root.contains("control") && root.at("control").contains("nstep"))));
    return {trajectories.value_or(1), beads.value_or(1), ranks, calculation};
}

Step interval(const Json& object, const char* key) { return object.contains(key) ? integer(object.at(key), key) : 0; }

Real number(const Json& value, const char* key) {
    if (!value.is_number() || !std::isfinite(value.get<Real>())) {
        throw std::invalid_argument(std::string(key) + " requires finite numbers");
    }
    return value.get<Real>();
}

Array array(const Json& value, const char* key) {
    if (!value.is_array() || value.empty()) { throw std::invalid_argument(std::string(key) + " requires an array"); }
    Array values;
    values.reserve(value.size());
    for (const auto& item : value) { values.push_back(number(item, key)); }
    return values;
}

std::vector<std::string> names(const Json& value, const char* key) {
    if (!value.is_array()) { throw std::invalid_argument(std::string(key) + " requires an array"); }
    std::vector<std::string> result;
    for (const auto& item : value) { result.push_back(name(item, key)); }
    return result;
}

System read_system(const Json& section) {
    fields(section, "system", {"dimension", "physical_mass", "atom_types", "bonds"});
    System system{};
    system.dimension     = count(section.at("dimension"), "system.dimension");
    system.physical_mass = array(section.at("physical_mass"), "system.physical_mass");
    if (section.contains("atom_types")) { system.atom_types = names(section.at("atom_types"), "system.atom_types"); }
    if (section.contains("bonds")) {
        const auto& bonds = section.at("bonds");
        if (!bonds.is_array()) { throw std::invalid_argument("system.bonds requires an array"); }
        for (const auto& pair : bonds) {
            if (!pair.is_array() || pair.size() != 2) { throw std::invalid_argument("system.bonds requires pairs"); }
            system.bonds.push_back({integer(pair[0], "bond index"), integer(pair[1], "bond index")});
        }
    }
    system.validate();
    return system;
}

Real quantity(const Json& value, const char* key, const char* au, const char* alternative, Real scale) {
    Real x;
    if (value.is_string()) {
        std::istringstream input(value.get<std::string>());
        input.imbue(std::locale::classic());
        std::string unit;
        std::string extra;
        if (!(input >> x >> unit) || input >> extra || (unit != au && unit != alternative)) {
            throw std::invalid_argument(std::string(key) + " requires a number and " + au + " or " + alternative);
        }
        if (unit == alternative) { x *= scale; }
    } else {
        x = number(value, key);
    }
    if (!(std::isfinite(x) && x > 0)) {
        throw std::invalid_argument(std::string(key) + " must be finite and positive");
    }
    return x;
}

Real temperature(const Json& value) { return quantity(value, "temperature", "au", "K", 1 / units::au_2_K); }

}  // namespace input

LayoutCounts parse_layout(const std::string& snapshot) {
    using namespace input;
    try {
        return read_layout(read_json(snapshot), InputMode::startup);
    } catch (const Json::exception& error) {
        throw std::invalid_argument(std::string("invalid layout input: ") + error.what());
    }
}

}  // namespace psiqmd::pimd
