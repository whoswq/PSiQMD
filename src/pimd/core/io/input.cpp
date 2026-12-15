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
#include "core/math/element.h"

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
    constexpr const char* method_fields[] = {
        "integrator",         "action",    "representation", "normal_mode_convention",
        "ppi_estimator_mode", "fd_eps1st", "fd_eps2nd",      "sc_a",
        "sc_fd_eps",          "split_t",   "split_v",        "split_c"};
    const auto scientific_solver =
        root.contains("solver") && std::any_of(std::begin(method_fields), std::end(method_fields),
                                               [&](const auto* key) { return root.at("solver").contains(key); });
    const bool calculation =
        (root.contains("solver") && root.at("solver").contains("method")) ||
        (!root.contains("solver_parm") &&
         (scientific_solver || root.contains("model") || root.contains("initialization") || root.contains("restart") ||
          root.contains("thermostat") || root.contains("barostat") || root.contains("system") ||
          root.contains("estimators") || (root.contains("control") && root.at("control").contains("nstep"))));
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

System isotope_system(System system, const Json& labels) {
    constexpr auto key       = "system.isotopes";
    const auto     tags      = names(labels, key);
    const bool     has_types = !system.atom_types.empty();
    if (tags.empty() || (has_types && tags.size() != system.atom_types.size())) {
        throw std::invalid_argument("system.isotopes requires one label per atom");
    }
    if (!has_types) { system.atom_types.resize(tags.size()); }
    system.physical_mass.clear();
    system.physical_mass.reserve(checked_product(tags.size(), system.dimension));
    for (std::size_t i = 0; i < tags.size(); ++i) {
        try {
            const auto isotope = resolve_isotope(tags[i]);
            if (has_types && element(system.atom_types[i]).atomic_number != isotope.element.atomic_number) {
                throw std::invalid_argument(tags[i] + " does not match " + system.atom_types[i]);
            }
            system.atom_types[i] = isotope.element.symbol;
            system.physical_mass.insert(system.physical_mass.end(), system.dimension,
                                        isotope.mass_amu / units::au_2_amu);
        } catch (const std::invalid_argument& error) {
            throw std::invalid_argument("system.isotopes[" + std::to_string(i) + "]: " + error.what());
        }
    }
    system.validate();
    return system;
}

System read_system(const Json& section) {
    fields(section, "system", {"dimension", "physical_mass", "isotopes", "atom_types", "bonds"});
    System system{};
    system.dimension = count(section.at("dimension"), "system.dimension");
    if (section.contains("isotopes") == section.contains("physical_mass")) {
        throw std::invalid_argument("system requires exactly one of physical_mass and isotopes");
    }
    if (section.contains("atom_types")) { system.atom_types = names(section.at("atom_types"), "system.atom_types"); }
    if (section.contains("bonds")) {
        const auto& bonds = section.at("bonds");
        if (!bonds.is_array()) { throw std::invalid_argument("system.bonds requires an array"); }
        for (const auto& pair : bonds) {
            if (!pair.is_array() || pair.size() != 2) { throw std::invalid_argument("system.bonds requires pairs"); }
            system.bonds.push_back({integer(pair[0], "bond index"), integer(pair[1], "bond index")});
        }
    }
    if (section.contains("isotopes")) {
        if (section.contains("atom_types") && system.atom_types.size() != section.at("isotopes").size()) {
            throw std::invalid_argument("system.atom_types and system.isotopes must have the same length");
        }
        return isotope_system(std::move(system), section.at("isotopes"));
    }
    system.physical_mass = quantity_array(section.at("physical_mass"), "system.physical_mass", units::Quantity::mass);
    system.validate();
    return system;
}

// JSON exposes a subset of the numerical library's units.
static units::Unit input_unit(units::Quantity kind, std::string_view symbol) {
    using units::Quantity;
    const auto accepts = [symbol](std::initializer_list<std::string_view> choices) {
        return std::find(choices.begin(), choices.end(), symbol) != choices.end();
    };
    const bool supported =
        (kind == Quantity::time && accepts({"au", "fs", "ps", "ns"})) ||
        (kind == Quantity::friction && accepts({"au^-1", "fs^-1", "ps^-1"})) ||
        (kind == Quantity::temperature && accepts({"au", "K", "eV", "kJ/mol", "kcal/mol", "cm^-1"})) ||
        (kind == Quantity::length && accepts({"au", "bohr", "angstrom", "Å", "nm"})) ||
        (kind == Quantity::pressure && accepts({"au", "Pa", "bar", "atm", "GPa"})) ||
        (kind == Quantity::density && accepts({"au", "g/cm^3", "kg/m^3"})) ||
        (kind == Quantity::energy && accepts({"au", "hartree", "eV", "kJ/mol", "kcal/mol", "cm^-1"})) ||
        (kind == Quantity::mass && accepts({"au", "amu"}));
    if (!supported) { throw std::invalid_argument("unsupported input unit '" + std::string(symbol) + "'"); }
    return {kind, symbol};
}

Array quantity_array(const Json& value, const char* key, units::Quantity kind) {
    if (!value.is_object()) { return array(value, key); }
    fields(value, key, {"unit", "values"});
    if (!value.contains("unit") || !value.contains("values")) {
        throw std::invalid_argument(std::string(key) + " requires unit and values");
    }
    auto       result = array(value.at("values"), key);
    const auto symbol = name(value.at("unit"), key);
    try {
        const auto unit = input_unit(kind, symbol);
        for (Real& x : result) { x = units::to_atomic(x, unit); }
    } catch (const std::invalid_argument& error) {
        throw std::invalid_argument(std::string(key) + ": " + error.what());
    }
    return result;
}

Real quantity(const Json& value, const char* key, units::Quantity kind) {
    Real x;
    if (value.is_string()) {
        std::istringstream input(value.get<std::string>());
        input.imbue(std::locale::classic());
        std::string unit;
        std::string extra;
        if (!(input >> x >> unit) || input >> extra) {
            throw std::invalid_argument(std::string(key) + " requires a number and one unit");
        }
        try {
            x = units::to_atomic(x, input_unit(kind, unit));
        } catch (const std::invalid_argument& error) {
            throw std::invalid_argument(std::string(key) + ": " + error.what());
        }
    } else {
        x = number(value, key);
    }
    if (kind == units::Quantity::pressure && std::isfinite(x)) { return x; }
    if (!(std::isfinite(x) && x > 0)) {
        throw std::invalid_argument(std::string(key) + " must be finite and positive");
    }
    return x;
}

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
