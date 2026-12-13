#include "core/io/input.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <locale>
#include <nlohmann/json.hpp>
#include <set>
#include <sstream>
#include <string_view>
#include <tuple>

#include "core/math/constants.h"

namespace psiqmd::pimd {
namespace {
using Json = nlohmann::json;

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
std::optional<int> layout_count(const Json& root, const char* section, const char* key) {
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

enum class InputMode { startup, run };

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
    return {trajectories.value_or(1), beads.value_or(1), ranks};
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

ModelInput read_model(const Json& section) {
    fields(section, "model", {"type", "parameters"});
    ModelInput model{name(section.at("type"), "model.type"), {}};
    if (section.contains("parameters")) {
        const auto& parameters = section.at("parameters");
        if (!parameters.is_object()) { throw std::invalid_argument("model.parameters must be an object"); }
        for (const auto& [key, value] : parameters.items()) {
            model.parameters.emplace(key, number(value, "model.parameters"));
        }
    }
    return model;
}

Real time_step(const Json& value) {
    Real dt;
    if (value.is_string()) {
        std::istringstream input(value.get<std::string>());
        input.imbue(std::locale::classic());
        std::string unit;
        std::string extra;
        if (!(input >> dt >> unit) || input >> extra || (unit != "au" && unit != "fs")) {
            throw std::invalid_argument("solver.dt requires a number and au or fs");
        }
        // Same conversion as opendf 4844e5b, test_h5o2_numerical_stability.cpp.
        if (unit == "fs") { dt *= units::fs; }
    } else {
        dt = number(value, "solver.dt");
    }
    if (!(std::isfinite(dt) && dt > 0)) { throw std::invalid_argument("solver.dt must be finite and positive"); }
    return dt;
}

SolverInput read_solver(const Json& section, int beads) {
    fields(section, "solver", {"method", "nbead", "representation", "action", "integrator", "dt"});
    const auto     method         = name(section.at("method"), "solver.method");
    const auto     representation = name(section.at("representation"), "solver.representation");
    Representation basis;
    if (method == "md" && beads == 1 && representation == "cartesian") {
        basis = Representation::cartesian;
    } else if (method == "pimd" && representation == "primitive") {
        basis = Representation::primitive;
    } else if (method == "pimd" && representation == "staging") {
        basis = Representation::staging;
    } else if (method == "pimd" && representation == "normal_mode") {
        basis = Representation::normal_mode;
    } else {
        throw std::invalid_argument("unsupported solver.method, nbead and representation combination");
    }
    return {method,
            beads,
            basis,
            name(section.at("action"), "solver.action"),
            name(section.at("integrator"), "solver.integrator"),
            time_step(section.at("dt"))};
}

Schedule read_schedule(const Json& control, const Json& output) {
    fields(control, "control",
           {"type", "ntraj", "nstep", "check_interval", "sample_interval", "block_length", "initial_sample"});
    fields(output, "output", {"checkpoint_interval"});
    Schedule   schedule;
    const auto type = name(control.at("type"), "control.type");
    if (type == "md_mc") {
        schedule.flow = Flow::md_mc;
    } else if (type != "time_evolution") {
        throw std::invalid_argument("unsupported control.type " + type);
    }
    schedule.nstep               = integer(control.at("nstep"), "control.nstep");
    schedule.check_interval      = interval(control, "check_interval");
    schedule.sample_interval     = interval(control, "sample_interval");
    schedule.block_length        = interval(control, "block_length");
    schedule.initial_sample      = control.value("initial_sample", false);
    schedule.checkpoint_interval = interval(output, "checkpoint_interval");
    schedule.validate();
    return schedule;
}

void read_start(const Json& root, RunInput& input) {
    if (root.contains("restart")) {
        if (root.contains("initialization")) { throw std::invalid_argument("restart conflicts with initialization"); }
        const auto& section = root.at("restart");
        const auto  mode    = name(section.at("mode"), "restart.mode");
        input.restart.file  = name(section.at("file"), "restart.file");
        if (mode == "resume") {
            fields(section, "restart", {"mode", "file"});
            input.restart.mode = Start::resume;
        } else if (mode == "import") {
            fields(section, "restart", {"mode", "file", "momentum", "cell"});
            input.restart.mode     = Start::import;
            input.restart.momentum = section.value("momentum", false);
            input.restart.cell     = section.value("cell", false);
        } else {
            throw std::invalid_argument("unsupported restart.mode " + mode);
        }
        return;
    }
    const auto& section = root.at("initialization");
    fields(section, "initialization", {"position", "momentum", "cell"});
    auto& initial    = input.initial.emplace();
    initial.position = array(section.at("position"), "initialization.position");
    if (section.contains("momentum")) { initial.momentum = array(section.at("momentum"), "initialization.momentum"); }
    if (section.contains("cell")) { initial.cell = array(section.at("cell"), "initialization.cell"); }
    initial.validate(input.definition.system);
}

}  // namespace

LayoutCounts parse_layout(const std::string& snapshot) {
    try {
        return read_layout(read_json(snapshot), InputMode::startup);
    } catch (const Json::exception& error) {
        throw std::invalid_argument(std::string("invalid layout input: ") + error.what());
    }
}

RunInput parse_run_input(const std::string& snapshot) {
    try {
        const auto root   = read_json(snapshot);
        const auto layout = read_layout(root, InputMode::run);
        fields(root, "input",
               {"system", "model", "initialization", "solver", "control", "estimators", "random", "parallel", "output",
                "restart"});
        RunInput input{};
        auto&    definition        = input.definition;
        definition.system          = read_system(root.at("system"));
        definition.model           = read_model(root.at("model"));
        definition.solver          = read_solver(root.at("solver"), layout.nbead);
        const auto& control        = root.at("control");
        const Json  empty          = Json::object();
        definition.schedule        = read_schedule(control, root.contains("output") ? root.at("output") : empty);
        input.ntraj                = layout.ntraj;
        input.ranks_per_trajectory = layout.ranks_per_trajectory;
        if (root.contains("parallel")) { fields(root.at("parallel"), "parallel", {"ranks_per_trajectory"}); }
        fields(root.at("random"), "random", {"seed"});
        definition.seed = integer(root.at("random").at("seed"), "random.seed");
        if (root.contains("estimators")) { definition.estimators = names(root.at("estimators"), "estimators"); }
        if ((definition.schedule.initial_sample || definition.schedule.sample_interval) &&
            definition.estimators.empty()) {
            throw std::invalid_argument("sampling requires estimators");
        }
        read_start(root, input);
        return input;
    } catch (const Json::exception& error) {
        throw std::invalid_argument(std::string("invalid run input: ") + error.what());
    }
}

bool compatible(const RunDefinition& saved, const RunDefinition& requested) {
    const auto fields_for_resume = [](const RunDefinition& d) {
        const auto& s = d.system;
        const auto& m = d.solver;
        const auto& c = d.schedule;
        return std::tie(s.dimension, s.physical_mass, s.atom_types, s.bonds, d.model.type, d.model.parameters, m.method,
                        m.nbead, m.representation, m.action, m.integrator, m.dt, d.estimators, d.seed, c.flow,
                        c.block_length, c.initial_sample, c.check_interval, c.sample_interval, c.frame_interval);
    };
    return fields_for_resume(saved) == fields_for_resume(requested);
}

}  // namespace psiqmd::pimd
