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
#include "model/molecular_pes/smallmol.h"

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

const std::map<std::string, Species> molecules{
    {"#h2o",  Species::h2o },
    {"#h2o2", Species::h2o2},
    {"#ch2o", Species::ch2o},
    {"#ch4",  Species::ch4 },
    {"#nh3",  Species::nh3 },
    {"#h5o2", Species::h5o2}
};

ModelInput read_model(const Json& section) {
    fields(section, "model", {"type", "parameters", "species"});
    ModelInput model{name(section.at("type"), "model.type"), {}};
    if (model.type == "smallmol") {
        fields(section, "model", {"type", "species"});
        const auto key   = name(section.at("species"), "model.species");
        const auto found = molecules.find(key);
        if (found == molecules.end()) { throw std::invalid_argument("unknown model.species " + key); }
        model.species = found->second;
    } else if (section.contains("species")) {
        throw std::invalid_argument("model.species requires smallmol");
    }
    if (section.contains("parameters")) {
        const auto& parameters = section.at("parameters");
        if (!parameters.is_object()) { throw std::invalid_argument("model.parameters must be an object"); }
        for (const auto& [key, value] : parameters.items()) {
            model.parameters.emplace(key, number(value, "model.parameters"));
        }
    }
    return model;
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

LangevinInput read_thermostat(const Json& section) {
    fields(section, "thermostat", {"type", "temperature", "gamma"});
    if (section.at("type") != "langevin") { throw std::invalid_argument("expected thermostat.type langevin"); }
    return {temperature(section.at("temperature")),
            quantity(section.at("gamma"), "thermostat.gamma", "au^-1", "fs^-1", 1 / units::fs)};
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
            quantity(section.at("dt"), "solver.dt", "au", "fs", units::fs)};
}

Schedule read_schedule(const Json& control, const Json& output) {
    fields(control, "control",
           {"type", "ntraj", "nstep", "check_interval", "sample_interval", "block_length", "initial_sample"});
    fields(output, "output", {"checkpoint_interval", "frame_interval"});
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
    schedule.frame_interval =
        output.contains("frame_interval") ? interval(output, "frame_interval") : schedule.sample_interval;
    schedule.validate();
    return schedule;
}

void read_momentum(const Json& section, RunInput& input, Array& destination) {
    const auto& momentum = section.at("momentum");
    if (momentum == "thermal") {
        if (section.contains("temperature")) {
            input.thermal_energy = temperature(section.at("temperature"));
        } else if (input.definition.thermostat) {
            input.thermal_energy = input.definition.thermostat->temperature;
        } else {
            throw std::invalid_argument("thermal momentum requires a temperature");
        }
        return;
    }
    if (section.contains("temperature")) {
        throw std::invalid_argument("initialization.temperature requires thermal momentum");
    }
    if (momentum != "zero") {
        destination = array(momentum, "initialization.momentum");
        if (destination.size() != input.definition.system.ndof()) {
            throw std::invalid_argument("initialization.momentum requires D components");
        }
    }
}

void read_start(const Json& root, RunInput& input) {
    if (root.contains("restart")) {
        const auto& section = root.at("restart");
        if (root.contains("initialization") && (!section.contains("mode") || section.at("mode") != "import")) {
            throw std::invalid_argument("restart conflicts with initialization");
        }
        const auto mode    = name(section.at("mode"), "restart.mode");
        input.restart.file = name(section.at("file"), "restart.file");
        if (input.restart.file.find('\0') != std::string::npos) { throw std::invalid_argument("NUL in restart.file"); }
        if (mode == "resume") {
            fields(section, "restart", {"mode", "file"});
            input.restart.mode = Start::resume;
        } else if (mode == "import") {
            fields(section, "restart", {"mode", "file", "momentum", "cell"});
            input.restart.mode     = Start::import;
            input.restart.momentum = section.value("momentum", false);
            input.restart.cell     = section.value("cell", false);
            if (root.contains("initialization")) {
                if (input.restart.momentum) {
                    throw std::invalid_argument("imported momentum conflicts with initialization");
                }
                const auto& init = root.at("initialization");
                fields(init, "initialization", {"momentum", "temperature"});
                read_momentum(init, input, input.import_momentum);
            }
        } else {
            throw std::invalid_argument("unsupported restart.mode " + mode);
        }
        return;
    }
    const auto& section = root.at("initialization");
    fields(section, "initialization", {"position", "momentum", "cell", "temperature"});
    auto&       initial  = input.initial.emplace();
    const auto& position = section.at("position");
    const auto  species  = input.definition.model.species;
    if (position == "reference" && species) {
        initial.position = reference_position(*species);
    } else {
        initial.position = array(position, "initialization.position");
    }
    if (section.contains("momentum") || section.contains("temperature")) {
        read_momentum(section, input, initial.momentum);
    }
    if (section.contains("cell")) { initial.cell = array(section.at("cell"), "initialization.cell"); }
    initial.validate(input.definition.system);
}

RunDefinition read_definition(const Json& root, int beads) {
    RunDefinition d{};
    const auto&   system = root.at("system");
    d.model              = read_model(root.at("model"));
    if (system.contains("reader")) {
        fields(system, "system", {"reader"});
        if (system.at("reader") != "smallmol" || !d.model.species) {
            throw std::invalid_argument("system.reader requires smallmol and model.species");
        }
        d.system = molecular_system(*d.model.species);
    } else {
        d.system = read_system(system);
    }
    d.solver   = read_solver(root.at("solver"), beads);
    d.schedule = read_schedule(root.at("control"), root.contains("output") ? root.at("output") : Json::object());
    fields(root.at("random"), "random", {"seed"});
    d.seed = integer(root.at("random").at("seed"), "random.seed");
    if (root.contains("thermostat")) { d.thermostat = read_thermostat(root.at("thermostat")); }
    if (root.contains("estimators")) { d.estimators = names(root.at("estimators"), "estimators"); }
    if ((d.schedule.initial_sample || d.schedule.sample_interval) && d.estimators.empty()) {
        throw std::invalid_argument("sampling requires estimators");
    }
    return d;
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
                "restart", "thermostat"});
        RunInput input{};
        input.definition           = read_definition(root, layout.nbead);
        input.ntraj                = layout.ntraj;
        input.ranks_per_trajectory = layout.ranks_per_trajectory;
        if (root.contains("parallel")) { fields(root.at("parallel"), "parallel", {"ranks_per_trajectory"}); }
        read_start(root, input);
        return input;
    } catch (const Json::exception& error) {
        throw std::invalid_argument(std::string("invalid run input: ") + error.what());
    }
}

std::string encode_definition(const RunDefinition& d) {
    const auto& s       = d.system;
    const auto& m       = d.solver;
    const auto& c       = d.schedule;
    const auto  species = std::find_if(molecules.begin(), molecules.end(),
                                       [&](const auto& item) { return item.second == d.model.species; });
    if (species == molecules.end() || d.model.type != "smallmol" || !d.model.parameters.empty() || m.method != "md" ||
        m.representation != Representation::cartesian || c.flow != Flow::time_evolution) {
        throw std::invalid_argument("unsupported MD file definition");
    }
    Json root = {
        {"system",
         {{"dimension", s.dimension},
          {"physical_mass", s.physical_mass},
          {"atom_types", s.atom_types},
          {"bonds", s.bonds}}                                                                                },
        {"model",      {{"type", d.model.type}, {"species", species->first}}                                 },
        {"solver",
         {{"method", m.method},
          {"representation", "cartesian"},
          {"nbead", m.nbead},
          {"action", m.action},
          {"integrator", m.integrator},
          {"dt", m.dt}}                                                                                      },
        {"control",
         {{"type", "time_evolution"},
          {"nstep", c.nstep},
          {"check_interval", c.check_interval},
          {"sample_interval", c.sample_interval},
          {"initial_sample", c.initial_sample}}                                                              },
        {"estimators", d.estimators                                                                          },
        {"random",     {{"seed", d.seed}}                                                                    },
        {"output",     {{"frame_interval", c.frame_interval}, {"checkpoint_interval", c.checkpoint_interval}}}
    };
    if (d.thermostat) {
        root["thermostat"] = {
            {"type",        "langevin"               },
            {"temperature", d.thermostat->temperature},
            {"gamma",       d.thermostat->gamma      }
        };
    }
    return root.dump();
}

RunDefinition decode_definition(const std::string& encoded) {
    const auto root = read_json(encoded);
    auto       d    = read_definition(root, count(root.at("solver").at("nbead"), "solver.nbead"));
    // Reject absent fields even where the input reader offers a default.
    if (encode_definition(d) != root.dump()) {
        throw std::invalid_argument("incomplete or invalid MD file definition");
    }
    return d;
}

bool compatible(const RunDefinition& saved, const RunDefinition& requested) {
    const auto fields_for_resume = [](const RunDefinition& d) {
        const auto& s = d.system;
        const auto& m = d.solver;
        const auto& c = d.schedule;
        return std::tie(s.dimension, s.physical_mass, s.atom_types, s.bonds, d.model.type, d.model.parameters,
                        d.model.species, d.thermostat, m.method, m.nbead, m.representation, m.action, m.integrator,
                        m.dt, d.estimators, d.seed, c.flow, c.block_length, c.initial_sample, c.check_interval,
                        c.sample_interval, c.frame_interval);
    };
    return fields_for_resume(saved) == fields_for_resume(requested);
}

}  // namespace psiqmd::pimd
