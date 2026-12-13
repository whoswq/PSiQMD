#include "solver/ring_polymer/input.h"

#include "core/math/constants.h"
#include "solver/thermostat/input.h"

namespace psiqmd::pimd::ring {

using namespace input;

namespace {
SolverInput read_solver(const Json& section, int beads) {
    fields(section, "solver", {"method", "nbead", "representation", "action", "integrator", "dt"});
    const auto     method         = name(section.at("method"), "solver.method");
    const auto     representation = name(section.at("representation"), "solver.representation");
    Representation basis;
    if (method == "pimd" && representation == "primitive") {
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

RunDefinition read_definition(const Json& root, int beads) {
    RunDefinition d{};
    const auto&   system = root.at("system");
    d.model              = read_model_definition(root.at("model"));
    d.system             = read_model_system(system, d.model);
    d.solver             = read_solver(root.at("solver"), beads);
    const auto output    = root.value("output", Json::object());
    fields(output, "output", {"checkpoint_interval", "frame_interval"});
    d.schedule = read_schedule(root.at("control"), output);
    d.schedule.validate();
    fields(root.at("random"), "random", {"seed"});
    d.seed = integer(root.at("random").at("seed"), "random.seed");
    if (root.contains("thermostat")) { d.thermostat = read_langevin(root.at("thermostat")); }
    if (root.contains("estimators")) { d.estimators = names(root.at("estimators"), "estimators"); }
    if ((d.schedule.initial_sample || d.schedule.sample_interval) && d.estimators.empty()) {
        throw std::invalid_argument("sampling requires estimators");
    }
    return d;
}

}  // namespace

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
        const auto& d = input.definition;
        read_start(root, input, d.system, d.model.reference_position,
                   d.thermostat ? std::optional<Real>{d.thermostat->temperature} : std::nullopt);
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
        return std::tie(s.dimension, s.physical_mass, s.atom_types, s.bonds, d.model.parameters, d.thermostat, m.method,
                        m.nbead, m.representation, m.action, m.integrator, m.dt, d.estimators, d.seed, c.flow,
                        c.block_length, c.initial_sample, c.check_interval, c.sample_interval, c.frame_interval);
    };
    return fields_for_resume(saved) == fields_for_resume(requested);
}

}  // namespace psiqmd::pimd::ring
