#include "solver/ring_polymer/RingPolymerInput.h"

#include "solver/thermostat/Langevin.h"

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
            quantity(section.at("dt"), "solver.dt", units::Quantity::time)};
}

RunDefinition read_definition(const Json& root, int beads, std::unique_ptr<AbstractModel>& model) {
    RunDefinition d{};
    const auto&   system = root.at("system");
    d.model              = root.at("model");
    if (name(d.model.at("type"), "model.type") == "smallmol") {
        model    = create_model(d.model);
        d.system = read_model_system(system, *model);
    } else {
        // Declarative ring inputs may refer to an unbound scalar model.
        fields(d.model, "model", {"type", "parameters"});
        auto parameters = d.model.value("parameters", Json::object());
        if (!parameters.is_object()) { throw std::invalid_argument("model.parameters must be an object"); }
        for (const auto& field : parameters) { number(field, "model.parameters"); }
        d.system = read_system(system);
    }
    d.solver          = read_solver(root.at("solver"), beads);
    const auto output = root.value("output", Json::object());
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
        RunInput                       input{};
        std::unique_ptr<AbstractModel> model;
        input.definition           = read_definition(root, layout.nbead, model);
        input.ntraj                = layout.ntraj;
        input.ranks_per_trajectory = layout.ranks_per_trajectory;
        if (root.contains("parallel")) { fields(root.at("parallel"), "parallel", {"ranks_per_trajectory"}); }
        const auto& d = input.definition;
        read_start(root, input, d.system, model.get(),
                   d.thermostat ? std::optional<Real>{d.thermostat->temperature} : std::nullopt);
        return input;
    } catch (const Json::exception& error) {
        throw std::invalid_argument(std::string("invalid run input: ") + error.what());
    }
}

}  // namespace psiqmd::pimd::ring
