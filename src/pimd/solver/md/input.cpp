#include "solver/md/input.h"

#include <set>

#include "core/math/constants.h"
#include "model/registry.h"
#include "solver/thermostat/input.h"

namespace psiqmd::pimd {

using namespace input;

namespace {

std::vector<std::string> read_frame_fields(const Json& output) {
    fields(output, "output", {"checkpoint_interval", "frame_interval", "frame_fields"});
    if (!output.contains("frame_fields")) { return {}; }
    std::set<std::string> selected;
    for (const auto& key : names(output.at("frame_fields"), "output.frame_fields")) {
        if (!selected.insert(key).second) { throw std::invalid_argument("duplicate output.frame_fields entry " + key); }
    }
    std::vector<std::string> result;
    for (const auto* key : {"position", "momentum", "gradient"}) {
        if (selected.erase(key)) { result.emplace_back(key); }
    }
    if (!selected.empty()) { throw std::invalid_argument("unknown output.frame_fields entry " + *selected.begin()); }
    return result;
}
}  // namespace

MdDefinition read_md_definition(const Json& root, int nbead) {
    MdDefinition d{};
    d.model            = read_model(root.at("model"));
    d.system           = read_model_system(root.at("system"), d.model);
    const auto& solver = root.at("solver");
    fields(solver, "solver", {"method", "nbead", "representation", "action", "integrator", "dt"});
    if (solver.at("method") != "md" || nbead != 1 || solver.at("representation") != "cartesian" ||
        solver.at("action") != "classical") {
        throw std::invalid_argument(
            "expected solver.method md, nbead 1, cartesian representation and classical action");
    }
    d.integrator       = name(solver.at("integrator"), "solver.integrator");
    d.dt               = quantity(solver.at("dt"), "solver.dt", "au", "fs", units::fs);
    const auto& output = root.contains("output") ? root.at("output") : Json::object();
    d.frame_fields     = read_frame_fields(output);
    d.schedule         = read_schedule(root.at("control"), output);
    if (d.frame_fields.empty()) {
        d.schedule.frame_interval = 0;
    } else if (!d.schedule.frame_interval) {
        throw std::invalid_argument("output.frame_interval must be positive with frame_fields");
    }
    d.schedule.validate();
    if (d.schedule.flow != Flow::time_evolution) { throw std::invalid_argument("MD requires time_evolution"); }
    fields(root.at("random"), "random", {"seed"});
    d.seed = integer(root.at("random").at("seed"), "random.seed");
    if (root.contains("thermostat")) { d.thermostat = read_langevin(root.at("thermostat")); }
    if (root.contains("estimators")) { d.estimators = names(root.at("estimators"), "estimators"); }
    if ((d.schedule.initial_sample || d.schedule.sample_interval) && d.estimators.empty()) {
        throw std::invalid_argument("sampling requires estimators");
    }
    return d;
}

MdInput read_md_input(const Json& root, const LayoutCounts& layout) {
    fields(root, "input",
           {"system", "model", "initialization", "solver", "control", "estimators", "random", "parallel", "output",
            "restart", "thermostat"});

    if (root.contains("parallel")) { fields(root.at("parallel"), "parallel", {"ranks_per_trajectory"}); }
    MdInput options{};
    auto&   d = options.definition;
    d         = read_md_definition(root, layout.nbead);
    read_start(root, options, d.system, d.model.reference_position,
               d.thermostat ? std::optional<Real>{d.thermostat->temperature} : std::nullopt);
    return options;
}

bool compatible(const MdDefinition& saved, const MdDefinition& requested) {
    const auto resume_fields = [](const MdDefinition& d) {
        const auto& s = d.system;
        const auto& c = d.schedule;
        return std::tie(s.dimension, s.physical_mass, s.atom_types, s.bonds, d.model.parameters, d.thermostat,
                        d.integrator, d.dt, d.estimators, d.frame_fields, d.seed, c.flow, c.block_length,
                        c.initial_sample, c.check_interval, c.sample_interval, c.frame_interval);
    };
    return resume_fields(saved) == resume_fields(requested);
}

}  // namespace psiqmd::pimd
