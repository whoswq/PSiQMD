// Exercise an independent solver and model using only the public setup interfaces.
#include "model/registry.h"

#include "check.h"
#include "core/parallel/runtime.h"
#include "solver/registry.h"

namespace {
using namespace psiqmd::pimd;

ModelDefinition constant_model(const input::Json& section) {
    const Real      value = input::number(section.at("constant"), "constant");
    ModelDefinition model{};
    model.parameters     = section;
    model.make_potential = [value](const System&) {
        return Potential{{}, [value](ConfigurationView, PotentialResult result) { result.energy = value; }};
    };
    return model;
}

PreparedCalculation probe(const input::Json& root, const LayoutCounts& layout, const std::string&) {
    const auto model     = read_model(root.at("model"), {
                                                            {"constant", constant_model}
    });
    const auto system    = read_model_system(root.at("system"), model);
    auto       potential = model.make_potential(system);
    return {[potential, layout](const TrajectoryGroups& groups) {
                Real        energy = 0;
                const Array x{1};
                potential.evaluate({x, {}}, {energy, {}, {}, {}, {}});
                return groups.is_leader() && layout.nbead == 2 && energy == 7;
            },
            "probe completed"};
}
}  // namespace

int main(int argc, char** argv) {
    const MpiSession       session(argc, argv);
    const TrajectoryGroups groups(session, 1, 1);
    const auto             snapshot = R"({"solver":{"method":"probe","nbead":2},"control":{"ntraj":1},
        "model":{"type":"constant","constant":7},"system":{"dimension":1,"physical_mass":[1]}})";
    const auto             prepared = select_solver(snapshot, "",
                                                    {
                                                        {"probe", probe}
    });
    check(prepared.run(groups) && prepared.completion_message == "probe completed", "injected calculation");
    reject("solver.method", [&] { prepare_solver(snapshot, ""); });
}
