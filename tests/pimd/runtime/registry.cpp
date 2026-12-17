// Follow the executable's factory path without creating any trajectory files.
#include <string_view>

#include "../check.h"
#include "model/ModelFactory.h"
#include "solver/SolverFactory.h"

int main() {
    using namespace psiqmd::pimd;
    const auto disabled = [](const char* type, const char* diagnostic) {
        reject(diagnostic, [&] {
            create_model({
                {"type", type}
            });
        });
    };
    if (!PSIPIMD_ENABLE_MBX) { disabled("mbx", "PSIPIMD_ENABLE_MBX"); }
    if (!PSIPIMD_ENABLE_PACE) {
        disabled("pace", "PSIPIMD_ENABLE_PACE");
        disabled("water_pace", "PSIPIMD_ENABLE_PACE");
    }
    if (!PSIPIMD_ENABLE_PYTHON) {
        disabled("BOpyff", "PSIPIMD_ENABLE_PYTHON");
        disabled("NPTpyff", "PSIPIMD_ENABLE_PYTHON");
    }
    if (!PSIPIMD_ENABLE_PYOPENMM) { disabled("pyopenmm", "PSIPIMD_ENABLE_PYOPENMM"); }
    if (!PSIPIMD_ENABLE_QM) { disabled("on-the-fly-QM", "PSIPIMD_ENABLE_QM"); }
    for (const auto type :
         {"h2o2_kch", "spcfw_intramolecular", "smallmol_reference", "water_spcfw_reference", "mbx_reference"}) {
        disabled(type, "unsupported model.type");
    }
    const auto peroxide = create_model(input::read_json(R"({"type":"smallmol","species":"#h2o2"})"));
    check(peroxide->default_system().ndof() == 12 && peroxide->capabilities().max_derivative_order == 2,
          "registered full peroxide surface");
    auto root = input::read_json(R"({
        "model":{"type":"smallmol","species":"#h2o"},
        "system":{"reader":"smallmol"},
        "solver":{"method":"md","integrator":"velocity_verlet","dt":"0.1 fs",
                  "nbead":1,"representation":"cartesian","action":"classical"},
        "initialization":{"position":"reference"},
        "control":{"type":"time_evolution","ntraj":1,"nstep":1},
        "random":{"seed":2026}
    })");

    auto       model  = create_model(root.at("model"));
    const auto system = read_model_system(root.at("system"), *model);
    check(system.ndof() == 9 && model->parameters() == root.at("model"), "registered water model");
    const input::Json explicit_input{
        {"dimension",     3u                  },
        {"physical_mass", system.physical_mass}
    };
    const auto explicit_system = read_model_system(explicit_input, *model);
    check(explicit_system.atom_types == system.atom_types, "omitted labels lost molecular identity");
    auto solver = create_solver(root, system, *model, "", 2026);
    check(std::string_view(solver->completion_message()) == "Classical MD completed.", "registered MD solver");
    reject("model.type", [&] {
        create_model({
            {"type", "unknown"}
        });
    });
    reject("species", [&] {
        create_model({
            {"type",    "smallmol"},
            {"species", "#unknown"}
        });
    });
    root["solver"] = {
        {"method", "pimd"  },
        {"dt",     "0.1 fs"},
        {"nbead",  4u      }
    };
    root["thermostat"] = {
        {"type",        "langevin"  },
        {"temperature", "300 K"     },
        {"gamma",       "0.01 fs^-1"}
    };
    solver = create_solver(root, system, *model, "", 2026);
    check(std::string_view(solver->completion_message()) == "PIMD completed.", "registered PIMD solver");
    root["solver"]["method"] = "unknown";
    reject("solver.method", [&] { create_solver(root, system, *model, "", 2026); });
}
