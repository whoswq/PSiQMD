// From original JSON to a concrete solver and an ordered event trace. All components are test doubles.
#include <algorithm>
#include <limits>

#include "../check.h"
#include "core/control/AbstractSolver.h"
#include "core/evaluation/LocalEvaluator.h"
#include "solver/ring_polymer/RingPolymerInput.h"
#include "solver/ring_polymer/RingPolymerState.h"

namespace {
using namespace psiqmd::pimd;
using namespace psiqmd::pimd::ring;

const std::string initial    = R"("initialization":{"position":[2e-2],"momentum":[0e-1]})";
const std::string input_text = R"({
    "system":{"dimension":1,"physical_mass":[1.2e+1]},
    "model":{"type":"tag","parameters":{"offset":2.25e-3}},
    "initialization":{"position":[2e-2],"momentum":[0e-1]},
    "solver":{"method":"pimd","nbead":2,"representation":"primitive","action":"copy","integrator":"first","dt":"1 fs"},
    "control":{"type":"md_mc","ntraj":3,"nstep":5,"block_length":2,"check_interval":2,
               "sample_interval":2,"initial_sample":true},
    "estimators":["tag"],
    "random":{"seed":18446744073709551615},
    "parallel":{"ranks_per_trajectory":2},
    "output":{"checkpoint_interval":2}
})";

std::string replace(const std::string& from, const std::string& to) {
    auto copy = input_text;
    return copy.replace(copy.find(from), from.size(), to);
}

void reject_both(const std::string& text, const char* diagnostic) {
    reject(diagnostic, [&] { parse_layout(text); });
    reject(diagnostic, [&] { parse_run_input(text); });
}

void layouts() {
    const auto defaults = parse_layout("{}");
    check(defaults.ntraj == 1 && defaults.nbead == 1 && !defaults.ranks_per_trajectory, "startup defaults");
    reject("control.ntraj", [] { parse_run_input("{}"); });

    const std::string legacy = R"({"solver":"md","solver_parm":{"ntraj":4,"nbead":7,"ranks_per_trajectory":2}})";
    const std::string counts = R"({"control":{"ntraj":4},"solver":{"nbead":7},"parallel":{"ranks_per_trajectory":2}})";
    for (const auto& text : {legacy, counts}) {
        const auto layout = parse_layout(text);
        check(layout.ntraj == 4 && layout.nbead == 7 && layout.ranks_per_trajectory == 2, "startup counts");
    }
    reject("solver_parm", [&] { parse_run_input(legacy); });
    reject("system", [&] { parse_run_input(counts); });

    const auto no_beads = replace(R"("nbead":2,)", "");
    const auto no_traj  = replace(R"("ntraj":3,)", "");
    check(parse_layout(no_beads).nbead == 1 && parse_layout(no_traj).ntraj == 1, "partial startup defaults");
    reject("solver.nbead", [&] { parse_run_input(no_beads); });
    reject("control.ntraj", [&] { parse_run_input(no_traj); });

    reject_both(replace("{", R"({"solver_parm":{},)"), "cannot combine");
    reject_both(replace(R"("nbead":2)", R"("nbead":2e0)"), "solver.nbead");
    reject_both(replace(R"("ntraj":3)", R"("ntraj":false)"), "control.ntraj");
    reject_both(replace(R"("ranks_per_trajectory":2)", R"("ranks_per_trajectory":0)"), "parallel.ranks_per_trajectory");
    reject_both(replace(R"("ntraj":3)", R"("ntraj":18446744073709551616)"), "control.ntraj");
    reject_both(replace(R"("seed":)", R"("seed":1,"seed":)"), "duplicate input key seed");
    reject_both(replace(R"("ntraj":3)", R"("ntraj":3,"ntr\u0061j":3)"), "duplicate input key ntraj");
    reject_both(replace("2.25e-3", "1e400"), "number overflow");
    reject_both(input_text + '\0' + "{}", "NUL");
}

void parse() {
    auto water      = input::read_json(input_text);
    water["system"] = {
        {"reader", "smallmol"}
    };
    water["model"] = {
        {"type",    "smallmol"},
        {"species", "#h2o"    }
    };
    water["initialization"] = {
        {"position", "reference"}
    };
    const auto molecular = parse_run_input(water.dump());
    check(molecular.definition.system.ndof() == 9 && molecular.initial->position.size() == 9, "ring model reader");

    water["system"] = {
        {"dimension", 2147483647     },
        {"isotopes",  {"H", "O", "H"}}
    };
    reject("system.dimension", [&] { parse_run_input(water.dump()); });
    water["system"] = {
        {"dimension", 3              },
        {"isotopes",  {"H", "H", "O"}}
    };
    reject("atom order", [&] { parse_run_input(water.dump()); });

    const auto  parsed  = parse_run_input(input_text);
    const auto& def     = parsed.definition;
    const auto  startup = parse_layout(input_text);
    const auto  run     = parsed.layout();
    check(startup.ntraj == run.ntraj && startup.nbead == run.nbead &&
              startup.ranks_per_trajectory == run.ranks_per_trajectory,
          "startup and typed layouts disagree");
    check(def.system.physical_mass == Array{12} && def.model.at("parameters").at("offset") == 0.00225 &&
              parsed.initial->position[0] == .02 && parsed.initial->momentum[0] == 0 &&
              def.seed == std::numeric_limits<std::uint64_t>::max(),
          "raw numeric tokens or unsigned seed changed");
    check(parsed.ntraj == 3 && parsed.ranks_per_trajectory == 2 && def.solver.nbead == 2 &&
              def.solver.dt == 41.341373335170154,
          "layout or time units");
    check(parse_run_input(replace("\"1 fs\"", "3.5e-1")).definition.solver.dt == 0.35, "atomic time");
    const auto saved = parse_run_input(replace(initial, R"("restart":{"file":"saved"})"));
    check(!saved.initial && saved.restart_file == "saved" && !saved.restore_rng, "restart defaults");
    const auto restored = parse_run_input(replace(initial, R"("restart":{"file":"saved","restore_rng":true})"));
    check(restored.restore_rng, "restore random stream");

    reject("seed", [] { parse_run_input(replace("18446744073709551615", "18446744073709551616")); });
    reject("dt", [] { parse_run_input(replace("1 fs", "1 day")); });
    reject("physical_mass", [] { parse_run_input(replace("1.2e+1", "-2")); });
    reject("representation", [] { parse_run_input(replace("\"pimd\"", "\"md\"")); });
    reject("control.type", [] { parse_run_input(replace("md_mc", "free_form")); });
    reject("block_length", [] { parse_run_input(replace("md_mc", "time_evolution")); });
    reject("substeps", [] { parse_run_input(replace("\"dt\"", "\"substeps\":[1],\"dt\"")); });
    reject("estimators", [] { parse_run_input(replace("[\"tag\"]", "[]")); });
    reject("file", [] { parse_run_input(replace(initial, R"("restart":{})")); });
    reject("restart.momentum",
           [] { parse_run_input(replace(initial, R"("restart":{"file":"saved","momentum":false})")); });
    reject("initialization", [] {
        parse_run_input(replace(initial, R"("restart":{"file":"saved"},"initialization":{"momentum":"zero"})"));
    });
    reject("mode", [] { parse_run_input(replace(initial, R"("restart":{"mode":"resume","file":"saved"})")); });
}

void physical_inputs() {
    using namespace input;
    auto root      = read_json(input_text);
    root["system"] = {
        {"dimension", 1     },
        {"isotopes",  {"2H"}}
    };
    root["solver"]["dt"]   = "0.001 ps";
    root["initialization"] = {
        {"position",    {{"unit", "Å"}, {"values", {-0.529177210544}}}},
        {"momentum",    "thermal"                                     },
        {"temperature", "27.211386245981167 eV"                       }
    };
    root["thermostat"] = {
        {"type",        "langevin"},
        {"temperature", "300 K"   },
        {"gamma",       "10 ps^-1"}
    };
    const auto  run = parse_run_input(root.dump());
    const auto& d   = run.definition;
    check(d.system.atom_types == std::vector<std::string>{"H"} &&
              d.system.physical_mass == Array{2.01410177812 / 0.0005485799090441},
          "resolved deuterium");
    check(run.initial->position == Array{-1} && run.thermal_energy == 1, "coordinate and thermal units");
    check(d.solver.dt == 41.341373335170154 && d.thermostat->gamma == .01 * (1 / 41.341373335170154),
          "ring time and friction");
    root["system"] = {
        {"dimension",     1                                             },
        {"atom_types",    {"H"}                                         },
        {"physical_mass", {{"unit", "amu"}, {"values", {2.01410177812}}}}
    };
    const auto explicit_mass = parse_run_input(root.dump()).definition.system;
    check(explicit_mass.physical_mass == d.system.physical_mass && explicit_mass.atom_types == d.system.atom_types,
          "equivalent isotope and explicit masses");
    root["system"]["isotopes"] = {"2H"};
    reject("physical_mass", [&] { parse_run_input(root.dump()); });
    root["system"].erase("physical_mass");
    root["system"]["atom_types"] = {"O"};
    reject("isotopes[0]", [&] { parse_run_input(root.dump()); });
    root["system"]["isotopes"] = {"18O", "2H"};
    reject("isotopes", [&] { parse_run_input(root.dump()); });
    root["system"]["isotopes"]                 = {"18O"};
    root["initialization"]["position"]["unit"] = "amu";
    reject("position", [&] { parse_run_input(root.dump()); });
    root["initialization"]["position"] = {
        {"unit",   "nm"},
        {"values", {1} },
        {"extra",  0   }
    };
    reject("position.extra", [&] { parse_run_input(root.dump()); });
    for (const char* value : {"1 fs trailing", "1x fs", "1.2.3 fs", "1e999 fs", "1e308 ps", "nan fs", "1 fs^-1", "1 s",
                              "0 ps", "-1 fs", "1"}) {
        reject("solver.dt", [&] { parse_run_input(replace("1 fs", value)); });
    }
    for (const char* value : {"1 K", "1 au", "1 eV", "1 kJ/mol", "1 kcal/mol", "1 cm^-1"}) {
        check(quantity(value, "temperature", units::Quantity::temperature) > 0, value);
    }
}

// Tags expose stale force frames after either of the two test updates.
class TagModel final : public AbstractModel {
   public:
    ModelCapabilities capabilities() const override { return {1}; }
    void              evaluate(ConfigurationView input, ModelResult output) override {
        output.energy      = input.position[0];
        output.gradient[0] = 3;
    }
};

class TraceSolver final : public AbstractSolver {
   public:
    TraceSolver(const RunInput& parsed, const LocalEvaluator& evaluator)
        : AbstractSolver(parsed.definition.schedule, true),
          run(parsed.definition.seed, 0),
          initial_position_(parsed.initial->position[0]),
          first_(parsed.definition.solver.integrator == "first"),
          evaluator_(evaluator) {}

    const char* completion_message() const override { return "trace complete"; }
    RunState    run;
    std::string trace;

   private:
    RunState& initialize_trajectory(Step id) override {
        check(id == run.trajectory_id, "trajectory identity");
        trace += 'P';
        std::fill(polymer_.q.begin(), polymer_.q.end(), initial_position_);
        refresh();
        return run;
    }
    void refresh() {
        trace += 'R';
        frame_.update_position([&](View out) { std::copy(polymer_.q.begin(), polymer_.q.end(), out.begin()); });
        frame_.evaluate([&](ConstView position, View energy, View gradient) {
            evaluator_.evaluate(position, {}, {energy, gradient, {}, {}, {}});
        });
        frame_.update_sampling([](const PhysicalFrame& raw, View out) {
            std::copy(raw.gradient.begin(), raw.gradient.end(), out.begin());
        });
        frame_.update_integration(
            [](ConstView sampling, View out) { std::copy(sampling.begin(), sampling.end(), out.begin()); });
    }
    void advance_step(Step step) override {
        check(run.next_step == step && run.phase == Phase::updating, "advance phase");
        trace += first_ ? 'A' : 'B';
        frame_.invalidate();
        polymer_.q[0] += first_ ? 1 : 2;
        refresh();
    }
    void check_state() override {
        check(run.next_step % 2 == 0 && frame_.integration_gradient()[0] == 3, "check before commit");
        trace += 'C';
    }
    void sample_observables(SamplePosition sample) override {
        check(run.next_step == sample.step + 1 && frame_.physical().energy[0] == polymer_.q[0], "sample endpoint");
        trace += 'S';
    }
    void exchange(Step step) override {
        check(run.output.last_sample == step && run.phase == Phase::updating, "exchange after sample");
        trace += 'X';
    }
    void write_checkpoint() override {
        check(run.phase == Phase::committed, "incomplete checkpoint");
        trace += 'K';
    }
    void finalize_trajectory() override { trace += 'F'; }

    const Real            initial_position_;
    const bool            first_;
    const LocalEvaluator& evaluator_;
    RingPolymerState      polymer_{2, 1};
    ForceFrame            frame_{2, 1};
};

void components(const RunInput& parsed, const char* expected) {
    const auto&          definition = parsed.definition;
    TagModel             model;
    EvaluationLayout     layout{definition.system.ndof(), definition.system.dimension, false, {true}};
    const LocalEvaluator evaluator(model, layout, definition.solver.nbead);
    layout.request.hessian = true;
    reject("Hessian", [&] { validate_potential(model, layout); });

    TraceSolver solver(parsed, evaluator);
    solver.run_trajectory(0);
    check(solver.trace == expected && solver.run.output.samples == 3 && solver.run.output.last_sample == 4,
          "control sequence");
}
}  // namespace

int main() {
    try {
        layouts();
        parse();
        physical_inputs();
        components(parse_run_input(input_text), "PRSARARCSXKARARCSXKARKF");
        components(parse_run_input(replace("first", "second")), "PRSBRBRCSXKBRBRCSXKBRKF");
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
