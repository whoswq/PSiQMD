// From original JSON to typed operations and an ordered event trace. All components are test doubles.
#include <algorithm>
#include <limits>

#include "check.h"
#include "core/control/setup.h"
#include "core/control/trajectory.h"
#include "core/control/update.h"
#include "solver/ring_polymer/input.h"
#include "solver/ring_polymer/state.h"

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
    check(def.system.physical_mass == Array{12} && def.model.parameters.at("parameters").at("offset") == 0.00225 &&
              parsed.initial->position[0] == .02 && parsed.initial->momentum[0] == 0 &&
              def.seed == std::numeric_limits<std::uint64_t>::max(),
          "raw numeric tokens or unsigned seed changed");
    check(parsed.ntraj == 3 && parsed.ranks_per_trajectory == 2 && def.solver.nbead == 2 &&
              def.solver.dt == 41.34137333518211,
          "layout or time units");
    check(parse_run_input(replace("\"1 fs\"", "3.5e-1")).definition.solver.dt == 0.35, "atomic time");
    const auto resume = parse_run_input(replace(initial, R"("restart":{"mode":"resume","file":"saved"})"));
    check(resume.restart.mode == Start::resume && !resume.initial && compatible(def, resume.definition), "resume");
    const auto fresh = parse_run_input(replace(initial, R"("restart":{"mode":"import","file":"saved","cell":true})"));
    check(fresh.restart.mode == Start::import && fresh.restart.cell && !fresh.restart.momentum, "import options");

    reject("seed", [] { parse_run_input(replace("18446744073709551615", "18446744073709551616")); });
    reject("dt", [] { parse_run_input(replace("1 fs", "1 day")); });
    reject("physical_mass", [] { parse_run_input(replace("1.2e+1", "-2")); });
    reject("representation", [] { parse_run_input(replace("\"pimd\"", "\"md\"")); });
    reject("control.type", [] { parse_run_input(replace("md_mc", "free_form")); });
    reject("block_length", [] { parse_run_input(replace("md_mc", "time_evolution")); });
    reject("substeps", [] { parse_run_input(replace("\"dt\"", "\"substeps\":[1],\"dt\"")); });
    reject("estimators", [] { parse_run_input(replace("[\"tag\"]", "[]")); });
    reject("conflicts", [] { parse_run_input(replace(initial, initial + ",\"restart\":{}")); });
    reject("momentum",
           [] { parse_run_input(replace(initial, R"("restart":{"mode":"resume","file":"saved","momentum":true})")); });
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
        {"position",    {{"unit", "Å"}, {"values", {-0.52917721042605914}}}},
        {"momentum",    "thermal"                                          },
        {"temperature", "27.211386033116707 eV"                            }
    };
    root["thermostat"] = {
        {"type",        "langevin"},
        {"temperature", "300 K"   },
        {"gamma",       "10 ps^-1"}
    };
    const auto  run = parse_run_input(root.dump());
    const auto& d   = run.definition;
    check(d.system.atom_types == std::vector<std::string>{"H"} &&
              d.system.physical_mass == Array{2.01410177812 / 0.00054857996886022891},
          "resolved deuterium");
    check(run.initial->position == Array{-1} && run.thermal_energy == 1, "coordinate and thermal units");
    check(d.solver.dt == 41.34137333518211 && d.thermostat->gamma == .01 * (1 / 41.34137333518211),
          "ring time and friction");
    root["system"] = {
        {"dimension",     1                                             },
        {"atom_types",    {"H"}                                         },
        {"physical_mass", {{"unit", "amu"}, {"values", {2.01410177812}}}}
    };
    check(compatible(d, parse_run_input(root.dump()).definition), "equivalent mass for restart");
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

struct State {
    RingPolymerState polymer{2, 1};
    ForceFrame       frame{2, 1};
};

// Scratch is specific to this pair of updates. It never enters the trajectory checkpoint.
struct Workspace {
    Array       scratch = Array(2);  // [B,1] arbitrary tags
    std::string trace;
};

using Refresh = ForceUpdate<State, Workspace>;
using Update  = Advance<SolverInput, State, Workspace>;

void first(const SolverInput&, State& state, Workspace& work, const Refresh& refresh, RandomEngine&, StepInfo info) {
    work.trace += 'A';
    state.frame.invalidate();
    ++state.polymer.q[0];
    refresh(state, work, info);
}

void second(const SolverInput&, State& state, Workspace& work, const Refresh& refresh, RandomEngine&, StepInfo info) {
    work.trace += 'B';
    state.frame.invalidate();
    state.polymer.q[0] += 2;
    refresh(state, work, info);
}

void components(const RunInput& parsed, const char* expected) {
    const auto&         def = parsed.definition;
    const ModelRegistry models{
        {"tag", [](const input::Json& section) {
             ModelDefinition binding{};
             binding.parameters     = section;
             const Real offset      = section.at("parameters").at("offset");
             binding.make_potential = [offset](const System& system) {
                 check(system.ndof() == 1 && offset == .00225, "factory parameters");
                 return Potential{{1}, [](ConfigurationView in, PotentialResult out) {
                                      out.energy      = in.position[0];
                                      out.gradient[0] = 3;
                                  }};
             };
             return binding;
         }}
    };
    const auto             model = read_model(def.model.parameters, models).make_potential(def.system);
    const Registry<Update> updates{
        {"first",  {first, {}} },
        {"second", {second, {}}}
    };
    const Registry<void (*)(const PhysicalFrame&, View)> actions{
        {"copy",
         {[](const PhysicalFrame& raw, View out) { std::copy(raw.gradient.begin(), raw.gradient.end(), out.begin()); },
          {true}}}
    };
    const Registry<Real (*)(const State&)> estimators{
        {"tag",       {[](const State& s) { return s.frame.physical().energy[0]; }, {}}},
        {"curvature", {[](const State&) { return 0.; }, {false, true}}                 }
    };

    EvaluationLayout     layout{def.system.ndof(), def.system.dimension, false, {}};
    const auto           advance  = select_component(updates, "integrator", def.solver.integrator, layout.request);
    const auto           correct  = select_component(actions, "action", def.solver.action, layout.request);
    const auto           estimate = select_component(estimators, "estimator", def.estimators.at(0), layout.request);
    const LocalEvaluator evaluator(model, layout, def.solver.nbead);
    reject("model.type", [&] { read_model(def.model.parameters, {}); });
    reject("integrator", [&] { select_component(updates, "integrator", "unknown", layout.request); });
    auto extra = layout;
    select_component(estimators, "estimator", "curvature", extra.request);
    reject("Hessian", [&] { validate_potential(model, extra); });

    State         state;
    Workspace     work;
    RunState      run(def.seed, 0);
    const Refresh refresh = [&](State& s, Workspace& w, StepInfo) {
        w.trace += 'R';
        s.frame.update_position([&](View out) { std::copy(s.polymer.q.begin(), s.polymer.q.end(), out.begin()); });
        s.frame.evaluate([&](ConstView position, View energy, View gradient) {
            evaluator.evaluate(position, {}, {energy, gradient, {}, {}, {}});
        });
        s.frame.update_sampling(correct);
        s.frame.update_integration([&](ConstView sampling, View out) {
            std::copy(sampling.begin(), sampling.end(), w.scratch.begin());
            std::copy(w.scratch.begin(), w.scratch.end(), out.begin());
        });
    };
    Operations ops;
    ops.prepare = [&](StepInfo step) {
        work.trace += 'P';
        std::fill(state.polymer.q.begin(), state.polymer.q.end(), parsed.initial->position[0]);
        refresh(state, work, step);
    };
    ops.advance = [&](StepInfo step) { advance(def.solver, state, work, refresh, run.rng, step); };
    ops.check   = [&](StepInfo step) {
        check(run.next_step == step.step && state.frame.integration_gradient()[0] == 3, "check before commit");
        work.trace += 'C';
    };
    ops.record = [&](StepInfo step) {
        check(run.next_step == step.step + 1 && estimate(state) == state.polymer.q[0], "record after commit");
        work.trace += 'S';
    };
    ops.exchange   = [&](StepInfo) { work.trace += 'X'; };
    ops.checkpoint = [&](const RunState& committed) {
        validate_progress(def.schedule, committed);
        work.trace += 'K';
    };
    ops.finish = [&](StepInfo) { work.trace += 'F'; };
    run_trajectory(def.schedule, run, ops);
    check(work.trace == expected && run.output.samples == 3 && run.output.last_sample == 4, "control sequence");
}

void failures() {
    const Schedule schedule{Flow::time_evolution, 3, 1, 1, 1};
    RunState       run(9, 1);
    Operations     ops;
    ops.advance = [](StepInfo) {};
    reject("control.nstep", [&] { run_trajectory({}, run, ops); });
    check(run.phase == Phase::initial, "invalid schedule changed initial state");
    run.phase = Phase::committed;
    reject("control.nstep", [&] { run_trajectory({}, run, ops); });
    check(run.phase == Phase::committed && run.next_step == 1, "invalid schedule changed committed state");
    run.phase = Phase::initial;
    reject("check", [&] { run_trajectory(schedule, run, ops); });
    ops.check = [](StepInfo) {};
    reject("record", [&] { run_trajectory(schedule, run, ops); });
    int checkpoints = 0;
    ops.record      = [](StepInfo step) {
        if (step.step == 2) { throw std::runtime_error("write failed"); }
    };
    ops.checkpoint = [&](const RunState&) { ++checkpoints; };
    reject<std::runtime_error>("write failed", [&] { run_trajectory(schedule, run, ops); });
    check(run.phase == Phase::failed && run.output.samples == 1 && run.output.last_sample == 1 && checkpoints == 1,
          "failed record published");
    reject("committed", [&] { run_trajectory(schedule, run, ops); });

    run       = RunState(9, 1);
    ops.check = [](StepInfo) { throw std::runtime_error("check failed"); };
    reject<std::runtime_error>("check failed", [&] { run_trajectory(schedule, run, ops); });
    check(run.phase == Phase::failed && run.next_step == 1 && !run.output.samples && checkpoints == 1,
          "failed update committed");
}
}  // namespace

int main() {
    try {
        layouts();
        parse();
        physical_inputs();
        components(parse_run_input(input_text), "PRSARARCSXKARARCSXKARF");
        components(parse_run_input(replace("first", "second")), "PRSBRBRCSXKBRBRCSXKBRF");
        failures();
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
