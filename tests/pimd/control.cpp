// From original JSON to typed operations and an ordered event trace. All components are test doubles.
#include <algorithm>
#include <limits>

#include "check.h"
#include "core/control/setup.h"
#include "core/data/force_frame.h"
#include "solver/update.h"

namespace {
using namespace psiqmd::pimd;

const std::string initial = R"("initialization":{"position":[2e-2],"momentum":[0e-1]})";
const std::string input   = R"({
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
    auto copy = input;
    return copy.replace(copy.find(from), from.size(), to);
}

void parse() {
    const auto  parsed = parse_run_input(input);
    const auto& def    = parsed.definition;
    check(def.system.physical_mass == Array{12} && def.model.parameters.at("offset") == 0.00225 &&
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

    reject("nbead", [] { parse_run_input(replace("\"nbead\":2", "\"nbead\":2e0")); });
    reject("ntraj", [] { parse_run_input(replace("\"ntraj\":3", "\"ntraj\":false")); });
    reject("seed", [] { parse_run_input(replace("18446744073709551615", "18446744073709551616")); });
    reject("duplicate input key seed", [] { parse_run_input(replace("\"seed\":", "\"seed\":1,\"seed\":")); });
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
    const auto&             def = parsed.definition;
    const PotentialRegistry models{
        {"tag", [](const System& system, const auto& parameters) {
             check(system.ndof() == 1 && parameters.at("offset") == .00225, "factory parameters");
             return Potential{{1}, [](ConfigurationView in, PotentialResult out) {
                                  out.energy      = in.position[0];
                                  out.gradient[0] = 3;
                              }};
         }}
    };
    const auto             model = make_potential(def.system, def.model, models);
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
    reject("model.type", [&] { make_potential(def.system, def.model, {}); });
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
        parse();
        components(parse_run_input(input), "PRSARARCSXKARARCSXKARF");
        components(parse_run_input(replace("first", "second")), "PRSBRBRCSXKBRBRCSXKBRF");
        failures();
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
