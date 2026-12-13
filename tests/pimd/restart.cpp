// Independent runs joined at a committed, nonsampling step. All saved values are test tags.
#include "core/io/restart.h"

#include <cmath>
#include <random>

#include "check.h"
#include "core/state/phase_space.h"

namespace {
using namespace psiqmd::pimd;

struct State {
    ParticleState                  particles{1};
    Array                          cell{5};  // [1,1] bohr
    Real                           auxiliary       = 7;
    Real                           cached_gradient = 11;  // deliberately different from the endpoint position
    std::normal_distribution<Real> draws;
    Real                           sum = 0;
};

// A method supplies its definition and continuation rules independently of MD.
struct Definition {
    System        system;
    Real          dt;
    Schedule      schedule;
    std::uint64_t seed;
};
bool compatible(const Definition& a, const Definition& b) {
    return a.system.physical_mass == b.system.physical_mass && a.dt == b.dt && a.seed == b.seed;
}
using Saved   = Checkpoint<Definition, State>;
using Live    = Trajectory<State>;
using Samples = std::vector<std::pair<Step, Real>>;

Definition definition() {
    return {
        {1, {2}, {"A"}, {}},
        0.5, {Flow::time_evolution, 8, 0, 2, 3, 0, true},
        0xfedcba9876543210ULL
    };
}

void validate(const Definition& def, const State& state) {
    if (state.particles.position.size() != def.system.ndof() || state.particles.momentum.size() != def.system.ndof() ||
        state.cell.size() != 1 || !std::isfinite(state.cached_gradient)) {
        throw std::invalid_argument("incomplete method state");
    }
}

OutputProgress progress(const Samples& samples) {
    OutputProgress output{samples.size(), {}};
    if (!samples.empty()) { output.last_sample = samples.back().first; }
    return output;
}

void run(const Definition& def, Live& live, Samples& samples, Saved& saved) {
    auto&      state = live.state;
    Operations ops;
    ops.prepare = [&](StepInfo) {
        check(samples.empty(), "repeated initial preparation");
        state.particles.position[0] = 1;
    };
    ops.advance = [&](StepInfo info) {
        state.particles.position[0] += state.cached_gradient + state.draws(live.run.rng);
        state.particles.momentum[0] += state.auxiliary;
        state.auxiliary += 1;
        state.cell[0] += 1;
        state.cached_gradient = 10 + info.step;
    };
    const auto estimate = [&state](StepInfo) {
        state.sum += state.particles.position[0];
        return state.sum;
    };
    ops.record = make_recorder(estimate, [&samples](StepInfo info, Real sum) { samples.emplace_back(info.step, sum); });
    ops.checkpoint = [&](const RunState&) { saved = make_checkpoint(def, live, validate); };
    run_trajectory(def.schedule, live.run, ops);
}

Saved continuation() {
    const auto              def = definition();
    constexpr std::uint64_t id  = 0x123456789abcdef0ULL;
    std::seed_seq           words{0x76543210u, 0xfedcba98u, 0x9abcdef0u, 0x12345678u};
    check(make_random_engine(def.seed, id) == std::mt19937(words), "64-bit seed or global ID narrowed");
    Live    reference{RunState(def.seed, id), {}};
    Live    part = reference;
    Samples all;
    Samples split;
    Saved   saved;
    run(def, reference, all, saved);
    auto first           = def;
    first.schedule.nstep = 3;
    run(first, part, split, saved);
    check(part.run.next_step == 4 && saved.run->output.last_sample == 2, "non-sample boundary");
    part.state.particles.position[0] = -300;
    part.run.rng.discard(50);
    Live resumed = resume(def, id, saved, progress(split), validate);
    check(resumed.state.cached_gradient == 13, "lost split-stage gradient");
    Saved later;
    run(def, resumed, split, later);
    check(split == all && split.size() == 5 && split[0].first == 0 && split[1].first == 2 && split[2].first == 4 &&
              split[3].first == 6 && split[4].first == 8,
          "join dropped or repeated samples");
    check(reference.state.particles.position == resumed.state.particles.position &&
              reference.state.particles.momentum == resumed.state.particles.momentum &&
              reference.state.cell == resumed.state.cell && reference.state.auxiliary == resumed.state.auxiliary &&
              reference.state.cached_gradient == resumed.state.cached_gradient &&
              reference.state.sum == resumed.state.sum,
          "split run changed method state");
    check(resumed.run.next_step == 9 && resumed.run.output.samples == 5 && resumed.run.output.last_sample == 8 &&
              reference.run.rng == resumed.run.rng &&
              reference.state.draws(reference.run.rng) == resumed.state.draws(resumed.run.rng),
          "random stream, cached draw or output cursor changed");
    return saved;
}

void frame_progress() {
    auto def                    = definition();
    def.schedule.frame_interval = 3;
    reject("multiple", [&] { def.schedule.validate(); });
    def.schedule.frame_interval = 4;
    Live    live{RunState(def.seed, 0), {}};
    Samples samples;
    Saved   saved;
    run(def, live, samples, saved);
    check(saved.run->output.frames == 2 && saved.run->output.last_frame == 4 && live.run.output.frames == 3 &&
              live.run.output.last_frame == 8,
          "frame progression");
    auto output = saved.run->output;
    ++output.frames;
    reject("output progress", [&] { resume(def, 0, saved, output, validate); });
    saved.run->output.last_frame = 6;
    reject("output progress", [&] { validate_progress(def.schedule, *saved.run); });
}

void invalid(const Saved& saved) {
    const auto def    = definition();
    const auto id     = saved.run->trajectory_id;
    const auto output = saved.run->output;
    auto       broken = saved;
    broken.run.reset();
    reject("incomplete", [&] { resume(def, id, broken, output, validate); });
    broken = saved;
    broken.state.reset();
    reject("incomplete", [&] { resume(def, id, broken, output, validate); });
    broken = saved;
    broken.state->particles.momentum.clear();
    reject("method state", [&] { resume(def, id, broken, output, validate); });
    broken                                     = saved;
    broken.definition->system.physical_mass[0] = 7;
    reject("incompatible", [&] { resume(def, id, broken, output, validate); });
    broken = saved;
    broken.definition->dt *= 2;
    reject("incompatible", [&] { resume(def, id, broken, output, validate); });
    broken            = saved;
    broken.run->phase = Phase::failed;
    reject("committed", [&] { resume(def, id, broken, output, validate); });
    broken = saved;
    ++broken.run->output.samples;
    reject("output progress", [&] { resume(def, id, broken, output, validate); });
    reject("incompatible", [&] { resume(def, id + 1, saved, output, validate); });
    reject("output progress", [&] { resume(def, id, saved, {3, 4}, validate); });
    auto live       = resume(def, id, saved, output, validate);
    auto other_seed = def;
    ++other_seed.seed;
    reject("seed", [&] { make_checkpoint(other_seed, live, validate); });
    live.run.phase = Phase::updating;
    reject("committed", [&] { make_checkpoint(def, live, validate); });
}

void import(const Saved& saved) {
    auto def                 = definition();
    def.seed                 = 423;
    const auto&          old = *saved.state;
    InitialConfiguration source{old.particles.position, old.particles.momentum, old.cell};
    RestartInput         selection{Start::import, "test", false, true};
    const auto           initialize = [](const InitialConfiguration& in, RandomEngine& rng) {
        State fresh;
        fresh.particles.position = in.position;
        fresh.particles.momentum = in.momentum.empty() ? Array{static_cast<Real>(rng())} : in.momentum;
        if (!in.cell.empty()) { fresh.cell = in.cell; }
        return fresh;
    };
    const Live fresh    = import_initial(def, 9, source, selection, initialize);
    auto       expected = make_random_engine(def.seed, 9);
    const auto draw     = expected();
    check(fresh.run.phase == Phase::initial && fresh.run.trajectory_id == 9 && fresh.run.next_step == 1 &&
              fresh.run.rng == expected && !fresh.run.output.samples && !fresh.run.output.last_sample,
          "import retained old progress or stream");
    check(fresh.state.particles.position == source.position && fresh.state.particles.momentum[0] == draw &&
              fresh.state.cell == old.cell && fresh.state.auxiliary == 7 && fresh.state.sum == 0 &&
              fresh.state.cached_gradient == 11,
          "import retained unspecified fields");
    selection.momentum = true;
    selection.cell     = false;
    const Live both    = import_initial(def, 9, source, selection, initialize);
    check(both.state.particles.momentum == source.momentum && both.state.cell == Array{5} &&
              both.run.rng == make_random_engine(def.seed, 9),
          "imported momenta consumed a draw");
    source.momentum.clear();
    reject("momentum", [&] { import_initial(def, 9, source, selection, initialize); });
}
}  // namespace

int main() {
    try {
        const auto saved = continuation();
        frame_progress();
        invalid(saved);
        import(saved);
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
