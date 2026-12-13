// Per-trajectory commit boundaries with an output tail newer than the saved step.
#include <chrono>
#include <fstream>

#include "check.h"
#include "core/io/trajectory.h"

namespace {
using namespace psiqmd::pimd;
namespace fs     = std::filesystem;
const auto input = R"({
  "system":{"reader":"smallmol"},"model":{"type":"smallmol","species":"#h2o"},
  "initialization":{"position":"reference","momentum":"thermal"},
  "solver":{"method":"md","nbead":1,"representation":"cartesian","action":"classical","integrator":"BAOAB","dt":"0.1 fs"},
  "thermostat":{"type":"langevin","temperature":"300 K","gamma":"0.01 fs^-1"},
  "control":{"type":"time_evolution","ntraj":1,"nstep":7,"initial_sample":true,"sample_interval":2},
  "estimators":["potential_energy","kinetic_energy","total_energy"],"random":{"seed":2026},
  "output":{"frame_interval":4,"checkpoint_interval":3}
})";

void exercise(const fs::path& root) {
    const auto parsed = parse_run_input(input);
    auto       d      = parsed.definition;
    check(compatible(decode_definition(encode_definition(d)), d), "definition changed");
    const auto   checkpoint = checkpoint_path(root, 0);
    const auto   trajectory = trajectory_path(root, 0);
    MdTrajectory live{RunState(d.seed, 0), MdState(9)};
    live.state.particles.position    = parsed.initial->position;
    live.state.force.gradient[0]     = 13;
    live.state.force.energy[0]       = 42;
    live.state.particles.momentum[0] = 11;
    live.run.rng.discard(9);
    TrajectoryWriter writer(root, d, 0);
    writer.record(0, live.state, 7);
    writer.record(2, live.state, 8);
    live.run.output    = {2, 2, 1, 0};
    live.run.next_step = 4;
    live.run.phase     = Phase::committed;
    writer.checkpoint(live);
    live.state.force.energy[0]       = 100;
    live.state.particles.momentum[0] = 1;
    writer.record(4, live.state, 9);
    live.run.output    = {3, 4, 2, 4};
    live.run.next_step = 5;
    // A failed temporary creation must not replace the last good checkpoint or touch an unrelated file.
    std::ofstream(checkpoint.string() + ".tmp") << "keep";
    reject<std::exception>("create", [&] { writer.checkpoint(live); });
    check(fs::file_size(checkpoint.string() + ".tmp") == 4, "clobbered temp");
    reject("nonfinite", [&] { writer.record(6, live.state, std::numeric_limits<Real>::infinity()); });
    writer.close();
    const auto previous = read_checkpoint(checkpoint);
    check(previous.run->next_step == 4 && previous.state->force.energy[0] == 42, "previous checkpoint lost");
    const auto imported = read_initial({Start::import, trajectory.string(), true}, d.system, 9);
    check(imported.momentum[0] == 1, "last valid frame");
    d.schedule.nstep               = 9;
    d.schedule.checkpoint_interval = 1;
    fs::create_directory(root / "new");
    TrajectoryWriter next(root / "new", d, 0);
    const auto       restored = next.restore(root);
    check(restored.run.rng == live.run.rng && restored.run.output.samples == 2 && restored.run.output.frames == 1 &&
              restored.state.force.gradient[0] == 13 && restored.state.particles.momentum[0] == 11,
          "saved state");
    next.close();
    check(read_initial({Start::import, trajectory_path(root / "new", 0).string(), true}, d.system, 0).momentum[0] == 11,
          "copied uncommitted tail");
    fs::resize_file(checkpoint, 12);
    reject<std::exception>("open", [&] { read_checkpoint(checkpoint); });
}
}  // namespace

int main() {
    const auto root = fs::temp_directory_path() /
                      ("pimd-hdf5-" + std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()));
    check(fs::create_directory(root), "temporary output");
    try {
        exercise(root);
    } catch (const std::exception& error) {
        std::cerr << root << ' ' << error.what() << '\n';
        return 1;
    }
    fs::remove_all(root);
}
