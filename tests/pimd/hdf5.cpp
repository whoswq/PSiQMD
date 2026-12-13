// Per-trajectory commit boundaries with an output tail newer than the saved step.
#include <chrono>
#include <fstream>

#include "check.h"
#include "solver/md/io/format.h"
#include "solver/md/io/trajectory.h"

namespace {
using namespace psiqmd::pimd;
using namespace psiqmd::pimd::md_io;
namespace fs     = std::filesystem;
const auto input = R"({
  "system":{"reader":"smallmol"},"model":{"type":"smallmol","species":"#h2o"},
  "initialization":{"position":"reference","momentum":"thermal"},
  "solver":{"method":"md","nbead":1,"representation":"cartesian","action":"classical","integrator":"BAOAB","dt":"0.1 fs"},
  "thermostat":{"type":"langevin","temperature":"300 K","gamma":"0.01 fs^-1"},
  "control":{"type":"time_evolution","ntraj":1,"nstep":7,"initial_sample":true,"sample_interval":2},
  "estimators":["potential_energy","kinetic_energy","total_energy"],"random":{"seed":2026},
  "output":{"frame_fields":["position","momentum","gradient"],"frame_interval":4,"checkpoint_interval":3}
})";

void primitives(const fs::path& path) {
    auto        file = h5::create_file(path);
    const Array values{1.25, -2.5};
    h5::write_attribute(file, "kind", std::string("test"));
    {
        auto scalar = h5::create_scalar_series<Step>(file, "step", 2);
        auto vector = h5::create_vector_series(file, "pair", 2, 2);
        h5::write_scalar(scalar, 1, Step{42});
        h5::write_vector(vector, 1, values);
        reject("width", [&] { h5::write_vector(vector, 1, ConstView(values).first(1)); });
        reject("shape", [&] { h5::write_dataset(file, "bad", {1}, values); });
    }
    h5::write_dataset(file, "all", {1, 2}, values);
    file.close();
    auto source = h5::open_file_readonly(path);
    check(h5::read_attribute<std::string>(source, "kind") == "test", "attribute");
    h5::ScalarSeries<Step> scalar(source, "step", {2}, h5::Access::open);
    h5::VectorSeries       vector(source, "pair", {2, 2}, h5::Access::open);
    Array                  row(2), whole(2);
    h5::read_vector(vector, 1, row);
    h5::read_dataset(source, "all", {1, 2}, whole);
    check(h5::read_scalar(scalar, 1) == 42 && row == values && whole == values, "HDF5 row and array round trip");
    reject("width", [&] { h5::read_vector(vector, 1, View(row).first(1)); });
    reject("shape", [&] { h5::ScalarSeries<Real> wrong(source, "pair", {2}, h5::Access::open); });
}

void exercise(const fs::path& root) {
    const auto root_json = input::read_json(input);
    const auto parsed    = read_md_input(root_json, input::read_layout(root_json, input::InputMode::run));
    auto       d         = parsed.definition;
    d.estimators         = {"total_energy", "potential_energy", "kinetic_energy"};
    check(compatible(decode_definition(encode_definition(d)), d), "definition changed");
    auto alternate            = input::read_json(encode_definition(d));
    alternate["solver"]["dt"] = "0.1 fs";
    reject("invalid MD file definition", [&] { decode_definition(alternate.dump()); });
    alternate["solver"]["dt"] = d.dt;
    alternate["system"]       = {
        {"reader",   "smallmol"     },
        {"isotopes", {"H", "O", "H"}}
    };
    reject("invalid MD file definition", [&] { decode_definition(alternate.dump()); });
    const auto   checkpoint = checkpoint_path(root, 0);
    const auto   trajectory = trajectory_path(root, 0);
    MdTrajectory live{RunState(d.seed, 0), MdState(9)};
    live.state.particles.position    = parsed.initial->position;
    live.state.force.gradient[0]     = 13;
    live.state.force.energy[0]       = 42;
    live.state.particles.momentum[0] = 11;
    live.run.rng.discard(9);
    auto invalid = d;
    invalid.frame_fields.clear();
    reject("frame_fields", [&] { TrajectoryWriter bad(root, invalid, 0); });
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
    check(previous.history.energies == Array{50, 42, 8}, "checkpoint estimator order");
    check(previous.run->next_step == 4 && previous.state->force.energy[0] == 42, "previous checkpoint lost");
    const auto imported = read_initial({Start::import, trajectory.string(), true}, d, 9);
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
    check(read_initial({Start::import, trajectory_path(root / "new", 0).string(), true}, d, 0).momentum[0] == 11,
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
        primitives(root / "generic.h5");
        exercise(root);
    } catch (const std::exception& error) {
        std::cerr << root << ' ' << error.what() << '\n';
        return 1;
    }
    fs::remove_all(root);
}
