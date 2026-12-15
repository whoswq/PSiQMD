// Verify independent restart data, atomic replacement and last-frame selection.
#include <chrono>
#include <fstream>
#include <utility>

#include "../check.h"
#include "core/io/hdf5_io.h"
#include "model/ModelFactory.h"
#include "solver/md/io/MdIO.h"
#include "solver/md/io/MdInput.h"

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
  "output":{"frame_fields":["position","momentum","gradient"],"frame_interval":4,"checkpoint_interval":3}
})";

void primitives(const fs::path& path) {
    auto        file = h5::create_file(path);
    const Array values{1.25, -2.5};
    // A JSON definition can exceed the 64 KiB compact attribute limit for fixed strings.
    const auto definition = std::string(R"({"label":"Å","note":")") + std::string(65536, 'x') + R"("})";
    h5::write_attribute(file, "definition", definition);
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
    auto       source = h5::open_file_readonly(path);
    const auto type   = source.getAttribute("definition").getDataType();
    check(type.isVariableStr() && H5Tget_cset(type.getId()) == H5T_CSET_UTF8, "expected variable-length UTF-8");
    check(h5::read_attribute<std::string>(source, "definition") == definition, "truncated JSON definition");
    const auto scalar = h5::open_scalar_series<Step>(source, "step", 2);
    const auto vector = h5::open_vector_series(source, "pair", 2);
    check(vector.extent(0) == 2, "inferred vector rows");
    Array row(2);
    Array whole(2);
    h5::read_vector(vector, 1, row);
    h5::read_dataset(source, "all", {1, 2}, whole);
    check(h5::read_scalar(scalar, 1) == 42 && row == values && whole == values, "HDF5 row and array round trip");
    reject("width", [&] { h5::read_vector(vector, 1, View(row).first(1)); });
    reject("shape", [&] { h5::open_scalar_series<Real>(source, "pair", 2); });
    reject("shape", [&] { h5::open_vector_series(source, "pair", 2, 1); });
    reject("shape", [&] { h5::open_vector_series(source, "pair", 1); });
    reject("shape", [&] { h5::open_vector_series(source, "step", 1); });
    reject("type", [&] { h5::open_scalar_series<Real>(source, "step", 2); });
}

void exercise(const fs::path& root) {
    const auto   root_json = input::read_json(input);
    auto         model     = create_model(root_json.at("model"));
    const auto   system    = read_model_system(root_json.at("system"), *model);
    MdInput      settings(root_json, system, *model);
    MdIO         writer(std::move(settings.output), root);
    MdTrajectory live{RunState(2026, 0), MdState(9)};
    live.state.particles.position    = model->reference_position();
    live.state.particles.momentum[0] = 11;
    live.run.rng.discard(9);
    writer.open(live, false);
    writer.record({0, 0, 0}, live.state, {42, 7, 49});
    reject<std::logic_error>("committed", [&] { writer.write_checkpoint(live); });
    live.run.next_step = 4;
    live.run.phase     = Phase::committed;
    writer.write_checkpoint(live);
    live.state.particles.momentum[0] = 1;
    writer.record({2, 1, std::nullopt}, live.state, {42, 8, 50});
    writer.record({4, 2, 1}, live.state, {42, 9, 51});
    live.run.next_step    = 5;
    const auto checkpoint = root / "checkpoint_000000.h5";
    std::ofstream(checkpoint.string() + ".tmp") << "keep";
    reject<std::exception>("create", [&] { writer.write_checkpoint(live); });
    check(fs::file_size(checkpoint.string() + ".tmp") == 4, "clobbered temporary file");
    writer.close();

    Initialization start;
    start.restart_file = (root / "trajectory_000000.h5").string();
    MdTrajectory restored{RunState(0, 0), MdState(9)};
    writer.read_initial_state(start, restored);
    check(restored.state.particles.momentum[0] == 1 && restored.run.rng == make_random_engine(0, 0), "last frame");
    start.restart_file = root.string();
    start.restore_rng  = true;
    writer.read_initial_state(start, restored);
    check(restored.run.next_step == 1 && restored.run.output.samples == 0 && restored.run.rng == live.run.rng &&
              restored.state.particles.momentum[0] == 11,
          "previous checkpoint lost or segment not reset");
    // A caller can pass a new state on each record. A short array must never publish a row.
    writer.open({RunState(2026, 1), MdState(9)}, false);
    reject("width", [&] { writer.record({0, 0, 0}, MdState(8), {42, 7, 49}); });
    writer.close();
    auto failed = h5::open_file_readonly(root / "trajectory_000001.h5");
    check(h5::read_attribute<Step>(failed, "valid_sample_count") == 0 &&
              h5::read_attribute<Step>(failed, "valid_frame_count") == 0,
          "short frame published a partial record");

    fs::resize_file(checkpoint, 12);
    reject<std::exception>("open", [&] { writer.read_initial_state(start, restored); });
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
