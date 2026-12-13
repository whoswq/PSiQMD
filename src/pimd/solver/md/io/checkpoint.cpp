#include "solver/md/io/format.h"
#include "solver/md/io/trajectory.h"

namespace psiqmd::pimd::md_io {

namespace fs = std::filesystem;
namespace {

// Field order mirrors the single-bead physical subset of opendf pimd_checkpoint.
template <class State, class Visit>
void checkpoint_fields(State& state, Visit visit) {
    visit("position", state.particles.position);
    visit("momentum", state.particles.momentum);
    visit("potential_energy", state.force.energy);
    visit("gradient", state.force.gradient);
}

}  // namespace

MdCheckpoint read_checkpoint(const fs::path& path) {
    auto     file       = h5::open_file_readonly(path);
    auto     definition = read_header(file, "checkpoint");
    RunState run(definition.seed, h5::read_attribute<Step>(file, "trajectory_id"));
    run.next_step = h5::read_attribute<Step>(file, "next_step");
    run.output    = progress(file);
    run.phase     = Phase::committed;
    validate_committed_step(definition.schedule, run);
    RandomWords words;
    h5::read_dataset(file, "rng_state", {words.size()}, words);
    run.rng = deserialize_engine(words);

    MdState state(definition.system.ndof());
    checkpoint_fields(state,
                      [&](const char* key, Array& values) { h5::read_dataset(file, key, {values.size()}, values); });
    // Each field was decoded into a fixed-size array after checking the dataset shape.
    validate_md_values(state);
    HistoryEnd history;
    if (run.output.samples) {
        history.energies.resize(definition.estimators.size());
        h5::read_dataset(file, "last_sample", {history.energies.size()}, history.energies);
    }
    if (run.output.frames) {
        history.frame.resize(checked_product(definition.frame_fields.size(), definition.system.ndof()));
        h5::read_dataset(file, "last_frame", {definition.frame_fields.size(), definition.system.ndof()}, history.frame);
    }
    return {
        {std::move(definition), std::move(run), std::move(state)},
        std::move(history)
    };
}

void TrajectoryWriter::write_checkpoint(const fs::path& path, const MdDefinition& definition,
                                        const std::string& encoded, const MdTrajectory& trajectory,
                                        const HistoryEnd& history) {
    // Synchronous serialization borrows the committed state until verification finishes.
    const auto& run   = trajectory.run;
    const auto& state = trajectory.state;
    if (run.run_seed != definition.seed) { throw std::invalid_argument("inconsistent checkpoint seed"); }
    validate_committed_step(definition.schedule, run);
    validate_md_values(state);
    const auto temporary = path.string() + ".tmp";
    auto       file      = h5::create_file(temporary);
    try {
        write_header(file, "checkpoint", definition, encoded, run.trajectory_id);
        h5::write_attribute(file, "next_step", run.next_step);
        const auto words = serialize_engine(run.rng);
        h5::write_dataset(file, "rng_state", {words.size()}, words);
        checkpoint_fields(state, [&](const char* key, const Array& values) {
            h5::write_dataset(file, key, {values.size()}, values);
        });
        if (run.output.samples) { h5::write_dataset(file, "last_sample", {history.energies.size()}, history.energies); }
        if (run.output.frames) {
            h5::write_dataset(file, "last_frame", {definition.frame_fields.size(), definition.system.ndof()},
                              history.frame);
        }
        ProgressWriter(file, run.output);
        file.close();

        // Reopen through the production decoder, including dimensions, grid, seed and RNG cursor.
        const auto  verified = read_checkpoint(temporary);
        const auto& restored = *verified.state;
        if (verified.run->next_step != run.next_step || verified.run->trajectory_id != run.trajectory_id ||
            verified.run->rng != run.rng || verified.history.energies != history.energies ||
            verified.history.frame != history.frame || encode_definition(*verified.definition) != encoded ||
            restored.particles.position != state.particles.position ||
            restored.particles.momentum != state.particles.momentum || restored.force.energy != state.force.energy ||
            restored.force.gradient != state.force.gradient) {
            throw std::runtime_error("checkpoint verification failed");
        }
        fs::rename(temporary, path);
    } catch (...) {
        std::error_code ignored;
        fs::remove(temporary, ignored);
        throw;
    }
}
}  // namespace psiqmd::pimd::md_io
