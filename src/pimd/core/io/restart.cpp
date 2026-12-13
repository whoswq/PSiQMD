#include "core/io/hdf5.h"
#include "core/io/trajectory.h"

namespace psiqmd::pimd {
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
    h5::File file(path.string());
    auto     definition = h5::read_header(file, "checkpoint");
    RunState run(definition.seed, h5::attribute<Step>(file, "trajectory_id"));
    run.next_step = h5::attribute<Step>(file, "next_step");
    run.output    = h5::progress(file);
    run.phase     = Phase::committed;
    validate_progress(definition.schedule, run);
    RandomWords words;
    h5::dataset<std::uint32_t>(file, "rng_state", {words.size()}).read(words.data());
    run.rng = deserialize_engine(words);

    MdState state(definition.system.ndof());
    checkpoint_fields(state, [&](const char* key, Array& values) {
        h5::dataset<Real>(file, key, {values.size()}).read(values.data());
    });
    validate_md_state(definition.system.ndof(), state);
    return {std::move(definition), std::move(run), std::move(state)};
}

void write_checkpoint(const fs::path& path, const RunDefinition& definition, const MdTrajectory& trajectory) {
    const auto  saved     = make_checkpoint(definition, trajectory, [](const RunDefinition& d, const MdState& state) {
        validate_md_state(d.system.ndof(), state);
    });
    const auto& run       = *saved.run;
    const auto& state     = *saved.state;
    const auto  temporary = path.string() + ".tmp";
    h5::File    file(temporary, h5::File::Excl);
    try {
        h5::write_header(file, "checkpoint", definition, run.trajectory_id);
        file.createAttribute("next_step", run.next_step);
        file.createDataSet("rng_state", serialize_engine(run.rng));
        checkpoint_fields(state, [&](const char* key, const Array& values) { file.createDataSet(key, values); });
        h5::publish(file, run.output);
        file.close();

        // Reopen through the production decoder, including dimensions, grid, seed and RNG cursor.
        const auto  verified = read_checkpoint(temporary);
        const auto& restored = *verified.state;
        if (verified.run->next_step != run.next_step || verified.run->trajectory_id != run.trajectory_id ||
            verified.run->rng != run.rng || encode_definition(*verified.definition) != encode_definition(definition) ||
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
}  // namespace psiqmd::pimd
