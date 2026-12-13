// Format-independent continuation and initial-data import. No live views or scratch in saved state.
#pragma once

#include <utility>

#include "core/control/trajectory.h"
#include "core/state/system.h"

namespace psiqmd::pimd {

enum class Start { fresh, resume, import };

struct RestartInput {
    Start       mode = Start::fresh;
    std::string file;
    bool        momentum = false;  // import only
    bool        cell     = false;  // import only
};

// State is the method's complete owning payload, including any extended variables,
// stage-specific forces, cached random draws and statistics required for continuation.
template <class State>
struct Trajectory {
    RunState run;
    State    state;
};

// A reader populates a section only after decoding all its required fields.
// Never synthesize a missing RNG, progress record or parameter from new defaults.
template <class Definition, class State>
struct Checkpoint {
    std::optional<Definition> definition;
    std::optional<RunState>   run;
    std::optional<State>      state;
};

// Validate the method's own dimensions, auxiliary state and cache stage before publication.
template <class Definition, class State, class Validate>
Checkpoint<Definition, State> make_checkpoint(const Definition& definition, const Trajectory<State>& trajectory,
                                              Validate&& validate) {
    if (trajectory.run.run_seed != definition.seed) { throw std::invalid_argument("inconsistent checkpoint seed"); }
    validate_progress(definition.schedule, trajectory.run);
    validate(definition, trajectory.state);
    return {definition, trajectory.run, trajectory.state};
}

// Construct a new object only after checking the source and the existing output prefix.
// The reader must verify trajectory identity, fields and time grid in that prefix.
// Supply compatible(saved, requested) in the namespace of Definition for method-specific checks.
template <class Definition, class State, class Validate>
Trajectory<State> resume(const Definition& definition, std::uint64_t trajectory_id,
                         const Checkpoint<Definition, State>& saved, const OutputProgress& output,
                         Validate&& validate) {
    if (!saved.definition || !saved.run || !saved.state) { throw std::invalid_argument("incomplete checkpoint"); }
    const auto& run = *saved.run;
    if (run.trajectory_id != trajectory_id || run.run_seed != definition.seed ||
        !compatible(*saved.definition, definition)) {
        throw std::invalid_argument("incompatible trajectory or run definition");
    }
    validate_progress(saved.definition->schedule, run);
    validate_progress(definition.schedule, run);
    if (run.output.samples != output.samples || run.output.last_sample != output.last_sample ||
        run.output.frames != output.frames || run.output.last_frame != output.last_frame) {
        throw std::invalid_argument("checkpoint disagrees with existing output progress");
    }
    validate(definition, *saved.state);
    return {run, *saved.state};
}

// Import only requested Cartesian fields into a new segment. Initialization builds the
// destination representation and any omitted variables with the new trajectory stream.
template <class Definition, class Initialize>
auto import_initial(const Definition& definition, std::uint64_t trajectory_id, const InitialConfiguration& source,
                    const RestartInput& selection, Initialize&& initialize) {
    if (selection.mode != Start::import) { throw std::invalid_argument("expected initial import mode"); }
    InitialConfiguration selected{source.position, {}, {}};
    if (selection.momentum) {
        if (source.momentum.empty()) { throw std::invalid_argument("missing imported momentum"); }
        selected.momentum = source.momentum;
    }
    if (selection.cell) {
        if (source.cell.empty()) { throw std::invalid_argument("missing imported cell"); }
        selected.cell = source.cell;
    }
    selected.validate(definition.system);
    RunState run(definition.seed, trajectory_id);
    auto     state = initialize(std::as_const(selected), run.rng);
    return Trajectory<decltype(state)>{std::move(run), std::move(state)};
}

}  // namespace psiqmd::pimd
