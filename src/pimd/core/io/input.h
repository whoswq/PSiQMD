// Startup counts and typed run parameters from the original JSON bytes. No file access.
#pragma once

#include <map>
#include <optional>

#include "core/control/schedule.h"
#include "core/state/system.h"

namespace psiqmd::pimd {

// Missing trajectory and bead counts default to one. Only hybrid mode supplies a rank count.
struct LayoutCounts {
    int                ntraj;
    int                nbead;
    std::optional<int> ranks_per_trajectory;
};

// Extract only the layout from the original JSON bytes, leaving the snapshot intact.
LayoutCounts parse_layout(const std::string& snapshot);

enum class Representation { cartesian, primitive, staging, normal_mode };

// The inline reader supports named scalar parameters in atomic units. More elaborate
// model readers can build typed parameters independently of both System and Model.
struct ModelInput {
    std::string                 type;
    std::map<std::string, Real> parameters;
};

struct SolverInput {
    std::string    method;
    int            nbead;
    Representation representation;
    std::string    action;
    std::string    integrator;
    Real           dt;  // atomic time
};

// Values that define one stream and its observations. Layout and initial conditions
// are separate so a continuation can change rank grouping without changing physics.
struct RunDefinition {
    System                   system;
    ModelInput               model;
    SolverInput              solver;
    std::vector<std::string> estimators;  // ordered output fields
    Schedule                 schedule;
    std::uint64_t            seed;
};

enum class Start { fresh, resume, import };

struct RestartInput {
    Start       mode = Start::fresh;
    std::string file;
    bool        momentum = false;  // import only
    bool        cell     = false;  // import only
};

struct RunInput {
    RunDefinition                       definition;
    std::optional<InitialConfiguration> initial;
    RestartInput                        restart;
    int                                 ntraj;
    std::optional<int>                  ranks_per_trajectory;  // hybrid only, resolved against WORLD at startup

    // Reuse the parsed counts for grouping without parsing the snapshot again.
    LayoutCounts layout() const { return {ntraj, definition.solver.nbead, ranks_per_trajectory}; }
};

// Syntax and method-independent invariants only. Named components must be bound before execution.
RunInput parse_run_input(const std::string& snapshot);

// Compare actual scientific fields. The terminal step and checkpoint cadence may change.
bool compatible(const RunDefinition& saved, const RunDefinition& requested);

}  // namespace psiqmd::pimd
