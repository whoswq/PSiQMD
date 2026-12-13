// Typed ring-polymer inputs for setup and operation binding. No production propagator yet.
#pragma once

#include "model/registry.h"
#include "solver/initialization.h"
#include "solver/thermostat/langevin.h"

namespace psiqmd::pimd::ring {

enum class Representation { primitive, staging, normal_mode };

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
    System                       system;
    ModelDefinition              model;
    SolverInput                  solver;
    std::vector<std::string>     estimators;  // ordered output fields
    Schedule                     schedule;
    std::uint64_t                seed;
    std::optional<LangevinInput> thermostat;
};

struct RunInput : Initialization {
    RunDefinition      definition;
    int                ntraj;
    std::optional<int> ranks_per_trajectory;
    LayoutCounts       layout() const { return {ntraj, definition.solver.nbead, ranks_per_trajectory, true}; }
};
RunInput parse_run_input(const std::string& snapshot);
bool     compatible(const RunDefinition& saved, const RunDefinition& requested);
}  // namespace psiqmd::pimd::ring
