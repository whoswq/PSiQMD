// Declarative fixture for testing control with unregistered models and integrators.
#pragma once

#include "model/ModelFactory.h"
#include "solver/pathintegral/Representation.h"
#include "solver/Initialization.h"
#include "solver/thermostat/Langevin.h"

namespace psiqmd::pimd::pathintegral {



// Coordinate representation and propagation options for the whole path.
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
    input::Json                  model;
    SolverInput                  solver;
    std::vector<std::string>     estimators;  // ordered output fields
    Schedule                     schedule;
    std::uint64_t                seed;
    std::optional<LangevinInput> thermostat;
};

// Initial data and batch layout for one parsed path integral fixture.
struct RunInput : Initialization {
    RunDefinition      definition;
    int                ntraj;
    std::optional<int> ranks_per_trajectory;
    LayoutCounts       layout() const { return {ntraj, definition.solver.nbead, ranks_per_trajectory, true}; }
};
RunInput parse_run_input(const std::string& snapshot);

}  // namespace psiqmd::pimd::pathintegral
