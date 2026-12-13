// Classical MD setup in atomic units. The definition excludes initial data and MPI layout.
#pragma once

#include "core/evaluation/model.h"
#include "solver/initialization.h"
#include "solver/thermostat/langevin.h"

namespace psiqmd::pimd {

struct MdDefinition {
    System                       system;
    ModelDefinition              model;
    std::string                  integrator;
    Real                         dt;
    std::vector<std::string>     estimators;    // sample columns in input order
    std::vector<std::string>     frame_fields;  // selected columns in Cartesian field order
    Schedule                     schedule;
    std::uint64_t                seed;
    std::optional<LangevinInput> thermostat;
};

struct MdInput : Initialization {
    MdDefinition definition;
};

MdInput      read_md_input(const input::Json& root, const LayoutCounts& layout);
MdDefinition read_md_definition(const input::Json& root, int nbead);
bool         compatible(const MdDefinition& saved, const MdDefinition& requested);

}  // namespace psiqmd::pimd
