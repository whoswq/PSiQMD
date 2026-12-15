#pragma once

/**
 * @file MdInput.h
 * @brief Resolve classical MD settings and file columns once per run, in atomic units.
 */

#include <array>
#include <cstddef>
#include <optional>

#include "core/control/Schedule.h"
#include "core/evaluation/AbstractModel.h"
#include "core/io/input.h"
#include "core/state/System.h"
#include "solver/Initialization.h"
#include "solver/barostat/Barostat.h"
#include "solver/md/MdSolverState.h"

namespace psiqmd::pimd {

/// Column order for the header and the corresponding MdIO datasets.
struct MdOutputOptions {
    static constexpr std::array<const char*, 3> energy_names{"potential_energy", "kinetic_energy", "total_energy"};
    static constexpr std::array<const char*, 3> frame_names{"position", "momentum", "gradient"};

    std::size_t             ndof            = 0;      ///< Cartesian row width
    Real                    dt              = 0;      ///< Time per step in atomic units
    bool                    cutoff_pressure = false;  ///< Record the mechanical cutoff correction for NPT
    bool                    periodic        = false;  ///< Import the cell for a periodic target
    std::optional<CellMode> piston;                   ///< Pressure control of the target run, absent for fixed cells
    Step                    sample_capacity = 0;      ///< Allocated rows including any initial sample
    std::optional<Step>     frame_capacity;           ///< Absent when no frame columns are selected

    std::array<bool, energy_names.size()> energies{};  ///< Selected particle energies
    std::array<bool, frame_names.size()>  frames{};    ///< Selected Cartesian arrays
    input::Json definition;  ///< File header template before adding the trajectory's cell and random stream
};

/// Prepared settings for MdSolver. The system owns the masses borrowed by parameters.
struct MdInput {
    MdInput(const input::Json& root, const System& system, const AbstractModel& model);

    MdParameters    parameters;      ///< Integrator and prepared baths
    Schedule        schedule;        ///< Effective steps and intervals
    Initialization  start;           ///< Explicit data or file import settings
    Array           reference_cell;  ///< Model cell [3,3] in bohr, row-major, empty for isolated systems
    MdOutputOptions output;          ///< Validated fields shared by all trajectories
};

/// Prepare the integrator and baths independently of the initial state and output.
MdParameters read_md_parameters(const input::Json& root, const System& system, Real cutoff_coefficient = 0);

}  // namespace psiqmd::pimd
