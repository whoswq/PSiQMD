#pragma once

/**
 * @file Initialization.h
 * @brief Read Cartesian initial data or a file source for each trajectory.
 *
 * The solver loads the selected state before evaluating the initial force.
 */

#include <optional>
#include <string>

#include "core/control/Schedule.h"
#include "core/evaluation/AbstractModel.h"
#include "core/io/input.h"
#include "core/state/System.h"

namespace psiqmd::pimd {

/// Select one source of the initial positions and momenta.
struct Initialization {
    std::optional<InitialConfiguration> initial;         ///< Explicit Cartesian state in atomic units
    std::optional<Real>                 thermal_energy;  ///< k_B T in hartree for Maxwell sampling

    std::string restart_file;         ///< Checkpoint directory, checkpoint file or trajectory file
    bool        restore_rng = false;  ///< Read the checkpoint engine before the first step

    /// Borrow the solver's model for a reference start only. The leader
    /// resolves trajectory-dependent positions before sampling the momenta.
    const AbstractModel* reference_source = nullptr;
    Array                positions(Step trajectory, std::size_t beads, std::size_t ndof) const;
};

/// Parse a fresh start or file import, keeping the selected model alive through propagation.
void read_start(const input::Json& root, Initialization& options, const System& system, const AbstractModel* model,
                std::optional<Real> bath_temperature);

/// Read the time evolution and output intervals in full steps.
Schedule read_schedule(const input::Json& control, const input::Json& output);

/// Effective time-evolution controls for trajectory and checkpoint headers.
input::Json encode_control(const Schedule& schedule);

}  // namespace psiqmd::pimd
