#pragma once

/**
 * @file MdSolverState.h
 * @brief Classical MD parameters and trajectory data shared by the solver, integrators and file readers.
 *
 * MdSolver owns one parameter set and a separate state for each active trajectory.
 * D counts Cartesian coordinates in atom order. All quantities use atomic units.
 */

#include <cstddef>
#include <functional>
#include <optional>
#include <string>

#include "core/state/PhaseSpace.h"
#include "core/state/Trajectory.h"
#include "core/types/array.h"
#include "core/types/scalar.h"
#include "solver/barostat/Barostat.h"
#include "solver/thermostat/Langevin.h"

namespace psiqmd::pimd {

/// One classical configuration and its last force evaluation. In NPT the cell
/// can change after evaluation. Bind views only after initialization or import.
struct MdState {
    explicit MdState(std::size_t ndof) : particles(ndof), force(1, ndof) {}

    ParticleState           particles;  ///< [D] positions in bohr and canonical momenta
    CellState               cell;       ///< [3,3] current cell in bohr, empty for isolated MD
    PhysicalResults         force;      ///< [1] energy and [1,D] positive gradient in hartree and hartree/bohr
    std::optional<NptState> npt;        ///< Per-trajectory pressure and piston records for NPT

    bool frozen_cell = false;  ///< Preserve an imported variable cell during fixed-cell MD
};

/// The group leader owns both the physical state and the run clock and random stream.
using MdTrajectory = Trajectory<MdState>;

/// Substeps exposed to the optional test observer after each operation.
enum class NptEvent {
    Kick,
    Drift,
    Cell,
    Piston,
    ParticleBath,
    PistonBath,
    Force,
    MomentumScale,
    PositionScale,
    FixedKick,
    FixedDrift
};
using NptObserver   = std::function<void(NptEvent)>;
using CellValidator = std::function<void(ConstView)>;

/// Immutable settings for one run. The system must keep the borrowed masses alive.
struct MdParameters {
    /// A fixed-cell NVT step and the duration used to prepare its Langevin bath.
    struct NvtSplit {
        const char* name;               ///< Canonical integrator name
        Real        particle_fraction;  ///< Duration of each particle bath call divided by dt

        /// Advance one step using the prepared bath and the trajectory's random stream.
        void (*advance)(const MdParameters& params, MdTrajectory& trajectory, const std::function<void()>& refresh);
    };

    /// One NPT step, its bath durations and the stages described in version 4 output.
    struct NptSplit {
        const char* name;               ///< Canonical integrator name
        Real        particle_fraction;  ///< Duration of each particle bath call divided by dt
        Real        piston_fraction;    ///< Duration of each piston bath call divided by dt

        /// Advance the step with one set of cell operations and a shared random stream.
        void (*advance)(const MdParameters& params, MdTrajectory& trajectory, const std::function<void()>& refresh,
                        const CellValidator& validate_cell, const NptObserver& observe);

        Step force_calls;             ///< Number of force evaluations in one full step
        bool final_cell_change;       ///< The cell changes after the last force evaluation
        bool pressure_at_end_volume;  ///< The last piston kick uses the final volume
    };

    MdParameters(ConstView masses, Real time_step, const std::string& method,
                 std::optional<LangevinInput>      thermostat_input = std::nullopt,
                 std::optional<BarostatParameters> barostat_input   = std::nullopt);

    const ConstView   mass;        ///< [D] physical masses in electron masses
    const Real        dt;          ///< Full step in atomic time
    const Real        half_dt;     ///< dt / 2
    const std::string integrator;  ///< Canonical name after resolving the one-bead alias

    const std::optional<LangevinInput>      thermostat;  ///< Particle bath settings for NVT and NPT
    const std::optional<BarostatParameters> barostat;    ///< External load and piston settings for NPT

    // Both descriptors are null for velocity Verlet.
    const NvtSplit* const nvt_split;  ///< Fixed-cell particle bath and step, null outside NVT
    const NptSplit* const npt_split;  ///< Variable-cell step and output stages, null outside NPT

    // Each propagator uses the duration of one bath substep in the chosen splitting.
    const std::optional<Langevin> bath;         ///< Particle momenta, [D]
    const std::optional<Langevin> piston_bath;  ///< Piston momenta, [1] or [3,3]
};

/// Check array sizes and values after allocating or replacing a trajectory.
void validate_md_state(std::size_t ndof, const MdState& state);

/// Check values in bound arrays whose sizes stay fixed during propagation.
void validate_md_values(const MdState& state);

/// Evaluate the current particles and cell once, then initialize pressure and the
/// propagation snapshot from the live piston without advancing either bath.
void initialize_npt(const MdParameters& params, MdState& state, const std::function<void()>& refresh);

/// Check cell geometry, both piston arrays and the last pressure record.
void validate_npt_state(const BarostatParameters& params, const MdState& state);

/// Sum p_i^2 / (2 m_i) over particle coordinates, in hartree.
Real kinetic_energy(const MdParameters& params, const MdState& state);

}  // namespace psiqmd::pimd
