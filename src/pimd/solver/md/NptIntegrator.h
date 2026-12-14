#pragma once

/**
 * @file NptIntegrator.h
 * @brief Classical NPT splittings and the force and pressure stages they retain.
 */

#include <functional>
#include <optional>
#include <string>

#include "core/math/Matrix3.h"
#include "solver/barostat/Barostat.h"
#include "solver/md/MdSolverState.h"

namespace psiqmd::pimd {

/// Substeps for one NPT step. The caller keeps the parameters, trajectory and
/// callbacks alive until the split finishes. Kicks, cell and scale operations
/// use half a step. Each bath uses the duration prepared for this splitting.
class NptOperations {
   public:
    NptOperations(const MdParameters& params, MdTrajectory& trajectory, const std::function<void()>& refresh,
                  const CellValidator& validate_cell, const NptObserver& observe);

    Real dt() const { return params_.dt; }
    Real half_dt() const { return params_.half_dt; }

    void kick();
    void drift(Real duration);  ///< Particle drift for the given duration in atomic time
    void cell();
    void piston();
    void particle_bath();
    void piston_bath();
    void force();

    // Separate the physical motion from the cell scaling in U_Middle.
    void fixed_kick();
    void fixed_drift();
    void momentum_scale();
    void position_scale();

   private:
    void                   emit(NptEvent event) const;
    void                   physical_kick();
    Real                   position_exponent(Real dt) const;
    Real                   momentum_exponent() const;
    const MatrixEvolution& position_map(Real duration);
    MatrixEvolution        momentum_map() const;

    const MdParameters&       params_;    ///< Masses, time step and prepared baths
    const BarostatParameters& barostat_;  ///< Pressure drive and cell constraints
    MdState&                  state_;     ///< Particles, cell and force buffers
    NptState&                 npt_;       ///< Live piston, propagation snapshot and stage records
    RunState&                 run_;       ///< Local step and random stream shared by both baths

    const std::function<void()>& refresh_;   ///< Overwrites energy, gradient and virial
    const CellValidator&         validate_;  ///< Checks the changed cell without evaluating the force
    const NptObserver&           observe_;   ///< Optional substep observer

    // A flexible piston bath leaves the snapshot unchanged. A piston kick replaces it.
    std::optional<MatrixEvolution> position_map_;      ///< [3,3] exponential and phi1 of the scaled strain rate
    Real                           map_duration_ = 0;  ///< Cached duration in atomic time
    Step                           force_count_  = 0;  ///< Completed force evaluations in this step
    Step                           piston_count_ = 0;  ///< Completed piston kicks in this step
};

/// Resolve a canonical name once. The returned descriptor has static lifetime.
const MdParameters::NptSplit& select_npt_split(const std::string& name);

/// The caller sets run.next_step, starting at one. refresh overwrites U, positive gradient and D in
/// place. validate_cell checks model geometry after each cell change without a force call.
void integrate_npt_step(const MdParameters& params, MdTrajectory& trajectory, const std::function<void()>& refresh,
                        const CellValidator& validate_cell, const NptObserver& observe = {});

}  // namespace psiqmd::pimd
