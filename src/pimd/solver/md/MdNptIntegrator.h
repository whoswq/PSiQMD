#pragma once

/**
 * @file MdNptIntegrator.h
 * @brief Classical NPT splittings and the force and pressure stages they retain.
 */

#include <string>

#include "core/evaluation/Evaluation.h"
#include "solver/barostat/CellUpdate.h"
#include "solver/md/MdSolverState.h"

namespace psiqmd::pimd {

/// Substeps for one NPT step. The caller keeps the parameters, trajectory,
/// evaluation and observer alive until the split finishes. Kicks, cell and scale operations
/// use half a step. Each bath uses the duration prepared for this splitting.
class NptOperations {
   public:
    static constexpr bool has_springs = false;

    NptOperations(const MdParameters& params, MdTrajectory& trajectory, Evaluation& evaluation,
                  const NptObserver& observe);

    Real dt() const;
    Real half_dt() const;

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
    void                      emit(NptEvent event) const;
    void                      physical_kick();
    const MdParameters&       params_;    ///< Masses, time step and prepared baths
    const BarostatParameters& barostat_;  ///< Pressure drive and cell constraints
    MdState&                  state_;     ///< Particles, cell and force buffers
    NptState&                 npt_;       ///< Live piston, propagation snapshot and stage records
    RunState&                 run_;       ///< Local step and random stream shared by both baths

    Evaluation&        evaluation_;  ///< Overwrites energy, gradient and virial in the bound state
    const NptObserver& observe_;     ///< Optional substep observer

    CellUpdate cell_update_;       ///< Affine flows for the current piston snapshot
    Step       force_count_  = 0;  ///< Completed force evaluations in this step
    Step       piston_count_ = 0;  ///< Completed piston kicks in this step
};

/// Resolve a canonical name once. The returned descriptor has static lifetime.
const MdParameters::NptSplit& select_npt_split(const std::string& name);

/// The caller sets run.next_step, starting at one. Evaluation overwrites U, positive gradient and D in
/// place. validate_cell checks model geometry after each cell change without a force call.
void integrate_npt_step(const MdParameters& params, MdTrajectory& trajectory, Evaluation& evaluation,
                        const NptObserver& observe = {});

}  // namespace psiqmd::pimd
