#pragma once

/**
 * @file PimdNptIntegrator.h
 * @brief Pressure-controlled propagation of a closed path with a shared periodic cell.
 */

#include <string>

#include "core/evaluation/Evaluation.h"
#include "solver/barostat/CellUpdate.h"
#include "solver/pathintegral/PimdSolverState.h"

namespace psiqmd::pimd::pathintegral {

/// Borrow the live path and force bindings for one complete split. A cell-only
/// substep retains the previous force until the next explicit force operation.
class NptOperations {
   public:
    static constexpr bool has_springs = true;

    NptOperations(const PimdParameters& params, PimdTrajectory& trajectory, Evaluation& primary, Evaluation& probes);

    Real dt() const;
    Real half_dt() const;

    void force();
    void kick();
    void drift(Real duration);
    void cell();
    void piston();
    void particle_bath();
    void piston_bath();

    // Separate physical and spring impulses from cell scaling in the U splits.
    void position_scale();
    void momentum_scale();
    void fixed_kick();
    void spring_kick();
    void fixed_drift();
    void cayley_half();

   private:
    void apply_gradient(ConstView gradient);
    void free_drift(std::size_t begin, Real duration);

    // Translate every bead of each particle by the same lattice vector.
    void wrap_anchor();

    const PimdParameters& params_;            ///< Borrowed settings and prepared baths
    PimdTrajectory&       trajectory_;        ///< Live path and random stream
    PimdState&            state_;             ///< Physical and propagation arrays of this trajectory
    Evaluation&           primary_;           ///< Bound to the physical bead coordinates
    Evaluation&           probes_;            ///< Separate force probes for the action
    std::size_t           coupled_;           ///< Number of coupled components from row zero onward
    CellUpdate            cell_update_;       ///< Exact subflows over the coupled rows
    Step                  force_count_  = 0;  ///< Force ordinal within this step
    Step                  piston_count_ = 0;  ///< Piston impulse ordinal within this step
};

/// Resolve the full step and bath durations once, including the independent U_BCOCB step.
const NptSplit& select_npt_split(const std::string& name);

/// Set the pressure record and propagation piston after the initial force evaluation.
void initialize_pressure(const PimdParameters& params, PimdState& state);

/// Advance one complete step. The primary binding must track the trajectory's current cell.
/// Probes use disjoint scratch arrays and never replace the propagation force.
void integrate_npt(const PimdParameters& params, PimdTrajectory& trajectory, Evaluation& primary, Evaluation& probes);

}  // namespace psiqmd::pimd::pathintegral
