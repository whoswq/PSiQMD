#pragma once

/**
 * @file MdSolver.h
 * @brief Bind a classical trajectory to its evaluator, schedule and output files.
 */

#include <cstdint>
#include <functional>
#include <optional>
#include <string>

#include "core/control/AbstractSolver.h"
#include "core/evaluation/AbstractModel.h"
#include "core/evaluation/GroupEvaluator.h"
#include "core/io/input.h"
#include "core/state/System.h"
#include "solver/Initialization.h"
#include "solver/md/MdSolverState.h"
#include "solver/md/io/MdIO.h"
#include "solver/md/io/MdInput.h"

namespace psiqmd::pimd {

/// The group leader prepares or restores the trajectory and selects a complete
/// fixed-cell or NPT step. AbstractSolver schedules checks, samples and checkpoints.
class MdSolver final : public AbstractSolver {
   public:
    /// The caller keeps the system, model and evaluator alive across all trajectory batches.
    MdSolver(const input::Json& root, const System& system, AbstractModel& model, GroupEvaluator& evaluator,
             const std::string& directory, std::uint64_t seed);
    const char* completion_message() const override { return "Classical MD completed."; }

   private:
    MdSolver(MdInput input, const System& system, AbstractModel& model, GroupEvaluator& evaluator,
             const std::string& directory, std::uint64_t seed);

    // The core time loop invokes these operations on the group leader.
    RunState& initialize_trajectory(Step id) override;
    void      advance_step(Step step) override;
    void      check_state() override;
    void      sample_observables(SamplePosition sample) override;
    void      write_checkpoint() override;
    void      finalize_trajectory() override;

    GroupEvaluator& evaluator_;  ///< Binds force requests to the active trajectory
    AbstractModel&  model_;      ///< Supplies the reference cell and checks cell changes

    const std::uint64_t seed_;        ///< Base seed for trajectory random streams
    const MdParameters  parameters_;  ///< Immutable across all trajectories in this run
    const int           primary_;     ///< Evaluator index for energy, gradient and optional affine derivative
    Initialization      start_;       ///< Initial data or checkpoint import settings
    MdIO                files_;       ///< Trajectory and checkpoint files for the active leader

    // Release the bound evaluation before replacing trajectory storage.
    std::optional<MdTrajectory> trajectory_;     ///< Allocated only on the active leader
    std::function<void()>       refresh_force_;  ///< Borrows arrays of the current trajectory
};

}  // namespace psiqmd::pimd
