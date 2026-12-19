#pragma once

/**
 * @file PimdSolver.h
 * @brief Bind one closed path to the group evaluation service and common trajectory schedule.
 */

#include "core/control/AbstractSolver.h"
#include "core/evaluation/Evaluation.h"
#include "solver/pathintegral/io/PimdIO.h"

namespace psiqmd::pimd::pathintegral {

/// The group leader owns the active path. Each worker borrows its rank-local model.
class PimdSolver final : public AbstractSolver {
   public:
    PimdSolver(const input::Json& root, const System& system, AbstractModel& model, const std::string& directory,
               std::uint64_t seed);
    const char* completion_message() const override { return "PIMD completed."; }

   private:
    PimdSolver(PimdInput in, const System& system, AbstractModel& model, const std::string& directory,
               std::uint64_t seed);
    EvaluationLayout              layout(const System& system, CacheUse use) const;
    Restore                       capture_recovery() override;
    void                          bind_force();
    RunState&                     initialize_trajectory(Step id) override;
    void                          advance_step(Step step) override;
    void                          check_state() override;
    void                          sample_observables(SamplePosition sample) override;
    void                          write_checkpoint() override;
    void                          finalize_trajectory() override;
    const PimdInput               input_;
    const std::uint64_t           seed_;
    PimdIO                        files_;
    std::optional<PimdTrajectory> active_;
    Evaluation                    primary_;
    Evaluation                    probes_;
    Evaluation                    measurements_;
};
}  // namespace psiqmd::pimd::pathintegral
