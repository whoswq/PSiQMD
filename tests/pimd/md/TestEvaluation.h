#pragma once

/**
 * @file TestEvaluation.h
 * @brief Bind the real evaluation path to the one-bead integrator probes.
 */

#include <functional>
#include <utility>

#include "core/evaluation/Evaluation.h"
#include "solver/md/MdSolverState.h"

namespace psiqmd::pimd {

/// Probe calculations can inspect the complete state, including momenta and random draws.
class TestEvaluation final : public AbstractModel {
    static EvaluationLayout layout(const MdState& state) {
        const bool periodic = state.npt.has_value();
        return {
            state.particles.position.size(), periodic ? 3u : 1u, periodic, {true, false, periodic}
        };
    }

    std::function<void()> compute_;

   public:
    TestEvaluation(MdState& state, std::function<void()> compute)
        : compute_(std::move(compute)), evaluation(*this, layout(state)) {
        const View virial = state.npt ? View(state.npt->virial) : View{};
        evaluation.bind(state.particles.position, state.cell.cell,
                        {state.force.energy, state.force.gradient, {}, virial, {}});
    }
    ModelCapabilities capabilities() const override { return {1, true, true}; }
    void              evaluate(ConfigurationView, ModelResult) override { compute_(); }
    void              validate_cell(ConstView cell) const override {
        if (check_cell) { check_cell(cell); }
    }

    std::function<void(ConstView)> check_cell;
    Evaluation                     evaluation;
};

}  // namespace psiqmd::pimd
