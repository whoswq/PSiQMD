#pragma once

/**
 * @file PaceModel.h
 * @brief Periodic atom-centered ACE energies, gradients and affine derivatives in atomic units.
 */

#include <memory>

#include "core/evaluation/AbstractModel.h"

namespace psiqmd::pimd {

/// Recursive CPU evaluator. Each atom is a center, independent of molecular topology.
class PaceModel final : public AbstractModel {
   public:
    explicit PaceModel(const input::Json& section);
    ~PaceModel() override;
    ModelCapabilities capabilities() const override { return {1, true, true, false, true, CellVariation::Triclinic}; }
    void              validate_layout(const EvaluationLayout& layout) const override;
    void              validate_system(const System& system) const override;
    void              validate_cell(ConstView cell) const override;
    void              reset_evaluation_cache() override;
    void              evaluate(ConfigurationView configuration, ModelResult result) override;

    System      default_system() const override { return system_; }
    Array       reference_position() const override { return initial_.position; }
    Array       reference_cell() const override { return initial_.cell; }
    input::Json parameters() const override { return parameters_; }
    input::Json ensemble_parameters() const override { return ensemble_; }

   private:
    struct Backend;
    std::unique_ptr<Backend> backend_;
    System                   system_{};
    InitialConfiguration     initial_;
    input::Json              parameters_;
    input::Json              ensemble_;
};

}  // namespace psiqmd::pimd
