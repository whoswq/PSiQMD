#pragma once

/**
 * @file QmModel.h
 * @brief Isolated, single-state QM.py calculations for Cartesian configurations.
 */

#include <filesystem>
#include <string>

#include "core/evaluation/AbstractModel.h"
#include "model/ModelFactory.h"

namespace psiqmd::pimd {

/// A subprocess reads coordinates in angstrom and supplies a single energy in
/// hartree and, when requested, the positive gradient in hartree/bohr.
class QmModel final : public AbstractModel {
   public:
    QmModel(const input::Json& section, const ModelContext& context);

    ModelCapabilities capabilities() const override { return {1}; }
    void              validate_layout(const EvaluationLayout& layout) const override;
    void              validate_system(const System& system) const override;
    void              begin_trajectory(Step id) override { trajectory_ = id; }
    void              evaluate(ConfigurationView configuration, ModelResult result) override;

    System      default_system() const override { return system_; }
    Array       reference_position() const override { return reference_; }
    input::Json parameters() const override { return parameters_; }
    input::Json ensemble_parameters() const override;

   private:
    std::filesystem::path workspace(const ConfigurationView& configuration);

    System                system_{};
    Array                 reference_;  ///< [D] bohr, XYZ row order
    input::Json           parameters_;
    std::filesystem::path script_;
    std::filesystem::path source_;
    std::string           input_;
    std::string           xyz_;
    std::string           solver_;
    std::string           level_;

    std::filesystem::path parent_;  ///< Rank-specific root under the output directory
    std::filesystem::path run_;     ///< Created lazily after startup has accepted the directory
    Step                  trajectory_ = 0;
};

}  // namespace psiqmd::pimd
