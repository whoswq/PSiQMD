#pragma once

/**
 * @file FlexibleWaterModel.h
 * @brief Periodic SPC/Fw and q-TIP4P/F on contiguous O/H/H triples.
 */

#include <optional>

#include "WaterElectrostatics.h"
#include "WaterInput.h"
#include "core/evaluation/AbstractModel.h"
#include "model/pair/LennardJones.h"
#include "model/support/PeriodicCell.h"

namespace psiqmd::pimd {

/// Single-configuration energy, Cartesian gradient and full affine derivative in atomic units.
class FlexibleWaterModel final : public AbstractModel {
   public:
    explicit FlexibleWaterModel(const input::Json& section);
    ModelCapabilities capabilities() const override { return {1, true, true, false, true, CellVariation::Triclinic}; }
    void              validate_layout(const EvaluationLayout& layout) const override;
    void              validate_system(const System& system) const override;
    void              validate_cell(ConstView cell) const override { checked_cell(cell); }
    void              evaluate(ConfigurationView configuration, ModelResult result) override;
    void              reset_evaluation_cache() override {
        if (nonbonded_) { nonbonded_->reset(); }
    }
    Real cutoff_pressure_coefficient() const override { return tail_.pressure; }

    input::Json parameters() const override { return metadata_; }
    System      default_system() const override;
    Array       reference_position() const override { return initial_.position; }
    Array       reference_cell() const override { return initial_.cell; }

   private:
    PeriodicCell checked_cell(ConstView cell) const;

    input::Json          metadata_;
    water::Parameters    parameters_;
    InitialConfiguration initial_;
    pair::Tail           tail_;  ///< O-O energy and mechanical pressure coefficients, hartree bohr^3

    Array                           oxygen_;     ///< [N,3] oxygen coordinates, bohr
    Array                           sites_;      ///< [3N,3] O/H/H or M/H/H charge coordinates, bohr
    std::optional<water::Nonbonded> nonbonded_;  ///< Absent for the intramolecular reference.
};

}  // namespace psiqmd::pimd
