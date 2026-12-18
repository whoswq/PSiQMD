#pragma once

/**
 * @file MbxModel.h
 * @brief MBX energy, Cartesian gradients and periodic affine virial in atomic units.
 *
 * The model consumes real sites in NRG order. MBX reconstructs virtual sites internally.
 */

#include <vector>

#include "core/evaluation/AbstractModel.h"
#include "core/io/input.h"
#include "core/state/System.h"
#include "core/types/array.h"

namespace bblock {
class System;
}

namespace psiqmd::pimd {

/// Each rank owns one native MBX system and its evaluation buffers.
class MbxModel final : public AbstractModel {
   public:
    explicit MbxModel(const input::Json& section);
    ~MbxModel() override;
    MbxModel(const MbxModel&)            = delete;
    MbxModel& operator=(const MbxModel&) = delete;

    ModelCapabilities capabilities() const override;
    void              validate_layout(const EvaluationLayout& layout) const override;
    void              validate_system(const System& system) const override;
    void              validate_cell(ConstView cell) const override;
    void              evaluate(ConfigurationView configuration, ModelResult result) override;

    std::size_t batch_size() const override { return batch_size_; }
    void        evaluate_batch(ConstView position, ConstView cell, ResultsView result) override;

    System      default_system() const override { return system_; }
    Array       reference_position() const override { return initial_.position; }
    Array       reference_cell() const override { return initial_.cell; }
    input::Json parameters() const override { return parameters_; }
    input::Json ensemble_parameters() const override { return ensemble_; }

   private:
    System               system_{};    ///< Real sites in NRG order with the default MBX masses.
    InitialConfiguration initial_;     ///< Reference positions and optional cell in bohr.
    input::Json          parameters_;  ///< Model inputs and resolved MBX settings.
    input::Json          ensemble_;    ///< Physical parameters and molecule grouping for ensemble comparisons.

    std::vector<bblock::System> native_;  ///< Single system loaded by ReadNrg.

    std::size_t batch_size_ = 0;         ///< Maximum local bead count. Zero selects System::Energy.
    Array       batch_xyz_;              ///< [bead, real site, 3] in Å, contiguous Cartesian components.
    input::Json batch_settings_;         ///< Native CUDA parameters, including the current lattice in Å.
    bool        periodic_cuda_ = false;  ///< System::Energy reimages real sites using the installed box.
    Array       xyz_;                    ///< [real sites, 3] Positions in the MBX frame in Å, component contiguous.
    Array       box_;                    ///< [3, 3] Row lattice vectors in Å, empty in vacuum.
};

}  // namespace psiqmd::pimd
