#pragma once

/**
 * @file PeroxideReference.h
 * @brief The isolated H-O-O-H auxiliary potential in Hartree atomic units.
 */

#include "MolecularSpecies.h"
#include "core/evaluation/AbstractModel.h"

namespace psiqmd::pimd {

/// KCH diagonal stretches and two harmonic angles. No torsion or physical PES contribution.
class PeroxideReference final : public AbstractModel {
   public:
    ModelCapabilities capabilities() const override { return {1}; }
    input::Json       parameters() const override;
    System            default_system() const override { return molecular_system(MolecularSpecies::h2o2); }
    Array reference_position() const override { return psiqmd::pimd::reference_position(MolecularSpecies::h2o2); }
    void  validate_system(const System& system) const override;
    void  validate_layout(const EvaluationLayout& layout) const override;
    void  evaluate(ConfigurationView configuration, ModelResult result) override;
};

}  // namespace psiqmd::pimd
