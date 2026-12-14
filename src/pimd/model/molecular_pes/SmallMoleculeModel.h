// Isolated molecule PES in atomic units. Serialize calls within a rank because
// the Fortran AD stack and error status are shared across the species.
#pragma once

#include <array>

#include "core/evaluation/AbstractModel.h"
#include "model/molecular_pes/MolecularSpecies.h"

namespace psiqmd::pimd {

// Evaluate U(R) and requested positive Cartesian derivatives for one isolated molecule.
// The adapter translates the Fortran Hessian to the row-major ModelResult layout.
class SmallMoleculeModel final : public AbstractModel {
   public:
    explicit SmallMoleculeModel(MolecularSpecies species);

    ModelCapabilities capabilities() const override { return {2}; }
    void              evaluate(ConfigurationView configuration, ModelResult result) override;
    void              validate_layout(const EvaluationLayout& layout) const override;
    void              validate_system(const System& system) const override;
    input::Json       parameters() const override;
    System            default_system() const override { return molecular_system(species_); }
    Array             reference_position() const override { return psiqmd::pimd::reference_position(species_); }

   private:
    static constexpr std::size_t max_dof = 21;  // H5O2+
    // Fortran requires a matrix argument even for energy and gradient calls.
    std::array<Real, max_dof * max_dof> hessian_{};  // [D,D] column-major, hartree/bohr^2
    MolecularSpecies                    species_;
    std::size_t                         ndof_;                  // Number of Cartesian coordinates of this molecule.
    void (*kernel_)(double*, double*, double*, double*, int*);  // x, U, gradient, Hessian, derivative order
};

}  // namespace psiqmd::pimd
