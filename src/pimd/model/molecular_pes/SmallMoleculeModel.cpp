// Cartesian interfaces and initial geometries from opendf d26e2b6e, smallmol_models.cpp.
#include "model/molecular_pes/SmallMoleculeModel.h"

#include <algorithm>
#include <array>

namespace psiqmd::pimd {

namespace {

extern "C" {
extern int pimd_pes_error;
void       h2opot_ccall(double*, double*, double*, double*, int*);
void       h2o2_pot_cart_ccall(double*, double*, double*, double*, int*);
void       ch2o_pot_cart_ccall(double*, double*, double*, double*, int*);
void       ch4_pot_cart_ccall(double*, double*, double*, double*, int*);
void       nh3_pot_cart_ccall(double*, double*, double*, double*, int*);
void       h5o2_pot_cart_ccall(double*, double*, double*, double*, int*);
void       h5o2_pot_cart_grad_ccall(double*, double*, double*);
void       h5o2_pot_cart_hess_ccall(double*, double*, double*, double*);
}

// Normalize the two Fortran argument orders when binding a species.
using Kernel = void (*)(double*, double*, double*, double*, int*);

template <Kernel kernel>
void energy_first(double* x, double* v, double* g, double* h, int* flag) {
    kernel(v, g, h, x, flag);
}

void h5o2(double* x, double* v, double* g, double* h, int* flag) {
    if (*flag == 1) {
        h5o2_pot_cart_grad_ccall(x, v, g);
    } else if (*flag == 2) {
        h5o2_pot_cart_hess_ccall(x, v, g, h);
    } else {
        h5o2_pot_cart_ccall(x, v, g, h, flag);
    }
}

Kernel select_kernel(MolecularSpecies species) {
    switch (species) {
        case MolecularSpecies::h2o:
            return energy_first<h2opot_ccall>;
        case MolecularSpecies::h2o2:
            return h2o2_pot_cart_ccall;
        case MolecularSpecies::ch2o:
            return ch2o_pot_cart_ccall;
        case MolecularSpecies::ch4:
            return energy_first<ch4_pot_cart_ccall>;
        case MolecularSpecies::nh3:
            return energy_first<nh3_pot_cart_ccall>;
        case MolecularSpecies::h5o2:
            return h5o2;
    }
    throw std::invalid_argument("unknown smallmol species");
}

}  // namespace

SmallMoleculeModel::SmallMoleculeModel(MolecularSpecies species)
    : species_(species), ndof_(molecular_system(species).ndof()), kernel_(select_kernel(species)) {}

input::Json SmallMoleculeModel::parameters() const {
    return {
        {"type",    "smallmol"            },
        {"species", species_name(species_)}
    };
}

void SmallMoleculeModel::validate_system(const System& system) const {
    system.validate();
    const auto expected = default_system();
    if (system.dimension != 3 || system.ndof() != expected.ndof() ||
        (!system.atom_types.empty() && system.atom_types != expected.atom_types)) {
        std::string order;
        for (const auto& atom : expected.atom_types) { order += atom; }
        throw std::invalid_argument(std::string("smallmol requires one three-dimensional molecule in atom order ") +
                                    order);
    }
}

void SmallMoleculeModel::validate_layout(const EvaluationLayout& layout) const {
    if (layout.ndof != ndof_ || layout.dimension != 3) {
        throw std::invalid_argument("smallmol requires the bound molecule's Cartesian dimensions");
    }
}

void SmallMoleculeModel::evaluate(ConfigurationView input, ModelResult result) {
    if (!input.cell.empty() || !result.virial.empty() || !result.cell_derivative.empty()) {
        throw std::invalid_argument("smallmol does not support a cell or pressure derivatives");
    }
    if (input.position.size() != ndof_ || (!result.gradient.empty() && result.gradient.size() != ndof_) ||
        (!result.hessian.empty() && result.hessian.size() != ndof_ * ndof_)) {
        throw std::invalid_argument("smallmol position or derivative shape mismatch");
    }

    int flag = !result.hessian.empty() ? 2 : !result.gradient.empty() ? 1 : 0;
    // Fortran declares mutable coordinates in some entry points. Its flag=2
    // always writes a gradient, even for a Hessian-only caller.
    constexpr std::size_t               max_dof = 21;
    std::array<Real, max_dof>           position;  // [D] private xyz coordinates in bohr
    std::array<Real, max_dof>           scratch;   // [D] discarded gradient in hartree/bohr
    std::array<Real, max_dof * max_dof> matrix;    // [D,D] column-major Hessian in hartree/bohr^2
    std::copy(input.position.begin(), input.position.end(), position.begin());
    for (std::size_t i = 0; i < ndof_; i += 3) {
        for (std::size_t j = 0; j < i; j += 3) {
            if (std::equal(position.begin() + i, position.begin() + i + 3, position.begin() + j)) {
                throw std::domain_error("smallmol coincident atoms");
            }
        }
    }

    Real* g = result.gradient.empty() ? scratch.data() : result.gradient.data();

    pimd_pes_error = 0;
    kernel_(position.data(), &result.energy, g, matrix.data(), &flag);
    if (pimd_pes_error) { throw std::domain_error("smallmol undefined internal coordinates"); }
    if (flag == 2) {
        // Convert the Fortran matrix without assuming exact Hessian symmetry.
        for (std::size_t row = 0; row < ndof_; ++row) {
            for (std::size_t col = 0; col < ndof_; ++col) {
                result.hessian[row * ndof_ + col] = matrix[row + ndof_ * col];
            }
        }
    }
}

}  // namespace psiqmd::pimd
