// Cartesian interfaces and initial geometries from opendf d26e2b6e, smallmol_models.cpp.
#include "model/molecular_pes/smallmol.h"

#include <algorithm>
#include <array>
#include <cmath>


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

struct MolecularPotential {
    Species     species;
    std::size_t n;

    PotentialCapabilities capabilities() const { return {2}; }

    void evaluate(ConfigurationView input, PotentialResult result) const {
        if (!input.cell.empty() || !result.virial.empty() || !result.cell_derivative.empty()) {
            throw std::invalid_argument("smallmol does not support a cell or pressure derivatives");
        }
        if (input.position.size() != n || (!result.gradient.empty() && result.gradient.size() != n) ||
            (!result.hessian.empty() && result.hessian.size() != n * n)) {
            throw std::invalid_argument("smallmol position or derivative shape mismatch");
        }

        // Fortran declares mutable coordinates in some entry points. Its flag=2
        // always writes a gradient, even for a Hessian-only caller.
        constexpr std::size_t               max_dof = 21;
        std::array<Real, max_dof>           position, scratch;
        std::array<Real, max_dof * max_dof> matrix;
        std::copy(input.position.begin(), input.position.end(), position.begin());
        for (std::size_t i = 0; i < n; i += 3) {
            for (std::size_t j = 0; j < i; j += 3) {
                if (std::equal(position.begin() + i, position.begin() + i + 3, position.begin() + j)) {
                    throw std::domain_error("smallmol coincident atoms");
                }
            }
        }
        Real *x = position.data(), *v = &result.energy;
        Real* g        = result.gradient.empty() ? scratch.data() : result.gradient.data();
        Real* h        = matrix.data();
        int   flag     = !result.hessian.empty() ? 2 : !result.gradient.empty() ? 1 : 0;
        pimd_pes_error = 0;
        switch (species) {
            case Species::h2o:
                h2opot_ccall(v, g, h, x, &flag);
                break;
            case Species::h2o2:
                h2o2_pot_cart_ccall(x, v, g, h, &flag);
                break;
            case Species::ch2o:
                ch2o_pot_cart_ccall(x, v, g, h, &flag);
                break;
            case Species::ch4:
                ch4_pot_cart_ccall(v, g, h, x, &flag);
                break;
            case Species::nh3:
                nh3_pot_cart_ccall(v, g, h, x, &flag);
                break;
            case Species::h5o2:
                if (flag == 1) {
                    h5o2_pot_cart_grad_ccall(x, v, g);
                } else if (flag == 2) {
                    h5o2_pot_cart_hess_ccall(x, v, g, h);
                } else {
                    h5o2_pot_cart_ccall(x, v, g, h, &flag);
                }
                break;
        }
        if (pimd_pes_error) { throw std::domain_error("smallmol undefined internal coordinates"); }
        if (flag == 2) {
            // Convert the Fortran matrix without assuming exact Hessian symmetry.
            for (std::size_t row = 0; row < n; ++row) {
                for (std::size_t col = 0; col < n; ++col) { result.hessian[row * n + col] = h[row + n * col]; }
            }
        }
    }
};
}  // namespace

Potential smallmol(Species species, const System& system) {
    system.validate();
    const auto expected = molecular_system(species);
    if (system.dimension != 3 || system.ndof() != expected.ndof() ||
        (!system.atom_types.empty() && system.atom_types != expected.atom_types)) {
        std::string order;
        for (const auto& atom : expected.atom_types) { order += atom; }
        throw std::invalid_argument(std::string("smallmol requires one three-dimensional molecule in order ") + order);
    }
    return bind_potential(MolecularPotential{species, system.ndof()});
}

}  // namespace psiqmd::pimd
