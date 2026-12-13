// Adapted from opendf d26e2b6e unitests/test_models/test_h5o2_forcefield.cpp
#include "reference.h"


extern "C" {
void h5o2_pot_cart_ccall(double* x, double* v, double* dv, double* ddv, int* flag);
}

namespace {

constexpr int    kNdof                     = 21;
constexpr int    kOracleSamples            = 4096;
constexpr double kEnergyFdStep             = 1.0e-4;
constexpr double kGradientFdStep           = 2.0e-5;
constexpr double kGeneratedEnergyTolerance = 2.0e-10;
constexpr double kRigidEnergyTolerance     = 5.0e-11;
constexpr double kRigidGradientTolerance   = 2.0e-11;

using Evaluation = Result<kNdof>;
SmallMoleculeModel make_h5o2_forcefield() { return SmallMoleculeModel(MolecularSpecies::h5o2); }

std::array<double, kNdof> perturbed_geometry() {
    auto position = fixed<kNdof>(reference_position(MolecularSpecies::h5o2));
    // Fixed, asymmetric displacement exercises all atoms without leaving the fitted PES region.
    for (int i = 0; i < kNdof; ++i) position[i] += 0.012 * std::sin(0.71 * static_cast<double>(i + 1));
    return position;
}

double maximum_absolute(const std::array<double, kNdof>& values) {
    double result = 0.0;
    for (const double value : values) result = std::max(result, std::abs(value));
    return result;
}

double hessian_element(const Evaluation& evaluation, const int row, const int column) {
    // The C++ adapter converts the Fortran matrix to row-major order.
    return evaluation.hessian[row * kNdof + column];
}

void equilibrium_energy_gradient_and_flag_contract_are_finite() {
    auto             forcefield    = make_h5o2_forcefield();
    const auto       position      = fixed<kNdof>(reference_position(MolecularSpecies::h5o2));
    const Evaluation energy_only   = evaluate(forcefield, position, 0);
    const Evaluation with_gradient = evaluate(forcefield, position, 1);

    check(std::isfinite(energy_only.energy), "std::isfinite(energy_only.energy)");
    check(std::isfinite(with_gradient.energy), "std::isfinite(with_gradient.energy)");
    near(energy_only.energy, with_gradient.energy, kGeneratedEnergyTolerance, "energy_only.energy");
    for (const double value : with_gradient.gradient) check(std::isfinite(value), "std::isfinite(value)");

    const double max_gradient = maximum_absolute(with_gradient.gradient);
    std::cout << std::setprecision(16) << "H5O2 equilibrium energy=" << with_gradient.energy
              << " max_abs_gradient=" << max_gradient << '\n';
    check(max_gradient < 3.0e-6, "max_gradient");
}

void value_and_gradient_respect_all_identical_atom_permutations() {
    auto               forcefield = make_h5o2_forcefield();
    const auto         position   = perturbed_geometry();
    const Evaluation   reference  = evaluate(forcefield, position, 1);
    std::array<int, 7> atoms{0, 1, 2, 3, 4, 5, 6};
    int                permutations = 0;
    do {
        do {
            std::array<double, kNdof> permuted{};
            for (int i = 0; i < kNdof; ++i) permuted[i] = position[3 * atoms[i / 3] + i % 3];
            const Evaluation actual = evaluate(forcefield, permuted, 1);
            near(actual.energy, reference.energy, kRigidEnergyTolerance, "actual.energy");
            for (int i = 0; i < kNdof; ++i)
                near(actual.gradient[i], reference.gradient[3 * atoms[i / 3] + i % 3], kRigidGradientTolerance,
                     "actual.gradient[i]");
            ++permutations;
        } while (std::next_permutation(atoms.begin() + 2, atoms.end()));
    } while (std::next_permutation(atoms.begin(), atoms.begin() + 2));
    check(permutations == 240, "permutations");
}

void analytic_gradient_matches_central_energy_difference_all_coordinates() {
    auto             forcefield = make_h5o2_forcefield();
    const auto       position   = perturbed_geometry();
    const Evaluation analytic   = evaluate(forcefield, position, 1);

    double max_abs_error    = 0.0;
    double max_scaled_error = 0.0;
    for (int coordinate = 0; coordinate < kNdof; ++coordinate) {
        auto plus  = position;
        auto minus = position;
        plus[coordinate] += kEnergyFdStep;
        minus[coordinate] -= kEnergyFdStep;
        const double numerical =
            (evaluate(forcefield, plus, 0).energy - evaluate(forcefield, minus, 0).energy) / (2.0 * kEnergyFdStep);
        const double absolute_error = std::abs(analytic.gradient[coordinate] - numerical);
        const double scale          = std::max({1.0, std::abs(analytic.gradient[coordinate]), std::abs(numerical)});
        max_abs_error               = std::max(max_abs_error, absolute_error);
        max_scaled_error            = std::max(max_scaled_error, absolute_error / scale);
    }

    std::cout << std::setprecision(16) << "H5O2 gradient FD max_abs_error=" << max_abs_error
              << " max_scaled_error=" << max_scaled_error << '\n';
    // The fitted PES evaluates energy through a long polynomial expansion; cancellation in
    // energy-only central differences limits this check before the AD gradient loses accuracy.
    check(max_scaled_error < 2.0e-6, "max_scaled_error");
}

void generated_dag_value_and_gradient_match_legacy_tapenade_path() {
    auto       forcefield                = make_h5o2_forcefield();
    const auto equilibrium               = fixed<kNdof>(reference_position(MolecularSpecies::h5o2));
    double     max_abs_energy_error      = 0.0;
    double     max_abs_gradient_error    = 0.0;
    double     max_scaled_gradient_error = 0.0;

    for (int sample = 0; sample < kOracleSamples; ++sample) {
        auto         position  = equilibrium;
        const double amplitude = 0.002 + 0.118 * static_cast<double>(sample) / static_cast<double>(kOracleSamples - 1);
        for (int coordinate = 0; coordinate < kNdof; ++coordinate) {
            position[coordinate] += amplitude *
                                    std::sin(0.137 * static_cast<double>((sample + 1) * (coordinate + 1)) +
                                             0.31 * static_cast<double>(coordinate)) *
                                    std::cos(0.173 * static_cast<double>(sample + coordinate + 2));
        }

        const Evaluation generated       = evaluate(forcefield, position, 1);
        auto             legacy_position = position;
        Evaluation       legacy;
        int              flag = 1;
        h5o2_pot_cart_ccall(legacy_position.data(), &legacy.energy, legacy.gradient.data(), legacy.hessian.data(),
                            &flag);

        const double energy_error = std::abs(generated.energy - legacy.energy);
        max_abs_energy_error      = std::max(max_abs_energy_error, energy_error);
        check(energy_error <= kGeneratedEnergyTolerance, "energy_error");
        for (int coordinate = 0; coordinate < kNdof; ++coordinate) {
            const double absolute_error = std::abs(generated.gradient[coordinate] - legacy.gradient[coordinate]);
            const double scale =
                std::max({1.0, std::abs(generated.gradient[coordinate]), std::abs(legacy.gradient[coordinate])});
            max_abs_gradient_error    = std::max(max_abs_gradient_error, absolute_error);
            max_scaled_gradient_error = std::max(max_scaled_gradient_error, absolute_error / scale);
            near(generated.gradient[coordinate], legacy.gradient[coordinate], 2.0e-11 * scale,
                 "generated.gradient[coordinate]");
        }
    }

    std::cout << std::setprecision(16) << "H5O2 generated-DAG oracle max_abs_energy_error=" << max_abs_energy_error
              << " max_abs_gradient_error=" << max_abs_gradient_error
              << " max_scaled_gradient_error=" << max_scaled_gradient_error << '\n';
}

void hessian_is_symmetric_and_matches_gradient_differences() {
    auto             forcefield         = make_h5o2_forcefield();
    const auto       position           = perturbed_geometry();
    const Evaluation analytic           = evaluate(forcefield, position, 2);
    const Evaluation gradient_reference = evaluate(forcefield, position, 1);

    check(std::isfinite(analytic.energy), "std::isfinite(analytic.energy)");
    near(analytic.energy, gradient_reference.energy, kGeneratedEnergyTolerance, "analytic.energy");
    for (int i = 0; i < kNdof; ++i)
        near(analytic.gradient[i], gradient_reference.gradient[i], 5.0e-9, "analytic.gradient[i]");
    double max_asymmetry       = 0.0;
    double max_fd_scaled_error = 0.0;
    for (int column = 0; column < kNdof; ++column) {
        auto plus  = position;
        auto minus = position;
        plus[column] += kGradientFdStep;
        minus[column] -= kGradientFdStep;
        const Evaluation gradient_plus  = evaluate(forcefield, plus, 1);
        const Evaluation gradient_minus = evaluate(forcefield, minus, 1);
        for (int row = 0; row < kNdof; ++row) {
            const double hessian = hessian_element(analytic, row, column);
            check(std::isfinite(hessian), "std::isfinite(hessian)");
            const double numerical =
                (gradient_plus.gradient[row] - gradient_minus.gradient[row]) / (2.0 * kGradientFdStep);
            const double scale  = std::max({1.0, std::abs(hessian), std::abs(numerical)});
            max_fd_scaled_error = std::max(max_fd_scaled_error, std::abs(hessian - numerical) / scale);
            max_asymmetry = std::max(max_asymmetry, std::abs(hessian - hessian_element(analytic, column, row)) / scale);
        }
    }

    std::cout << std::setprecision(16) << "H5O2 Hessian max_scaled_asymmetry=" << max_asymmetry
              << " gradient_FD_max_scaled_error=" << max_fd_scaled_error << '\n';
    check(max_asymmetry < 2.0e-10, "max_asymmetry");
    check(max_fd_scaled_error < 1.0e-6, "max_fd_scaled_error");
}

void hessian_vector_product_matches_directional_gradient_difference() {
    auto             forcefield = make_h5o2_forcefield();
    const auto       position   = perturbed_geometry();
    const Evaluation analytic   = evaluate(forcefield, position, 2);

    std::array<double, kNdof> direction{};
    for (int i = 0; i < kNdof; ++i) direction[i] = std::cos(0.43 * static_cast<double>(i + 1));
    const double norm = std::sqrt(std::inner_product(direction.begin(), direction.end(), direction.begin(), 0.0));
    for (double& value : direction) value /= norm;

    auto plus  = position;
    auto minus = position;
    for (int i = 0; i < kNdof; ++i) {
        plus[i] += kGradientFdStep * direction[i];
        minus[i] -= kGradientFdStep * direction[i];
    }
    const Evaluation gradient_plus  = evaluate(forcefield, plus, 1);
    const Evaluation gradient_minus = evaluate(forcefield, minus, 1);

    double max_scaled_error = 0.0;
    for (int row = 0; row < kNdof; ++row) {
        double hessian_vector = 0.0;
        for (int column = 0; column < kNdof; ++column)
            hessian_vector += hessian_element(analytic, row, column) * direction[column];
        const double numerical = (gradient_plus.gradient[row] - gradient_minus.gradient[row]) / (2.0 * kGradientFdStep);
        const double scale     = std::max({1.0, std::abs(hessian_vector), std::abs(numerical)});
        max_scaled_error       = std::max(max_scaled_error, std::abs(hessian_vector - numerical) / scale);
    }

    std::cout << std::setprecision(16) << "H5O2 Hessian-vector max_scaled_error=" << max_scaled_error << '\n';
    check(max_scaled_error < 1.0e-6, "max_scaled_error");
}

void evaluation_is_repeatable_and_translation_invariant() {
    auto       forcefield = make_h5o2_forcefield();
    const auto position   = perturbed_geometry();
    for (const int flag : {0, 1, 2}) {
        const Evaluation first  = evaluate(forcefield, position, flag);
        const Evaluation second = evaluate(forcefield, position, flag);
        check(first.energy == second.energy, "first.energy");
        for (int i = 0; i < kNdof; ++i) check(first.gradient[i] == second.gradient[i], "first.gradient[i]");
        for (int i = 0; i < kNdof * kNdof; ++i) check(first.hessian[i] == second.hessian[i], "first.hessian[i]");
    }

    const Evaluation first = evaluate(forcefield, position, 1);

    const std::array<std::array<double, 3>, 4> shifts = {
        {
         {0.37, -0.19, 0.28},
         {-2.25, 1.75, 0.50},
         {7.00, -4.25, 3.50},
         {16.00, -11.00, 8.00},
         }
    };
    double max_translation_energy_error   = 0.0;
    double max_translation_gradient_error = 0.0;
    for (const auto& shift : shifts) {
        auto translated = position;
        for (int atom = 0; atom < kNdof / 3; ++atom)
            for (int axis = 0; axis < 3; ++axis) translated[3 * atom + axis] += shift[axis];
        const Evaluation shifted     = evaluate(forcefield, translated, 1);
        max_translation_energy_error = std::max(max_translation_energy_error, std::abs(first.energy - shifted.energy));
        near(first.energy, shifted.energy, kRigidEnergyTolerance, "first.energy");
        for (int i = 0; i < kNdof; ++i) {
            max_translation_gradient_error =
                std::max(max_translation_gradient_error, std::abs(first.gradient[i] - shifted.gradient[i]));
            near(first.gradient[i], shifted.gradient[i], kRigidGradientTolerance, "first.gradient[i]");
        }
    }

    const double                               alpha    = 0.61;
    const double                               beta     = -0.43;
    const std::array<std::array<double, 3>, 3> rotation = {
        {
         {std::cos(alpha), -std::sin(alpha) * std::cos(beta), std::sin(alpha) * std::sin(beta)},
         {std::sin(alpha), std::cos(alpha) * std::cos(beta), -std::cos(alpha) * std::sin(beta)},
         {0.0, std::sin(beta), std::cos(beta)},
         }
    };
    auto rotated = position;
    for (int atom = 0; atom < kNdof / 3; ++atom) {
        for (int row = 0; row < 3; ++row) {
            rotated[3 * atom + row] = 0.0;
            for (int column = 0; column < 3; ++column)
                rotated[3 * atom + row] += rotation[row][column] * position[3 * atom + column];
        }
    }
    const Evaluation rotated_evaluation    = evaluate(forcefield, rotated, 1);
    const double     rotation_energy_error = std::abs(first.energy - rotated_evaluation.energy);
    near(first.energy, rotated_evaluation.energy, kRigidEnergyTolerance, "first.energy");
    double max_rotation_gradient_error = 0.0;
    for (int atom = 0; atom < kNdof / 3; ++atom) {
        for (int row = 0; row < 3; ++row) {
            double expected_gradient = 0.0;
            for (int column = 0; column < 3; ++column)
                expected_gradient += rotation[row][column] * first.gradient[3 * atom + column];
            max_rotation_gradient_error = std::max(
                max_rotation_gradient_error, std::abs(expected_gradient - rotated_evaluation.gradient[3 * atom + row]));
            near(expected_gradient, rotated_evaluation.gradient[3 * atom + row], kRigidGradientTolerance,
                 "expected_gradient");
        }
    }

    std::cout << std::setprecision(16)
              << "H5O2 rigid transforms max_translation_energy_error=" << max_translation_energy_error
              << " max_translation_gradient_error=" << max_translation_gradient_error
              << " rotation_energy_error=" << rotation_energy_error
              << " max_rotation_gradient_error=" << max_rotation_gradient_error << '\n';
    for (int axis = 0; axis < 3; ++axis) {
        double total_gradient = 0.0;
        for (int atom = 0; atom < kNdof / 3; ++atom) total_gradient += first.gradient[3 * atom + axis];
        near(total_gradient, 0.0, 2.0e-11, "total_gradient");
    }
}

}  // namespace

int main() {
    equilibrium_energy_gradient_and_flag_contract_are_finite();
    value_and_gradient_respect_all_identical_atom_permutations();
    analytic_gradient_matches_central_energy_difference_all_coordinates();
    generated_dag_value_and_gradient_match_legacy_tapenade_path();
    hessian_is_symmetric_and_matches_gradient_differences();
    hessian_vector_product_matches_directional_gradient_difference();
    evaluation_is_repeatable_and_translation_invariant();
}
