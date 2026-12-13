// Adapted from opendf d26e2b6e unitests/test_models/test_h5o2_numerical_stability.cpp
#include <Eigen/Dense>

#include "reference.h"
#include "solver/md/dynamics.h"


extern "C" {
void h5o2_pot_cart_ccall(double* x, double* v, double* dv, double* ddv, int* flag);
}

namespace {

constexpr int    kAtoms                    = 7;
constexpr int    kAxes                     = 3;
constexpr int    kDof                      = kAtoms * kAxes;
constexpr double kAtomicTimePerFemtosecond = 41.34137333518211;

using Geometry      = std::array<double, kDof>;
using HessianMatrix = Eigen::Matrix<double, kDof, kDof>;

using Evaluation = Result<kDof>;
struct InitialState {
    Geometry position{};
    Geometry mass{};
};

struct NveStatistics {
    double initial_energy = 0.0;
    double max_abs_error  = 0.0;
    double rms_error      = 0.0;
    double final_error    = 0.0;
    double half_mean_gap  = 0.0;
    double fitted_drift   = 0.0;
};

enum class ForcePath { Production, Legacy };

Potential    make_forcefield() { return smallmol(Species::h5o2, molecular_system(Species::h5o2)); }
InitialState initial_state() {
    return {fixed<kDof>(reference_position(Species::h5o2)), fixed<kDof>(molecular_system(Species::h5o2).physical_mass)};
}

Evaluation evaluate_legacy(const Geometry& position, const int flag) {
    Evaluation result;
    Geometry   mutable_position = position;
    int        mutable_flag     = flag;
    h5o2_pot_cart_ccall(mutable_position.data(), &result.energy, result.gradient.data(), result.hessian.data(),
                        &mutable_flag);
    return result;
}

Geometry distorted_geometry(const Geometry& equilibrium, const int sample, const double amplitude) {
    Geometry position = equilibrium;
    Geometry displacement{};
    for (int coordinate = 0; coordinate < kDof; ++coordinate) {
        displacement[coordinate] =
            amplitude * (0.72 * std::sin(0.193 * static_cast<double>((sample + 1) * (coordinate + 2))) +
                         0.28 * std::cos(0.417 * static_cast<double>(sample + 2 * coordinate + 1)));
    }
    // Remove the rigid translation so the requested amplitude probes internal
    // coordinates rather than an arbitrary origin.
    for (int axis = 0; axis < kAxes; ++axis) {
        double mean = 0.0;
        for (int atom = 0; atom < kAtoms; ++atom) mean += displacement[kAxes * atom + axis];
        mean /= static_cast<double>(kAtoms);
        for (int atom = 0; atom < kAtoms; ++atom) displacement[kAxes * atom + axis] -= mean;
    }
    for (int coordinate = 0; coordinate < kDof; ++coordinate) position[coordinate] += displacement[coordinate];
    return position;
}

HessianMatrix stored_hessian(const Evaluation& evaluation) {
    HessianMatrix result;
    for (int column = 0; column < kDof; ++column)
        for (int row = 0; row < kDof; ++row) result(row, column) = evaluation.hessian[row + kDof * column];
    return result;
}

HessianMatrix finite_difference_hessian(const Potential& forcefield, const Geometry& position, const double step) {
    HessianMatrix result;
    for (int column = 0; column < kDof; ++column) {
        Geometry plus  = position;
        Geometry minus = position;
        plus[column] += step;
        minus[column] -= step;
        const Evaluation plus_evaluation  = evaluate(forcefield, plus);
        const Evaluation minus_evaluation = evaluate(forcefield, minus);
        for (int row = 0; row < kDof; ++row) {
            result(row, column) = (plus_evaluation.gradient[row] - minus_evaluation.gradient[row]) / (2.0 * step);
        }
    }
    return result;
}

double max_scaled_matrix_difference(const HessianMatrix& left, const HessianMatrix& right) {
    double maximum = 0.0;
    for (int row = 0; row < kDof; ++row) {
        for (int column = 0; column < kDof; ++column) {
            const double scale = std::max({1.0, std::abs(left(row, column)), std::abs(right(row, column))});
            maximum            = std::max(maximum, std::abs(left(row, column) - right(row, column)) / scale);
        }
    }
    return maximum;
}

double max_scaled_asymmetry(const HessianMatrix& matrix) {
    return max_scaled_matrix_difference(matrix, matrix.transpose());
}

double translation_mode_residual(const HessianMatrix& matrix) {
    double maximum = 0.0;
    for (int row = 0; row < kDof; ++row) {
        for (int axis = 0; axis < kAxes; ++axis) {
            double residual = 0.0;
            for (int atom = 0; atom < kAtoms; ++atom) residual += matrix(row, kAxes * atom + axis);
            maximum = std::max(maximum, std::abs(residual));
        }
    }
    return maximum;
}

HessianMatrix mass_weighted_hessian(const HessianMatrix& hessian, const Geometry& mass) {
    HessianMatrix result;
    for (int row = 0; row < kDof; ++row)
        for (int column = 0; column < kDof; ++column)
            result(row, column) = hessian(row, column) / std::sqrt(mass[row] * mass[column]);
    return 0.5 * (result + result.transpose()).eval();
}

double kinetic_energy(const Geometry& momentum, const Geometry& mass) {
    double result = 0.0;
    for (int coordinate = 0; coordinate < kDof; ++coordinate)
        result += momentum[coordinate] * momentum[coordinate] / (2.0 * mass[coordinate]);
    return result;
}

Geometry initial_momentum(const Geometry& mass, const int seed) {
    Geometry momentum{};
    for (int coordinate = 0; coordinate < kDof; ++coordinate) {
        momentum[coordinate] =
            std::sqrt(mass[coordinate]) * (std::sin(0.379 * static_cast<double>((seed + 1) * (coordinate + 1))) +
                                           0.31 * std::cos(0.227 * static_cast<double>(seed + 3 * coordinate + 2)));
    }

    for (int axis = 0; axis < kAxes; ++axis) {
        double total_momentum = 0.0;
        double total_mass     = 0.0;
        for (int atom = 0; atom < kAtoms; ++atom) {
            const int coordinate = kAxes * atom + axis;
            total_momentum += momentum[coordinate];
            total_mass += mass[coordinate];
        }
        for (int atom = 0; atom < kAtoms; ++atom) {
            const int coordinate = kAxes * atom + axis;
            momentum[coordinate] -= mass[coordinate] * total_momentum / total_mass;
        }
    }

    const double target_kinetic_energy = 0.003 + 0.0005 * seed;
    const double scale                 = std::sqrt(target_kinetic_energy / kinetic_energy(momentum, mass));
    for (double& value : momentum) value *= scale;
    return momentum;
}

NveStatistics run_nve(const Potential& forcefield, const Geometry& initial_position, const Geometry& mass,
                      const int seed, const double timestep_fs, const double duration_fs, const ForcePath path) {
    const auto         momentum = initial_momentum(mass, seed);
    const int          steps    = static_cast<int>(std::llround(duration_fs / timestep_fs));
    const MdParameters params(Array(mass.begin(), mass.end()), timestep_fs * kAtomicTimePerFemtosecond);
    MdState            state(kDof);
    MdWorkspace        work;
    auto               rng = make_random_engine(seed, 0);
    state.particles.position.assign(initial_position.begin(), initial_position.end());
    state.particles.momentum.assign(momentum.begin(), momentum.end());
    const MdRefresh refresh = [&](MdState& current, MdWorkspace&, StepInfo) {
        if (path == ForcePath::Production) {
            forcefield.evaluate({current.particles.position, {}},
                                {current.force.energy[0], current.force.gradient, {}, {}, {}});
        } else {
            const auto legacy       = evaluate_legacy(fixed<kDof>(current.particles.position), 1);
            current.force.energy[0] = legacy.energy;
            std::copy(legacy.gradient.begin(), legacy.gradient.end(), current.force.gradient.begin());
        }
    };
    refresh(state, work, {0, 0});
    NveStatistics result;
    result.initial_energy = state.force.energy[0] + kinetic_energy(params, state);

    double sum_squared_error = 0.0;
    double first_half_sum    = 0.0;
    double second_half_sum   = 0.0;
    int    first_half_count  = 0;
    int    second_half_count = 0;
    double regression_x_sum  = 0.0;
    double regression_y_sum  = 0.0;
    double regression_xx_sum = 0.0;
    double regression_xy_sum = 0.0;

    for (int step = 1; step <= steps; ++step) {
        velocity_verlet(params, state, work, refresh, rng, {0, static_cast<Step>(step)});
        const double error = state.force.energy[0] + kinetic_energy(params, state) - result.initial_energy;
        if (!std::isfinite(error)) {
            throw std::runtime_error("non-finite NVE energy at step " + std::to_string(step));
        }
        result.max_abs_error = std::max(result.max_abs_error, std::abs(error));
        sum_squared_error += error * error;
        if (step <= steps / 2) {
            first_half_sum += error;
            ++first_half_count;
        } else {
            second_half_sum += error;
            ++second_half_count;
        }

        const double time_fs = timestep_fs * static_cast<double>(step);
        regression_x_sum += time_fs;
        regression_y_sum += error;
        regression_xx_sum += time_fs * time_fs;
        regression_xy_sum += time_fs * error;
        result.final_error = error;
    }

    result.rms_error         = std::sqrt(sum_squared_error / static_cast<double>(steps));
    result.half_mean_gap     = std::abs(first_half_sum / static_cast<double>(first_half_count) -
                                        second_half_sum / static_cast<double>(second_half_count));
    const double count       = static_cast<double>(steps);
    const double denominator = count * regression_xx_sum - regression_x_sum * regression_x_sum;
    const double slope       = (count * regression_xy_sum - regression_x_sum * regression_y_sum) / denominator;
    result.fitted_drift      = std::abs(slope) * duration_fs;
    return result;
}

void generated_energy_and_gradient_remain_consistent_across_step_sweep() {
    auto                             forcefield = make_forcefield();
    const InitialState               initial    = initial_state();
    constexpr std::array<double, 3>  steps      = {2.0e-4, 1.0e-4, 5.0e-5};
    std::array<double, steps.size()> maximum_scaled_error{};

    for (int sample = 0; sample < 12; ++sample) {
        const double     amplitude = 0.005 + 0.095 * static_cast<double>(sample) / 11.0;
        const Geometry   position  = distorted_geometry(initial.position, sample, amplitude);
        const Evaluation analytic  = evaluate(forcefield, position);
        for (std::size_t step_index = 0; step_index < steps.size(); ++step_index) {
            const double step = steps[step_index];
            for (int coordinate = 0; coordinate < kDof; ++coordinate) {
                Geometry plus  = position;
                Geometry minus = position;
                plus[coordinate] += step;
                minus[coordinate] -= step;
                const double numerical =
                    (evaluate(forcefield, plus).energy - evaluate(forcefield, minus).energy) / (2.0 * step);
                const double scale = std::max({1.0, std::abs(analytic.gradient[coordinate]), std::abs(numerical)});
                maximum_scaled_error[step_index] = std::max(
                    maximum_scaled_error[step_index], std::abs(analytic.gradient[coordinate] - numerical) / scale);
            }
        }
    }

    std::cout << std::setprecision(16) << "H5O2 aggressive energy/gradient FD scaled errors:"
              << " h=2e-4 " << maximum_scaled_error[0] << " h=1e-4 " << maximum_scaled_error[1] << " h=5e-5 "
              << maximum_scaled_error[2] << '\n';
    check(maximum_scaled_error[0] < 1.0e-6, "maximum_scaled_error[0]");
    check(maximum_scaled_error[1] < 2.0e-6, "maximum_scaled_error[1]");
    check(maximum_scaled_error[2] < 3.0e-6, "maximum_scaled_error[2]");
}

void low_degree_tail_seeds_match_full_tapenade_hessian() {
    auto               forcefield = make_forcefield();
    const InitialState initial    = initial_state();
    constexpr int      samples    = 64;
    for (int sample = 0; sample < samples; ++sample) {
        Geometry position = initial.position;
        for (int i = 0; i < kDof; ++i) {
            const double phase = 0.71 * (i + 1) + 1.051 * sample * (i + 1);
            position[i] += 0.12 * std::sin(phase) * sample / (samples - 1);
        }
        const Evaluation legacy     = evaluate_legacy(position, 2);
        const Evaluation production = evaluate(forcefield, position, 2);
        check(production.energy == legacy.energy, "production.energy");
        for (int i = 0; i < kDof; ++i)
            near(production.gradient[i], legacy.gradient[i], 1.0e-12, "production.gradient[i]");
        for (int i = 0; i < kDof * kDof; ++i)
            near(production.hessian[i], legacy.hessian[i % kDof * kDof + i / kDof], 1.0e-12, "production.hessian[i]");
    }
}

void hessian_ensemble_is_stable_across_geometries_and_difference_steps() {
    auto                             forcefield = make_forcefield();
    const InitialState               initial    = initial_state();
    constexpr std::array<double, 3>  steps      = {8.0e-5, 4.0e-5, 2.0e-5};
    std::array<double, steps.size()> maximum_oracle_error{};
    std::array<double, steps.size()> maximum_asymmetry{};
    double                           maximum_step_refinement               = 0.0;
    double                           maximum_analytic_translation_residual = 0.0;
    double                           maximum_fd_translation_residual       = 0.0;

    for (int sample = 0; sample < 10; ++sample) {
        const double        amplitude = 0.004 + 0.076 * static_cast<double>(sample) / 9.0;
        const Geometry      position  = distorted_geometry(initial.position, sample + 19, amplitude);
        const HessianMatrix analytic  = stored_hessian(evaluate_legacy(position, 2));
        maximum_analytic_translation_residual =
            std::max(maximum_analytic_translation_residual, translation_mode_residual(analytic));

        std::array<HessianMatrix, steps.size()> finite_difference{};
        for (std::size_t step_index = 0; step_index < steps.size(); ++step_index) {
            finite_difference[step_index] = finite_difference_hessian(forcefield, position, steps[step_index]);
            maximum_oracle_error[step_index] =
                std::max(maximum_oracle_error[step_index],
                         max_scaled_matrix_difference(analytic, finite_difference[step_index]));
            maximum_asymmetry[step_index] =
                std::max(maximum_asymmetry[step_index], max_scaled_asymmetry(finite_difference[step_index]));
            maximum_fd_translation_residual =
                std::max(maximum_fd_translation_residual, translation_mode_residual(finite_difference[step_index]));
        }
        maximum_step_refinement =
            std::max(maximum_step_refinement, max_scaled_matrix_difference(finite_difference[1], finite_difference[2]));
    }

    std::cout << std::setprecision(16) << "H5O2 Hessian ensemble oracle errors:"
              << " h=8e-5 " << maximum_oracle_error[0] << " h=4e-5 " << maximum_oracle_error[1] << " h=2e-5 "
              << maximum_oracle_error[2]
              << " max_fd_asymmetry=" << *std::max_element(maximum_asymmetry.begin(), maximum_asymmetry.end())
              << " fine_step_delta=" << maximum_step_refinement
              << " analytic_translation_residual=" << maximum_analytic_translation_residual
              << " fd_translation_residual=" << maximum_fd_translation_residual << '\n';

    check(maximum_oracle_error[0] < 2.0e-7, "maximum_oracle_error[0]");
    check(maximum_oracle_error[1] < 4.0e-7, "maximum_oracle_error[1]");
    check(maximum_oracle_error[2] < 6.0e-7, "maximum_oracle_error[2]");
    for (const double asymmetry : maximum_asymmetry) check(asymmetry < 8.0e-7, "asymmetry");
    check(maximum_step_refinement < 6.0e-7, "maximum_step_refinement");
    check(maximum_analytic_translation_residual < 1.0e-12, "maximum_analytic_translation_residual");
    check(maximum_fd_translation_residual < 8.0e-7, "maximum_fd_translation_residual");
}

void mass_weighted_hessian_spectrum_is_stable_across_difference_steps() {
    auto               forcefield                           = make_forcefield();
    const InitialState initial                              = initial_state();
    double             maximum_analytic_fd_eigenvalue_error = 0.0;
    double             maximum_step_eigenvalue_delta        = 0.0;
    double             maximum_zero_mode_magnitude          = 0.0;

    for (int sample = 0; sample < 4; ++sample) {
        const double        amplitude = 0.02 * static_cast<double>(sample);
        const Geometry      position  = distorted_geometry(initial.position, sample + 43, amplitude);
        const HessianMatrix analytic =
            mass_weighted_hessian(stored_hessian(evaluate_legacy(position, 2)), initial.mass);
        const HessianMatrix coarse =
            mass_weighted_hessian(finite_difference_hessian(forcefield, position, 4.0e-5), initial.mass);
        const HessianMatrix fine =
            mass_weighted_hessian(finite_difference_hessian(forcefield, position, 2.0e-5), initial.mass);

        Eigen::SelfAdjointEigenSolver<HessianMatrix> analytic_solver(analytic);
        Eigen::SelfAdjointEigenSolver<HessianMatrix> coarse_solver(coarse);
        Eigen::SelfAdjointEigenSolver<HessianMatrix> fine_solver(fine);
        check(analytic_solver.info() == Eigen::Success, "analytic_solver.info()");
        check(coarse_solver.info() == Eigen::Success, "coarse_solver.info()");
        check(fine_solver.info() == Eigen::Success, "fine_solver.info()");

        maximum_analytic_fd_eigenvalue_error =
            std::max(maximum_analytic_fd_eigenvalue_error,
                     (analytic_solver.eigenvalues() - fine_solver.eigenvalues()).cwiseAbs().maxCoeff());
        maximum_step_eigenvalue_delta =
            std::max(maximum_step_eigenvalue_delta,
                     (coarse_solver.eigenvalues() - fine_solver.eigenvalues()).cwiseAbs().maxCoeff());

        if (sample == 0) {
            std::array<double, kDof> absolute_eigenvalues{};
            for (int index = 0; index < kDof; ++index)
                absolute_eigenvalues[index] = std::abs(fine_solver.eigenvalues()(index));
            std::sort(absolute_eigenvalues.begin(), absolute_eigenvalues.end());
            maximum_zero_mode_magnitude = absolute_eigenvalues[5];
        }
    }

    std::cout << std::setprecision(16) << "H5O2 mass-weighted Hessian spectrum:"
              << " analytic_fd_max_eigenvalue_error=" << maximum_analytic_fd_eigenvalue_error
              << " step_max_eigenvalue_delta=" << maximum_step_eigenvalue_delta
              << " equilibrium_sixth_abs_eigenvalue=" << maximum_zero_mode_magnitude << '\n';
    check(maximum_analytic_fd_eigenvalue_error < 1.0e-9, "maximum_analytic_fd_eigenvalue_error");
    check(maximum_step_eigenvalue_delta < 1.0e-9, "maximum_step_eigenvalue_delta");
    check(maximum_zero_mode_magnitude < 5.0e-10, "maximum_zero_mode_magnitude");
}

void velocity_verlet_nve_energy_error_is_bounded_and_second_order() {
    auto               forcefield = make_forcefield();
    const InitialState initial    = initial_state();

    for (int seed = 1; seed <= 2; ++seed) {
        const Geometry      position = distorted_geometry(initial.position, seed + 71, 0.018 + 0.006 * seed);
        const NveStatistics coarse =
            run_nve(forcefield, position, initial.mass, seed, 0.20, 1000.0, ForcePath::Production);
        const NveStatistics fine =
            run_nve(forcefield, position, initial.mass, seed, 0.10, 1000.0, ForcePath::Production);
        const NveStatistics legacy_fine =
            run_nve(forcefield, position, initial.mass, seed, 0.10, 1000.0, ForcePath::Legacy);

        std::cout << std::setprecision(16) << "H5O2 NVE seed=" << seed << " E0=" << fine.initial_energy
                  << " coarse_max=" << coarse.max_abs_error << " fine_max=" << fine.max_abs_error
                  << " coarse_rms=" << coarse.rms_error << " fine_rms=" << fine.rms_error
                  << " fine_final=" << fine.final_error << " fine_half_mean_gap=" << fine.half_mean_gap
                  << " fine_fitted_drift=" << fine.fitted_drift << " legacy_fine_max=" << legacy_fine.max_abs_error
                  << " legacy_fine_rms=" << legacy_fine.rms_error << '\n';

        near(fine.initial_energy, legacy_fine.initial_energy, 2.0e-10, "fine.initial_energy");
        check(coarse.max_abs_error < 1.0e-5, "coarse.max_abs_error");
        check(fine.max_abs_error < 2.0e-6, "fine.max_abs_error");
        check(fine.max_abs_error < 0.35 * coarse.max_abs_error, "fine.max_abs_error");
        check(fine.rms_error < 0.35 * coarse.rms_error, "fine.rms_error");
        check(fine.half_mean_gap < 0.15 * fine.max_abs_error, "fine.half_mean_gap");
        check(fine.fitted_drift < 0.15 * fine.max_abs_error, "fine.fitted_drift");
        const double max_error_scale = std::max(fine.max_abs_error, legacy_fine.max_abs_error);
        const double rms_error_scale = std::max(fine.rms_error, legacy_fine.rms_error);
        check(std::abs(fine.max_abs_error - legacy_fine.max_abs_error) < 0.03 * max_error_scale + 5.0e-9,
              "std::abs(fine.max_abs_error - legacy_fine.max_abs_error)");
        check(std::abs(fine.rms_error - legacy_fine.rms_error) < 0.03 * rms_error_scale + 5.0e-9,
              "std::abs(fine.rms_error - legacy_fine.rms_error)");
    }
}

}  // namespace

int main() {
    generated_energy_and_gradient_remain_consistent_across_step_sweep();
    low_degree_tail_seeds_match_full_tapenade_hessian();
    hessian_ensemble_is_stable_across_geometries_and_difference_steps();
    mass_weighted_hessian_spectrum_is_stable_across_difference_steps();
    velocity_verlet_nve_energy_error_is_bounded_and_second_order();
}
