// Adapted from opendf d26e2b6e unitests/test_models/test_nh3_forcefield.cpp
#include "reference.h"


namespace {

constexpr int kNdof      = 12;
constexpr int kAtomCount = 4;

using Vec3 = std::array<double, 3>;

using Evaluation = Result<kNdof>;
Vec3 atom(const std::array<double, kNdof>& position, const int atom_index) {
    return {position[3 * atom_index], position[3 * atom_index + 1], position[3 * atom_index + 2]};
}

Vec3 subtract(const Vec3& left, const Vec3& right) {
    return {left[0] - right[0], left[1] - right[1], left[2] - right[2]};
}

Vec3 cross(const Vec3& left, const Vec3& right) {
    return {left[1] * right[2] - left[2] * right[1], left[2] * right[0] - left[0] * right[2],
            left[0] * right[1] - left[1] * right[0]};
}

double dot(const Vec3& left, const Vec3& right) { return left[0] * right[0] + left[1] * right[1] + left[2] * right[2]; }

Vec3 unit_hydrogen_plane_normal(const std::array<double, kNdof>& position) {
    const Vec3   hydrogen_a = atom(position, 1);
    const Vec3   normal     = cross(subtract(atom(position, 2), hydrogen_a), subtract(atom(position, 3), hydrogen_a));
    const double length     = std::sqrt(dot(normal, normal));
    check(length > 0.0, "length");
    return {normal[0] / length, normal[1] / length, normal[2] / length};
}

double signed_nitrogen_height(const std::array<double, kNdof>& position) {
    const Vec3 hydrogen_a = atom(position, 1);
    return dot(subtract(atom(position, 0), hydrogen_a), unit_hydrogen_plane_normal(position));
}

std::array<double, kNdof> reflect_in_hydrogen_plane(const std::array<double, kNdof>& position) {
    auto       reflected = position;
    const Vec3 origin    = atom(position, 1);
    const Vec3 normal    = unit_hydrogen_plane_normal(position);
    for (int atom_index = 0; atom_index < kAtomCount; ++atom_index) {
        const Vec3   displacement     = subtract(atom(position, atom_index), origin);
        const double normal_component = dot(displacement, normal);
        for (int dimension = 0; dimension < 3; ++dimension) {
            reflected[3 * atom_index + dimension] -= 2.0 * normal_component * normal[dimension];
        }
    }
    return reflected;
}

Vec3 reflect_vector(const Vec3& vector, const Vec3& normal) {
    const double normal_component = dot(vector, normal);
    return {vector[0] - 2.0 * normal_component * normal[0], vector[1] - 2.0 * normal_component * normal[1],
            vector[2] - 2.0 * normal_component * normal[2]};
}

void initial_geometry_defines_expected_umbrella_orientation() {
    auto             forcefield = smallmol(Species::nh3, molecular_system(Species::nh3));
    const auto       position   = fixed<kNdof>(reference_position(Species::nh3));
    const Evaluation evaluation = evaluate(forcefield, position, 1);

    check(std::isfinite(evaluation.energy), "std::isfinite(evaluation.energy)");
    for (const double component : evaluation.gradient) { check(std::isfinite(component), "std::isfinite(component)"); }
    const double height = signed_nitrogen_height(position);
    near(height, 0.718373983640365, 2.0e-12, "height");

    const auto mass = fixed<kNdof>(molecular_system(Species::nh3).physical_mass);
    for (int dimension = 1; dimension < 3; ++dimension) { check(mass[dimension] == mass[0], "mass[dimension]"); }
    for (int coordinate = 4; coordinate < kNdof; ++coordinate) {
        check(mass[coordinate] == mass[3], "mass[coordinate]");
    }
    check(mass[0] > mass[3], "mass[0]");
}

void evaluation_does_not_modify_input_coordinates() {
    auto forcefield = smallmol(Species::nh3, molecular_system(Species::nh3));
    auto position   = fixed<kNdof>(reference_position(Species::nh3));
    for (int coordinate = 0; coordinate < kNdof; ++coordinate) {
        position[coordinate] += 0.007 * std::sin(0.53 * static_cast<double>(coordinate + 1));
    }
    const auto original = position;
    evaluate(forcefield, position, 1);
    check(position == original, "position");
}

void dag_value_and_gradient_match_expanded_hessian_path() {
    auto       forcefield  = smallmol(Species::nh3, molecular_system(Species::nh3));
    const auto equilibrium = fixed<kNdof>(reference_position(Species::nh3));

    for (int sample = 0; sample < 32; ++sample) {
        auto         position  = equilibrium;
        const double amplitude = 0.002 + 0.078 * static_cast<double>(sample) / 31.0;
        for (int coordinate = 0; coordinate < kNdof; ++coordinate) {
            position[coordinate] += amplitude * std::sin(0.137 * static_cast<double>((sample + 1) * (coordinate + 1)) +
                                                         0.31 * static_cast<double>(coordinate));
        }

        const Evaluation value_only   = evaluate(forcefield, position, 0);
        const Evaluation dag          = evaluate(forcefield, position, 1);
        const Evaluation expanded     = evaluate(forcefield, position, 2);
        const double     energy_scale = std::max({1.0, std::abs(value_only.energy), std::abs(expanded.energy)});
        near(value_only.energy, expanded.energy, 2.0e-12 * energy_scale, "value_only.energy");
        near(dag.energy, expanded.energy, 2.0e-12 * energy_scale, "dag.energy");

        for (int coordinate = 0; coordinate < kNdof; ++coordinate) {
            const double gradient_scale =
                std::max({1.0, std::abs(dag.gradient[coordinate]), std::abs(expanded.gradient[coordinate])});
            near(dag.gradient[coordinate], expanded.gradient[coordinate], 2.0e-11 * gradient_scale,
                 "dag.gradient[coordinate]");
        }
    }
}

void hydrogen_plane_reflection_exchanges_the_two_umbrella_wells() {
    auto forcefield = smallmol(Species::nh3, molecular_system(Species::nh3));
    auto position   = fixed<kNdof>(reference_position(Species::nh3));
    for (int coordinate = 0; coordinate < kNdof; ++coordinate) {
        position[coordinate] += 0.006 * std::sin(0.73 * static_cast<double>(coordinate + 1));
    }
    const auto       reflected_position = reflect_in_hydrogen_plane(position);
    const Evaluation original           = evaluate(forcefield, position, 1);
    const Evaluation reflected          = evaluate(forcefield, reflected_position, 1);

    near(signed_nitrogen_height(reflected_position), -signed_nitrogen_height(position), 2.0e-14,
         "signed_nitrogen_height(reflected_position)");
    near(reflected.energy, original.energy, 5.0e-12, "reflected.energy");
    const Vec3 normal = unit_hydrogen_plane_normal(position);
    for (int atom_index = 0; atom_index < kAtomCount; ++atom_index) {
        const Vec3 expected = reflect_vector(atom(original.gradient, atom_index), normal);
        const Vec3 observed = atom(reflected.gradient, atom_index);
        for (int dimension = 0; dimension < 3; ++dimension) {
            near(observed[dimension], expected[dimension], 5.0e-9, "observed[dimension]");
        }
    }
}

void analytic_gradient_matches_central_energy_difference() {
    auto forcefield = smallmol(Species::nh3, molecular_system(Species::nh3));
    auto position   = fixed<kNdof>(reference_position(Species::nh3));
    for (int coordinate = 0; coordinate < kNdof; ++coordinate) {
        position[coordinate] += 0.009 * std::cos(0.41 * static_cast<double>(coordinate + 1));
    }
    const Evaluation analytic      = evaluate(forcefield, position, 1);
    constexpr double step          = 1.0e-5;
    double           maximum_error = 0.0;
    for (int coordinate = 0; coordinate < kNdof; ++coordinate) {
        auto plus  = position;
        auto minus = position;
        plus[coordinate] += step;
        minus[coordinate] -= step;
        const double numerical =
            (evaluate(forcefield, plus, 0).energy - evaluate(forcefield, minus, 0).energy) / (2.0 * step);
        maximum_error = std::max(maximum_error, std::abs(numerical - analytic.gradient[coordinate]));
    }
    check(maximum_error < 2.0e-7, "maximum_error");
}

}  // namespace

int main() {
    initial_geometry_defines_expected_umbrella_orientation();
    evaluation_does_not_modify_input_coordinates();
    dag_value_and_gradient_match_expanded_hessian_path();
    hydrogen_plane_reflection_exchanges_the_two_umbrella_wells();
    analytic_gradient_matches_central_energy_difference();
}
