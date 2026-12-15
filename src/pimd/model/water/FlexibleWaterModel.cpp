#include "FlexibleWaterModel.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>

#include "WaterGeometry.h"
#include "core/math/element.h"

namespace psiqmd::pimd {
namespace {
input::Json check_input(const input::Json& section) {
    if (section.at("type") == "spcfw_intramolecular") {
        input::fields(section, "model", {"type", "input_xyz", "input_parm"});
        return section;
    }
    input::fields(section, "model",
                  {"type", "input_xyz", "input_parm", "electrostatics_backend", "helpme_spline_order", "helpme_grid_a",
                   "helpme_grid_b", "helpme_grid_c", "helpme_threads"});
    return section;
}
}  // namespace

FlexibleWaterModel::FlexibleWaterModel(const input::Json& section)
    : metadata_(check_input(section)),
      parameters_(water::read_parameters(metadata_)),
      initial_(water::read_xyz(input::name(section.at("input_xyz"), "model.input_xyz"))),
      tail_(parameters_.intramolecular_only || parameters_.epsilon == 0
                ? pair::Tail{}
                : pair::hard_tail(initial_.position.size() / 9, parameters_.epsilon, parameters_.sigma,
                                  parameters_.cutoff)),
      oxygen_(initial_.position.size() / 3),
      sites_(initial_.position.size()) {
    if (!parameters_.intramolecular_only) {
        nonbonded_.emplace(parameters_, initial_.cell, initial_.position.size() / 9, metadata_);
    }
    validate_cell(initial_.cell);
    if (!std::isfinite(tail_.energy) || !std::isfinite(tail_.pressure)) {
        throw std::invalid_argument("nonfinite water LJ tail coefficient");
    }
}

System FlexibleWaterModel::default_system() const {
    System system{};
    system.dimension = 3;
    // The original water force fields use the average column when isotopes are unspecified.
    for (std::size_t i = 0; i < initial_.position.size() / 3; ++i) {
        const auto symbol = i % 3 ? "H" : "O";
        const Real mass   = element(symbol).average_mass_amu / units::au_2_amu;
        system.physical_mass.insert(system.physical_mass.end(), 3, mass);
        system.atom_types.emplace_back(symbol);
        if (i % 3) { system.bonds.push_back({i - i % 3, i}); }
    }
    return system;
}

void FlexibleWaterModel::validate_system(const System& system) const {
    system.validate();
    const auto expected = default_system();
    if (system.dimension != 3 || system.atom_types != expected.atom_types || system.bonds != expected.bonds) {
        throw std::invalid_argument("water requires the XYZ O/H/H atom order and O-H bonds");
    }
}

void FlexibleWaterModel::validate_layout(const EvaluationLayout& layout) const {
    if (layout.ndof != initial_.position.size() || layout.dimension != 3 || !layout.has_cell) {
        throw std::invalid_argument("water requires a periodic 3D layout matching input_xyz");
    }
}

PeriodicCell FlexibleWaterModel::checked_cell(ConstView cell) const {
    if (cell.size() != 9) { throw std::invalid_argument("water requires nine cell entries"); }
    PeriodicCell geometry(matrix3::from_view(cell));
    // The real-space sphere is open. A pair exactly halfway across
    // a 20 angstrom orthorhombic SPC/Fw box contributes neither image.
    const Real diameter = 2 * parameters_.cutoff;
    if (nonbonded_ && (geometry.shortest_vector() < diameter ||
                       (!geometry.orthorhombic() && geometry.shortest_vector() == diameter))) {
        throw std::invalid_argument("water real-space cutoff exceeds the minimum-image limit");
    }
    return geometry;
}

void FlexibleWaterModel::evaluate(ConfigurationView configuration, ModelResult result) {
    const auto position = configuration.position;
    validate_layout({position.size(), 3, !configuration.cell.empty(), {}});
    if (!result.hessian.empty() || !result.cell_derivative.empty() ||
        (!result.gradient.empty() && result.gradient.size() != position.size()) ||
        (!result.virial.empty() && result.virial.size() != 9)) {
        throw std::invalid_argument("water supports only energy, Cartesian gradient and affine virial");
    }
    const auto cell = checked_cell(configuration.cell);
    std::fill(result.gradient.begin(), result.gradient.end(), 0);
    std::fill(result.virial.begin(), result.virial.end(), 0);
    Real energy = water::prepare_geometry(parameters_, position, cell, oxygen_, sites_, result.gradient, result.virial);
    if (nonbonded_) {
        energy += nonbonded_->evaluate(parameters_, cell, oxygen_, sites_, result.gradient, result.virial,
                                       configuration.cache_index);
    }

    // The homogeneous oxygen tail scales as 1/V. The mechanical cutoff correction is separate.
    const Real tail = tail_.energy / cell.volume();
    energy += tail;
    if (!result.virial.empty()) {
        for (int k : {0, 4, 8}) { result.virial[k] -= tail; }
    }
    if (!std::isfinite(energy)) { throw std::domain_error("nonfinite water energy"); }
    for (ConstView field : {ConstView(result.gradient), ConstView(result.virial)}) {
        for (Real value : field) {
            if (!std::isfinite(value)) { throw std::domain_error("nonfinite water derivative"); }
        }
    }
    result.energy = energy;
}
}  // namespace psiqmd::pimd
