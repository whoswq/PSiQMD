#include "solver/pathintegral/io/UmbrellaWriter.h"

#include <array>
#include <cmath>
#include <stdexcept>

#include "core/types/NumericalFailure.h"

namespace psiqmd::pimd::pathintegral {
namespace {
/// Umbrella datasets share the sample grid, including when no Cartesian frames are requested.
constexpr std::array<const char*, 2> umbrella_energies = {"umbrella_bias_energy", "biased_potential_energy"};
constexpr std::array<const char*, 2> fixed_fields      = {"reaction_coordinate", "ppi_cv_force_projection"};
constexpr std::array<const char*, 6> cyclic_fields = {"reaction_coordinate_beads",      "ppi_cv_force_projection_beads",
                                                      "umbrella_component_mean_energy", "umbrella_effective_bead_count",
                                                      "umbrella_weight_entropy",        "umbrella_max_bead_weight"};

}  // namespace

void append_umbrella_fields(std::vector<std::string>& fields, bool cyclic) {
    fields.insert(fields.end(), umbrella_energies.begin(), umbrella_energies.end());
    if (cyclic) {
        fields.insert(fields.end(), cyclic_fields.begin(), cyclic_fields.end());
    } else {
        fields.insert(fields.end(), fixed_fields.begin(), fixed_fields.end());
    }
}

UmbrellaWriter::UmbrellaWriter(h5::File& file, std::size_t rows, std::size_t beads, bool cyclic)
    : bias_(file, umbrella_energies[0], {rows}), total_(file, umbrella_energies[1], {rows}) {
    if (cyclic) {
        coordinates_.emplace(h5::create_vector_series(file, cyclic_fields[0], rows, beads));
        projections_.emplace(h5::create_vector_series(file, cyclic_fields[1], rows, beads));
        for (std::size_t i = 2; i < cyclic_fields.size(); ++i) {
            diagnostics_.push_back(h5::create_scalar_series<Real>(file, cyclic_fields[i], rows));
        }
    } else {
        coordinate_.emplace(h5::create_scalar_series<Real>(file, fixed_fields[0], rows));
        projection_.emplace(h5::create_scalar_series<Real>(file, fixed_fields[1], rows));
    }
}

void UmbrellaWriter::record(std::size_t row, const bias::UmbrellaFrame& frame, Real potential) {
    const Real biased_potential = potential + frame.energy;
    if (!std::isfinite(biased_potential)) { throw NumericalFailure("nonfinite biased_potential_energy"); }
    h5::write_scalar(bias_, row, frame.energy);
    h5::write_scalar(total_, row, biased_potential);
    if (coordinate_) {
        h5::write_scalar(*coordinate_, row, frame.coordinate.front());
        h5::write_scalar(*projection_, row, frame.projection.front());
        return;
    }
    h5::write_vector(*coordinates_, row, frame.coordinate);
    h5::write_vector(*projections_, row, frame.projection);
    h5::write_scalar(diagnostics_[0], row, frame.component_mean);
    h5::write_scalar(diagnostics_[1], row, frame.effective_beads);
    h5::write_scalar(diagnostics_[2], row, frame.entropy);
    h5::write_scalar(diagnostics_[3], row, frame.max_weight);
}
}  // namespace psiqmd::pimd::pathintegral
