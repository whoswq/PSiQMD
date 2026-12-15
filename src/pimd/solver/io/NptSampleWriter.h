#pragma once

/**
 * @file NptSampleWriter.h
 * @brief Required NPT fields and HDF5 pressure records shared by MD and PIMD.
 *
 * Both solvers write the end-of-step cell and volume separately. The pressure
 * records use atomic units and store each matrix as nine row-major entries.
 */

#include <optional>
#include <string>
#include <vector>

#include "core/io/hdf5_io.h"
#include "core/types/scalar.h"
#include "solver/barostat/Barostat.h"

namespace psiqmd::pimd {

/// MD and PIMD append missing NPT estimators after user selections in this order.
inline std::vector<std::string> required_npt_fields(const BarostatParameters& barostat) {
    std::vector<std::string> required = {"pressure",   "volume",          "cell",           "piston_momentum", "virial",
                                         "force_cell", "pressure_volume", "pressure_virial"};
    if (barostat.cutoff_coefficient != 0) { required.emplace_back("pressure_cutoff_correction"); }
    if (barostat.mode != CellMode::Isotropic) { required.emplace_back("pressure_tensor"); }
    return required;
}

/// Bind pressure datasets once per trajectory. The caller owns the file and publishes completed samples.
class NptSampleWriter {
   public:
    NptSampleWriter(h5::File& file, Step rows, bool flexible, bool cutoff_pressure)
        : pressure_(h5::create_scalar_series<Real>(file, "pressure", rows)),
          pressure_volume_(h5::create_scalar_series<Real>(file, "pressure_volume", rows)),
          piston_(h5::create_vector_series(file, "piston_momentum", rows, flexible ? 9 : 1)),
          virial_(h5::create_vector_series(file, "virial", rows, 9)),
          pressure_virial_(h5::create_vector_series(file, "pressure_virial", rows, 9)),
          force_cell_(h5::create_vector_series(file, "force_cell", rows, 9)),
          force_stage_(h5::create_scalar_series<Step>(file, "force_stage", rows)),
          pressure_stage_(h5::create_scalar_series<Step>(file, "pressure_stage", rows)),
          pressure_force_stage_(h5::create_scalar_series<Step>(file, "pressure_force_stage", rows)) {
        if (cutoff_pressure) {
            cutoff_.emplace(h5::create_scalar_series<Real>(file, "pressure_cutoff_correction", rows));
        }
        if (flexible) { tensor_.emplace(h5::create_vector_series(file, "pressure_tensor", rows, 9)); }
    }

    /// Write the last force evaluation and piston kick to the zero-based sample row.
    void record(Step row, const NptState& state) {
        h5::write_scalar(pressure_, row, state.int_pressure);
        h5::write_scalar(pressure_volume_, row, state.pressure_volume);
        h5::write_vector(piston_, row, state.piston_momentum);
        h5::write_vector(virial_, row, state.virial);
        h5::write_vector(pressure_virial_, row, state.pressure_virial);
        h5::write_vector(force_cell_, row, state.force_cell);
        if (cutoff_) { h5::write_scalar(*cutoff_, row, state.pressure_cutoff_correction); }
        if (tensor_) { h5::write_vector(*tensor_, row, state.pressure_tensor); }
        h5::write_scalar(force_stage_, row, state.force_stage);
        h5::write_scalar(pressure_stage_, row, state.pressure_stage);
        h5::write_scalar(pressure_force_stage_, row, state.pressure_force_stage);
    }

   private:
    h5::ScalarSeries<Real> pressure_;         ///< [samples] internal pressure, hartree/bohr^3
    h5::ScalarSeries<Real> pressure_volume_;  ///< [samples] volume at the last piston kick, bohr^3
    h5::VectorSeries       piston_;           ///< [samples,1 or 9] strain momentum, atomic units
    h5::VectorSeries       virial_;           ///< [samples,9] last affine derivative, hartree
    h5::VectorSeries       pressure_virial_;  ///< [samples,9] derivative used in pressure, hartree
    h5::VectorSeries       force_cell_;       ///< [samples,9] cell at the last force evaluation, bohr

    std::optional<h5::ScalarSeries<Real>> cutoff_;  ///< [samples] cutoff correction, hartree/bohr^3
    std::optional<h5::VectorSeries>       tensor_;  ///< [samples,9] flexible-cell pressure, hartree/bohr^3

    h5::ScalarSeries<Step> force_stage_;           ///< [samples] last force evaluation within the step
    h5::ScalarSeries<Step> pressure_stage_;        ///< [samples] last piston kick within the step
    h5::ScalarSeries<Step> pressure_force_stage_;  ///< [samples] force evaluation used in that kick
};

}  // namespace psiqmd::pimd
