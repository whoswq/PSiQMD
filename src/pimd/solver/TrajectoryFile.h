#pragma once

/**
 * @file TrajectoryFile.h
 * @brief Serial file naming, classical import identifiers and pressure stages shared by MD and PIMD.
 */

#include <filesystem>
#include <iomanip>
#include <optional>
#include <sstream>
#include <string>
#include <vector>

#include "core/io/hdf5_io.h"
#include "solver/barostat/Barostat.h"

namespace psiqmd::pimd::trajectory_file {

namespace fs                        = std::filesystem;
inline constexpr Step fixed_version = 3;
inline constexpr Step cell_version  = 4;
inline constexpr char units_label[] =
    "atomic units: time, position (bohr), canonical momentum, energy (hartree), positive gradient";
inline constexpr char cell_units[] =
    "atomic units: time, position and cell (bohr), canonical and strain momentum, energy and affine virial (hartree), "
    "positive gradient, volume (bohr^3), pressure (hartree/bohr^3)";

inline fs::path file_path(const fs::path& directory, const char* kind, Step id) {
    std::ostringstream name;
    name << kind << '_' << std::setw(6) << std::setfill('0') << id << ".h5";
    return directory / name.str();
}

/// Required NPT estimators, appended after user selections in this order.
inline std::vector<std::string> pressure_fields(const BarostatParameters& barostat) {
    std::vector<std::string> required = {"pressure",   "volume",          "cell",           "piston_momentum", "virial",
                                         "force_cell", "pressure_volume", "pressure_virial"};
    if (barostat.cutoff_coefficient != 0) { required.emplace_back("pressure_cutoff_correction"); }
    if (barostat.mode != CellMode::Isotropic) { required.emplace_back("pressure_tensor"); }
    return required;
}

// Dense time series for the last force and pressure stages of each sampled step.
struct PressureSamples {
    PressureSamples(h5::File& file, Step rows, bool flexible, bool cutoff_pressure)
        : pressure(h5::create_scalar_series<Real>(file, "pressure", rows)),
          pressure_volume(h5::create_scalar_series<Real>(file, "pressure_volume", rows)),
          piston(h5::create_vector_series(file, "piston_momentum", rows, flexible ? 9 : 1)),
          virial(h5::create_vector_series(file, "virial", rows, 9)),
          pressure_virial(h5::create_vector_series(file, "pressure_virial", rows, 9)),
          force_cell(h5::create_vector_series(file, "force_cell", rows, 9)),
          force_stage(h5::create_scalar_series<Step>(file, "force_stage", rows)),
          pressure_stage(h5::create_scalar_series<Step>(file, "pressure_stage", rows)),
          pressure_force_stage(h5::create_scalar_series<Step>(file, "pressure_force_stage", rows)) {
        if (cutoff_pressure) {
            cutoff.emplace(h5::create_scalar_series<Real>(file, "pressure_cutoff_correction", rows));
        }
        if (flexible) { tensor.emplace(h5::create_vector_series(file, "pressure_tensor", rows, 9)); }
    }

    void record(Step row, const NptState& state) {
        h5::write_scalar(pressure, row, state.int_pressure);
        h5::write_scalar(pressure_volume, row, state.pressure_volume);
        h5::write_vector(piston, row, state.piston_momentum);
        h5::write_vector(virial, row, state.virial);
        h5::write_vector(pressure_virial, row, state.pressure_virial);
        h5::write_vector(force_cell, row, state.force_cell);
        if (cutoff) { h5::write_scalar(*cutoff, row, state.pressure_cutoff_correction); }
        if (tensor) { h5::write_vector(*tensor, row, state.pressure_tensor); }
        h5::write_scalar(force_stage, row, state.force_stage);
        h5::write_scalar(pressure_stage, row, state.pressure_stage);
        h5::write_scalar(pressure_force_stage, row, state.pressure_force_stage);
    }

    h5::ScalarSeries<Real>                pressure;              // [samples] hartree/bohr^3
    h5::ScalarSeries<Real>                pressure_volume;       // [samples] bohr^3
    h5::VectorSeries                      piston;                // [samples,1 or 9] atomic strain momentum
    h5::VectorSeries                      virial;                // [samples,9] last affine derivative, hartree
    h5::VectorSeries                      pressure_virial;       // [samples,9] derivative used in pressure, hartree
    h5::VectorSeries                      force_cell;            // [samples,9] bohr
    std::optional<h5::ScalarSeries<Real>> cutoff;                ///< [samples] hartree/bohr^3
    std::optional<h5::VectorSeries>       tensor;                // [samples,9] hartree/bohr^3 for flexible cells
    h5::ScalarSeries<Step>                force_stage;           // [samples] last evaluation ordinal
    h5::ScalarSeries<Step>                pressure_stage;        // [samples] last pressure kick ordinal
    h5::ScalarSeries<Step>                pressure_force_stage;  // [samples] virial ordinal used in pressure
};

}  // namespace psiqmd::pimd::trajectory_file
