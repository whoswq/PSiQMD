#pragma once

/**
 * @file MdOutput.h
 * @brief Private HDF5 handles for one classical trajectory on the group leader.
 */

#include <array>
#include <filesystem>
#include <optional>
#include <string>

#include "core/io/hdf5_io.h"
#include "solver/TrajectoryFile.h"
#include "solver/md/io/MdIO.h"

namespace psiqmd::pimd {

/// Open the selected series once and release them before closing the file.
struct MdIO::Output {
    /// Version 4 records the endpoint cell even for a frozen cell.
    struct CellSamples {
        CellSamples(h5::File& file, Step rows, const MdState& state, const MdOutputOptions& options);
        void record(Step row, const MdState& state);

        h5::VectorSeries                                cell;               ///< [samples,9] row-major, bohr
        h5::ScalarSeries<Real>                          volume;             ///< [samples] bohr^3
        std::optional<trajectory_file::PressureSamples> pressure;           ///< NPT stages only
        Real                                            frozen_volume = 0;  ///< Constant for this trajectory, bohr^3
    };

    /// Particle series use the frame grid independently of the sample grid.
    struct FrameSamples {
        FrameSamples(h5::File& file, Step rows, const MdOutputOptions& options);
        void record(Step row, Step step, Real time, const MdState& state);

        h5::ScalarSeries<Step> steps;  ///< [frames] trajectory step
        h5::ScalarSeries<Real> times;  ///< [frames] atomic time
        /// Each selected field has shape [frames,D] in the order defined by frame_names.
        std::array<std::optional<h5::VectorSeries>, MdOutputOptions::frame_names.size()> vectors;
    };

    Output(const std::filesystem::path& directory, const MdTrajectory& trajectory, const input::Json& definition,
           const MdOutputOptions& options);

    Step          version;  ///< Fixed-cell or variable-cell format
    std::string   encoded;  ///< Serialized run definition
    h5::File      file;     ///< Declared before all handles that depend on it
    h5::Attribute valid_samples = h5::write_attribute(file, "valid_sample_count", Step{0});
    h5::Attribute valid_frames  = h5::write_attribute(file, "valid_frame_count", Step{0});
    h5::Attribute last_sample   = h5::write_attribute(file, "last_sample_step", Step{0});
    h5::Attribute last_frame    = h5::write_attribute(file, "last_frame_step", Step{0});

    h5::ScalarSeries<Step> steps;  ///< [samples] trajectory step
    h5::ScalarSeries<Real> times;  ///< [samples] atomic time
    /// Each selected energy has shape [samples] in hartree.
    std::array<std::optional<h5::ScalarSeries<Real>>, MdOutputOptions::energy_names.size()> energies;
    std::optional<CellSamples>  cells;   ///< Version 4 endpoint cell and optional pressure
    std::optional<FrameSamples> frames;  ///< Present when frame output is enabled
};

}  // namespace psiqmd::pimd
