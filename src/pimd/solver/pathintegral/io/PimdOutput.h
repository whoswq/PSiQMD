#pragma once

/**
 * @file PimdOutput.h
 * @brief Private HDF5 handles for one closed-path trajectory on the group leader.
 */

#include <array>
#include <filesystem>
#include <optional>
#include <tuple>
#include <vector>

#include "core/io/hdf5_io.h"
#include "solver/io/NptSampleWriter.h"
#include "solver/pathintegral/io/PimdIO.h"
#include "solver/pathintegral/io/UmbrellaWriter.h"

namespace psiqmd::pimd::pathintegral {

/// Keep the file alive until all sample and frame handles have been released.
struct PimdIO::Output {
    Output(const std::filesystem::path& dir, const PimdTrajectory& t, const PimdInput& in);

    h5::File      file;  ///< Declared before all handles that depend on it
    h5::Attribute samples    = h5::write_attribute(file, "valid_sample_count", Step{0});
    h5::Attribute count      = h5::write_attribute(file, "valid_frame_count", Step{0});
    h5::Attribute last       = h5::write_attribute(file, "last_sample_step", Step{0});
    h5::Attribute last_frame = h5::write_attribute(file, "last_frame_step", Step{0});

    std::optional<h5::ScalarSeries<Step>> steps;        ///< [samples] trajectory step
    std::optional<h5::ScalarSeries<Step>> frame_steps;  ///< [frames] trajectory step
    std::optional<h5::ScalarSeries<Real>> time;         ///< [samples] atomic time
    std::optional<h5::ScalarSeries<Real>> frame_time;   ///< [frames] atomic time
    std::optional<h5::ScalarSeries<Real>> volume;       ///< [samples] bohr^3 for NPT
    /// Selected estimators in Sample order, one scalar per sample.
    std::array<std::optional<h5::ScalarSeries<Real>>, std::tuple_size_v<Sample>> values;
    std::optional<h5::VectorSeries>  cells;     ///< [samples,9] row-major, bohr
    std::optional<UmbrellaWriter>                                                umbrella;  ///< Active window only
    std::optional<NptSampleWriter>   pressure;  ///< NPT stages only
    std::vector<h5::Series<Real, 3>> frames;    ///< [frames,P,D] per selected field, D contiguous
};

}  // namespace psiqmd::pimd::pathintegral
