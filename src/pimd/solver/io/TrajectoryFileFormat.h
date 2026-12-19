#pragma once

/**
 * @file TrajectoryFileFormat.h
 * @brief File names, format versions and unit labels for MD and PIMD trajectories and checkpoints.
 */

#include <filesystem>
#include <iomanip>
#include <sstream>

#include "core/io/hdf5_io.h"
#include "core/state/Trajectory.h"
#include "core/types/scalar.h"

namespace psiqmd::pimd::trajectory_format {

// PIMD can also import both classical formats.
inline constexpr Step fixed_version = 3;  ///< Classical MD with a fixed cell or no cell
inline constexpr Step cell_version  = 4;  ///< Classical MD with a sampled cell, including frozen cells
inline constexpr Step path_version  = 5;  ///< Closed-path PIMD

inline constexpr char fixed_units[] =
    "atomic units: time, position (bohr), canonical momentum, energy (hartree), positive gradient";
inline constexpr char cell_units[] =
    "atomic units: time, position and cell (bohr), canonical and strain momentum, energy and affine virial (hartree), "
    "positive gradient, volume (bohr^3), pressure (hartree/bohr^3)";
inline constexpr char path_units[] =
    "atomic units: Cartesian bead positions (bohr), propagation momenta, positive gradients, energies (hartree), "
    "pressure (hartree/bohr^3)";

/// Withdraw the discarded tail on both grids before allowing any replacement writes.
inline void rewind_output(h5::File& file, const OutputProgress& output, Step count) {
    file.getAttribute("valid_frame_count").write(output.frames);
    file.getAttribute("valid_sample_count").write(output.samples);
    file.getAttribute("last_frame_step").write(output.last_frame.value_or(0));
    file.getAttribute("last_sample_step").write(output.last_sample.value_or(0));
    file.getAttribute("recovery_count").write(count);
    file.flush();
}

/// Use the global trajectory ID for both trajectory and checkpoint names.
inline std::filesystem::path file_path(const std::filesystem::path& directory, const char* kind, Step id) {
    std::ostringstream name;
    name << kind << '_' << std::setw(6) << std::setfill('0') << id << ".h5";
    return directory / name.str();
}

}  // namespace psiqmd::pimd::trajectory_format
