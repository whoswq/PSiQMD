#pragma once

/**
 * @file MdIO.h
 * @brief Import classical trajectories and write serial MD files on each group leader.
 */

#include <filesystem>
#include <memory>
#include <string>
#include <vector>

#include "core/control/Schedule.h"
#include "core/evaluation/AbstractModel.h"
#include "core/io/input.h"
#include "core/state/System.h"
#include "core/types/array.h"
#include "solver/Initialization.h"
#include "solver/barostat/Barostat.h"
#include "solver/md/MdSolverState.h"

namespace psiqmd::pimd {

/// Compare two row-major cells in bohr allowing only unit conversion roundoff.
bool same_fixed_cell(ConstView actual, ConstView reference);

// Parse the recording schedule and integrator settings before allocating a trajectory.
std::vector<std::string> read_frame_fields(const input::Json& output);
Schedule                 read_md_schedule(const input::Json& root);
MdParameters             read_md_parameters(const input::Json& root, const System& system);
input::Json              encode_barostat(const BarostatParameters& input);

/// Scalar observables computed by the solver, all in hartree.
struct MdEnergies {
    Real potential;  ///< Last potential energy
    Real kinetic;    ///< Particle kinetic energy at the step boundary
    Real total;      ///< Sum of the two particle energies
};

/// Borrow the system, parameters and schedule for the whole run. Each open/close pair
/// owns one trajectory file. Checkpoints are published independently at committed steps.
class MdIO {
   public:
    MdIO(const input::Json& root, const System& system, const AbstractModel& model, const MdParameters& params,
         const Schedule& schedule, std::filesystem::path directory);
    ~MdIO();

    /// Load the physical initial state into fresh storage and optionally replace the random stream.
    void read_initial_state(const Initialization& start, MdTrajectory& trajectory) const;

    void open(const MdTrajectory& trajectory, bool restored);
    /// Publish one complete sample and its optional frame before advancing the counts.
    void record(Step step, const MdState& state, MdEnergies energies);
    void write_checkpoint(const MdTrajectory& trajectory) const;
    void close();

   private:
    const System&               system_;
    const MdParameters&         params_;
    const Schedule&             schedule_;
    const std::filesystem::path directory_;
    input::Json                 definition_;  ///< Normalized file metadata, independent of the input document

    // HDF5 handles are confined to the active leader and released before closing the file.
    struct Output;
    std::unique_ptr<Output> output_;
};

}  // namespace psiqmd::pimd
