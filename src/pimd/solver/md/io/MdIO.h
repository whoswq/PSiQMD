#pragma once

/**
 * @file MdIO.h
 * @brief Import classical trajectories and write serial MD files on each group leader.
 */

#include <filesystem>
#include <memory>

#include "core/control/Schedule.h"
#include "solver/Initialization.h"
#include "solver/md/MdSolverState.h"
#include "solver/md/io/MdInput.h"

namespace psiqmd::pimd {

/// Scalar observables computed by the solver, all in hartree.
struct MdEnergies {
    Real potential;  ///< Last potential energy
    Real kinetic;    ///< Particle kinetic energy at the step boundary
    Real total;      ///< Sum of the two particle energies
};

/// Each open/close pair owns one trajectory file on the group leader.
/// Checkpoints are published independently at committed steps.
class MdIO {
   public:
    MdIO(MdOutputOptions options, std::filesystem::path directory);
    ~MdIO();

    /// Load the physical initial state into fresh storage and optionally replace the random stream.
    void read_initial_state(const Initialization& start, MdTrajectory& trajectory) const;

    void open(const MdTrajectory& trajectory, bool restored);
    /// Use the next contiguous rows supplied by AbstractSolver, starting at zero on each grid.
    /// Publish both grids together. Discard this destination if publication fails.
    void record(SamplePosition sample, const MdState& state, MdEnergies energies);
    void write_checkpoint(const MdTrajectory& trajectory) const;
    /// Invalidate both discarded row ranges without resizing the preallocated series.
    void rewind(const OutputProgress& output, Step count);
    void close();

   private:
    const MdOutputOptions       options_;
    const std::filesystem::path directory_;

    // HDF5 handles are confined to the active leader and released before closing the file.
    struct Output;
    std::unique_ptr<Output> output_;
};

}  // namespace psiqmd::pimd
