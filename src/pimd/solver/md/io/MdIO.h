// MD input and serial HDF5 files. Each leader owns one open output file per active trajectory.
#pragma once

#include <filesystem>
#include <memory>

#include "core/state/Trajectory.h"
#include "solver/Initialization.h"

namespace psiqmd::pimd {

struct MdParameters;
struct MdState;

// Compare two row-major cells in bohr allowing only unit conversion roundoff.
bool same_fixed_cell(ConstView actual, ConstView reference);

// Parse the recording schedule and integrator settings before allocating a trajectory.
std::vector<std::string> read_frame_fields(const input::Json& output);
Schedule                 read_md_schedule(const input::Json& root);
MdParameters             read_md_parameters(const input::Json& root, const System& system);

// Scalar observables computed by the solver, all in hartree.
struct MdEnergies {
    Real potential;
    Real kinetic;
    Real total;
};

// Borrow the system and schedule for the whole run. Each open/close pair owns one
// trajectory file. Checkpoints are published independently at committed steps.
class MdIO {
   public:
    MdIO(const input::Json& root, const System& system, const AbstractModel& model, const MdParameters& params,
         const Schedule& schedule, std::filesystem::path directory);
    ~MdIO();
    // Import only the selected initial data. Return the source step for verification only.
    Step read_initial_state(const Initialization& start, Trajectory<MdState>& trajectory) const;

    void open(const RunState& run, bool restored);
    // Publish one complete sample and its optional frame before advancing the counts.
    void record(Step step, const MdState& state, MdEnergies energies);
    void write_checkpoint(const Trajectory<MdState>& trajectory) const;
    void close();

   private:
    const System&               system_;
    const Schedule&             schedule_;
    const Real                  dt_;
    const std::filesystem::path directory_;
    input::Json                 definition_;  // Normalized file metadata. No live model or input document.
    // HDF5 handles are confined to the active leader and released before closing the file.
    struct Output;
    std::unique_ptr<Output> output_;
};

}  // namespace psiqmd::pimd
