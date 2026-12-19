#pragma once
/**
 * @file PimdIO.h
 * @brief Group leader file lifetime and initial-state imports.
 */
#include <filesystem>
#include <memory>

#include "PimdInput.h"

namespace psiqmd::pimd::pathintegral {
/// Borrows the solver input. File handles expire before a new trajectory begins.
class PimdIO {
   public:
    PimdIO(const PimdInput& input, std::filesystem::path directory);
    ~PimdIO();
    /// Fill Cartesian bead positions and propagation momenta. Recompute q and forces afterwards.
    void read_initial_state(PimdTrajectory& trajectory) const;
    void open(const PimdTrajectory& trajectory);
    void record(SamplePosition sample, const PimdState& state, const Sample& values);
    void write_checkpoint(const PimdTrajectory& trajectory) const;
    /// Invalidate both discarded row ranges without resizing the preallocated series.
    void rewind(const OutputProgress& output, Step count);
    void close();

   private:
    const PimdInput&      input_;
    std::filesystem::path directory_;
    struct Output;
    std::unique_ptr<Output> output_;
};
}  // namespace psiqmd::pimd::pathintegral
