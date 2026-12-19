// Trajectory time grid and event intervals shared by input preparation and control.
#pragma once

#include <optional>

#include "core/types/scalar.h"

namespace psiqmd::pimd {

enum class Flow { time_evolution, md_mc };

/// Destination of one sample. The leader advances progress only after publication succeeds.
struct SamplePosition {
    Step                step;        ///< Completed step, including zero for the initial sample
    Step                sample_row;  ///< Zero-based sample index
    std::optional<Step> frame_row;   ///< Zero-based frame index when this sample includes a frame
};

// Fixed time grid in completed steps. Zero disables an interval. An exchange follows each complete block in md_mc.
struct Schedule {
    Flow flow                = Flow::time_evolution;
    Step nstep               = 0;
    Step check_interval      = 0;
    Step sample_interval     = 0;
    Step checkpoint_interval = 0;
    Step block_length        = 0;
    bool initial_sample      = false;
    Step frame_interval      = 0;  // A frame is committed with its corresponding sample.
    bool auto_recovery       = false;  ///< Retry numerical failures inside this trajectory only
    Step context_sstep       = 1000;   ///< Full steps between in-memory snapshots
    Step max_context_history = 5;      ///< Maximum retained boundaries on the leader
    Step max_restart_count   = 10;     ///< Cumulative failure limit, including the terminal attempt
    bool writes_frame(Step step) const { return frame_interval && step % frame_interval == 0; }
    void validate() const;
};

}  // namespace psiqmd::pimd
