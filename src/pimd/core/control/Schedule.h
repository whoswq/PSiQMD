// Trajectory time grid and event intervals shared by input preparation and control.
#pragma once

#include "core/types/scalar.h"

namespace psiqmd::pimd {

enum class Flow { time_evolution, md_mc };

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
    bool writes_frame(Step step) const { return frame_interval && step % frame_interval == 0; }
    void validate() const;
};

}  // namespace psiqmd::pimd
