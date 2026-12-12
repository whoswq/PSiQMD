// Layout counts shared by legacy opendf and structured startup inputs.
#pragma once

#include <optional>
#include <string>

namespace psiqmd::pimd {

// Missing trajectory and bead counts default to one. Only hybrid mode supplies a rank count.
struct LayoutCounts {
    int                ntraj;
    int                nbead;
    std::optional<int> ranks_per_trajectory;
};

// Extract only the layout from the original JSON bytes, leaving the snapshot intact.
LayoutCounts parse_layout(const std::string& snapshot);

}  // namespace psiqmd::pimd
