// Compressed particle mesh Ewald (PME) backend for the shared electrostatics interface.
#pragma once

#include <cmath>
#include <memory>

#include "types.h"

namespace psiqmd::pimd::electrostatics {

// helPME computes the reciprocal energy, forces and virial. This wrapper adds
// self energy and converts forces to gradients. Each context owns its plans
// and mutable buffers.
class PmeBackend {
   public:
    explicit PmeBackend(const PmeConfig& config);
    ~PmeBackend();
    PmeBackend(const PmeBackend&)            = delete;
    PmeBackend& operator=(const PmeBackend&) = delete;

    // Reuse identical plans. Failed reconfiguration leaves the previous plans intact.
    void configure(const PmeConfig& config);

    // Supply a right-handed cell. Returned gradients and virials use the input
    // Cartesian frame. Borrow the result until the next evaluation.
    const ReciprocalResult& evaluate(SitesView sites, const Cell& cell);

   private:
    ReciprocalResult result_;
    struct Impl;
    std::unique_ptr<Impl> impl_;
};

}  // namespace psiqmd::pimd::electrostatics
