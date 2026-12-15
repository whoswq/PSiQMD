#pragma once

/**
 * @file UmbrellaInput.h
 * @brief Resolve one harmonic window in atomic units, independently of the path representation.
 */

#include <memory>
#include <optional>
#include <string>

#include "core/io/input.h"
#include "solver/cv/ScalarCollectiveVariable.h"

namespace psiqmd::pimd::bias {

/// Immutable window shared between trajectories. An absent index marginalizes over all insertions.
struct UmbrellaInput {
    std::shared_ptr<const cv::ScalarCollectiveVariable> coordinate;  ///< Single-configuration CV
    std::optional<std::size_t>                          bead;    ///< Zero-based distinguished bead for fixed placement
    Real                                                center;  ///< CV units (bohr, radian or dimensionless)
    Real                                                stiffness;  ///< Hartree per squared CV unit
    input::Json definition;  ///< Normalized solver.umbrella for trajectory and checkpoint headers
    input::Json metadata;    ///< Placement schema, CV descriptor and original input
};

UmbrellaInput read_umbrella(const input::Json& section, const System& system, std::size_t beads, bool periodic,
                            bool isotropic_npt);
}  // namespace psiqmd::pimd::bias
