#pragma once

/**
 * @file amber_reader.h
 * @brief AMBER prmtop + inpcrd -> generalff::Topology (atomic units).
 *
 * Parses the standard AMBER topology (%FLAG/%FORMAT sections) and a matching
 * inpcrd/restart coordinate file. All parameters are converted to au via
 * topology_builder units. Malformed input throws std::invalid_argument.
 */

#include <string>

#include "../topology.h"

namespace psiqmd::pimd::generalff {

/// Read an AMBER prmtop and inpcrd into a fully-populated Topology.
Topology read_amber(const std::string& prmtop_path, const std::string& inpcrd_path);

}  // namespace psiqmd::pimd::generalff
