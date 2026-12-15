#pragma once

/**
 * @file AnalyticModel.h
 * @brief Construct a one-dimensional polynomial or cosine, or a collinear O-H-O model.
 */

#include <memory>

#include "core/evaluation/AbstractModel.h"

namespace psiqmd::pimd {

/// Parse and bind the requested analytic potential, including its mass and coordinate conventions.
std::unique_ptr<AbstractModel> create_analytic_model(const input::Json& section);

}  // namespace psiqmd::pimd
