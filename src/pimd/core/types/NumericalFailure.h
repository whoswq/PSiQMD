#pragma once

/**
 * @file NumericalFailure.h
 * @brief Explicit numerical failures eligible for retry during a trajectory update.
 */

#include <stdexcept>

namespace psiqmd::pimd {

/// A nonfinite evaluation or estimator. Unclassified backend and file errors are terminal.
struct NumericalFailure : std::domain_error {
    using std::domain_error::domain_error;
};

/// Keep the invalid_argument contract of MD and cell validators during initial setup.
struct InvalidNumericalState : std::invalid_argument {
    using std::invalid_argument::invalid_argument;
};

}  // namespace psiqmd::pimd
