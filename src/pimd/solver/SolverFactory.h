#pragma once

/**
 * @file SolverFactory.h
 * @brief Construct the solver selected by `solver.method` on each MPI rank.
 */

#include <cstdint>
#include <memory>
#include <string>

#include "core/control/AbstractSolver.h"
#include "core/evaluation/AbstractModel.h"
#include "core/io/input.h"
#include "core/state/System.h"

namespace psiqmd::pimd {

/// Create a solver from the full run input, output directory and base seed for trajectory streams.
/// The caller owns the solver and must keep the model and system alive until its destruction.
/// MD borrows the mass array, so its storage and values must remain unchanged.
/// @throws std::invalid_argument if the requested solver method is unsupported.
std::unique_ptr<AbstractSolver> create_solver(const input::Json& root, const System& system, AbstractModel& model,
                                              const std::string& directory, std::uint64_t seed);

}  // namespace psiqmd::pimd
