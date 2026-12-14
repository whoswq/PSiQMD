// The application owns the system and model longer than its solver.
#pragma once

#include <memory>

#include "core/control/AbstractSolver.h"
#include "core/evaluation/AbstractModel.h"

namespace psiqmd::pimd {

std::unique_ptr<AbstractSolver> create_solver(const input::Json& root, const System& system, AbstractModel& model,
                                              const std::string& directory, std::uint64_t seed);
}
