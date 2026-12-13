// The application owns the system, model and evaluator longer than its solver.
#pragma once

#include "core/control/AbstractSolver.h"
#include "core/evaluation/GroupEvaluator.h"

namespace psiqmd::pimd {

std::unique_ptr<AbstractSolver> create_solver(const input::Json& root, const System& system, AbstractModel& model,
                                              GroupEvaluator& evaluator, const std::string& directory,
                                              std::uint64_t seed);
}
