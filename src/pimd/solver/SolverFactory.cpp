#include "solver/SolverFactory.h"

#include "solver/md/MdSolver.h"

namespace psiqmd::pimd {

std::unique_ptr<AbstractSolver> create_solver(const input::Json& root, const System& system, AbstractModel& model,
                                              GroupEvaluator& evaluator, const std::string& directory,
                                              std::uint64_t seed) {
    const auto method = input::name(root.at("solver").at("method"), "solver.method");
    if (method == "md") { return std::make_unique<MdSolver>(root, system, model, evaluator, directory, seed); }
    throw std::invalid_argument("unsupported solver.method " + method);
}
}  // namespace psiqmd::pimd
