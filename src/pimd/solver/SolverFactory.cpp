#include "solver/SolverFactory.h"

#include "solver/md/MdSolver.h"
#include "solver/pathintegral/PimdSolver.h"

namespace psiqmd::pimd {

std::unique_ptr<AbstractSolver> create_solver(const input::Json& root, const System& system, AbstractModel& model,
                                              const std::string& directory, std::uint64_t seed) {
    const auto method = input::name(root.at("solver").at("method"), "solver.method");
    if (method == "md") { return std::make_unique<MdSolver>(root, system, model, directory, seed); }
    if (method == "pimd") { return std::make_unique<pathintegral::PimdSolver>(root, system, model, directory, seed); }
    throw std::invalid_argument("unsupported solver.method " + method);
}
}  // namespace psiqmd::pimd
