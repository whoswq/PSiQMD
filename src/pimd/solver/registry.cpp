#include "solver/registry.h"

#include "solver/md/run.h"

namespace psiqmd::pimd {

PreparedCalculation select_solver(const std::string& snapshot, const std::string& directory,
                                  const SolverRegistry& solvers) {
    try {
        const auto root   = input::read_json(snapshot);
        const auto layout = input::read_layout(root, input::InputMode::run);
        const auto method = input::name(root.at("solver").at("method"), "solver.method");
        const auto it     = solvers.find(method);
        if (it == solvers.end() || !it->second) { throw std::invalid_argument("unsupported solver.method " + method); }
        auto calculation = it->second(root, layout, directory);
        if (!calculation.run) { throw std::invalid_argument("missing run function for solver.method " + method); }
        return calculation;
    } catch (const input::Json::exception& error) {
        throw std::invalid_argument(std::string("invalid run input: ") + error.what());
    }
}

PreparedCalculation prepare_solver(const std::string& snapshot, const std::string& directory) {
    static const SolverRegistry solvers{
        {"md", prepare_md}
    };
    return select_solver(snapshot, directory, solvers);
}

}  // namespace psiqmd::pimd
