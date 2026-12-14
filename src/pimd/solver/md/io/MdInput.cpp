#include <cmath>
#include <limits>
#include <set>

#include "solver/md/MdSolver.h"
#include "solver/md/io/MdIO.h"

namespace psiqmd::pimd {

using namespace input;

bool same_fixed_cell(ConstView actual, ConstView reference) {
    if (actual.size() != reference.size()) { return false; }
    for (std::size_t i = 0; i < actual.size(); ++i) {
        if (!(std::abs(actual[i] - reference[i]) <=
              8 * std::numeric_limits<Real>::epsilon() * std::abs(reference[i]))) {
            return false;
        }
    }
    return true;
}

// Canonical field order is shared by file metadata and the writer.
std::vector<std::string> read_frame_fields(const Json& output) {
    fields(output, "output", {"checkpoint_interval", "frame_interval", "frame_fields"});
    if (!output.contains("frame_fields")) { return {}; }
    std::set<std::string> selected;
    for (const auto& key : names(output.at("frame_fields"), "output.frame_fields")) {
        if (!selected.insert(key).second) { throw std::invalid_argument("duplicate output.frame_fields entry " + key); }
    }
    std::vector<std::string> result;
    for (const auto* key : {"position", "momentum", "gradient"}) {
        if (selected.erase(key)) { result.emplace_back(key); }
    }
    if (!selected.empty()) { throw std::invalid_argument("unknown output.frame_fields entry " + *selected.begin()); }
    return result;
}

Schedule read_md_schedule(const Json& root) {
    fields(root, "input",
           {"system", "model", "initialization", "solver", "control", "estimators", "random", "parallel", "output",
            "restart", "thermostat"});
    if (root.contains("parallel")) { fields(root.at("parallel"), "parallel", {"ranks_per_trajectory"}); }
    const auto output   = root.value("output", Json::object());
    auto       schedule = read_schedule(root.at("control"), output);
    if (!output.contains("frame_fields") || output.at("frame_fields").empty()) {
        schedule.frame_interval = 0;
    } else if (!schedule.frame_interval) {
        throw std::invalid_argument("output.frame_interval must be positive with frame_fields");
    }
    return schedule;
}

MdParameters read_md_parameters(const Json& root, const System& system) {
    const auto& solver = root.at("solver");
    fields(solver, "solver", {"method", "nbead", "representation", "action", "integrator", "dt"});
    if (solver.at("method") != "md" || count(solver.at("nbead"), "solver.nbead") != 1 ||
        solver.at("representation") != "cartesian" || solver.at("action") != "classical") {
        throw std::invalid_argument(
            "expected solver.method md, nbead 1, cartesian representation and classical action");
    }

    std::optional<LangevinInput> bath;
    if (root.contains("thermostat")) { bath = read_langevin(root.at("thermostat")); }
    return {system.physical_mass, quantity(solver.at("dt"), "solver.dt", units::Quantity::time),
            name(solver.at("integrator"), "solver.integrator"), bath};
}
}  // namespace psiqmd::pimd
