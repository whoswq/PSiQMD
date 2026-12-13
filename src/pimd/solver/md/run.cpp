#include "solver/md/run.h"

#include <cmath>
#include <memory>
#include <set>

#include "core/control/setup.h"
#include "solver/md/io/trajectory.h"

namespace psiqmd::pimd {

namespace {

MdAdvance select_md(const MdInput& input, Derivatives& request) {
    const auto& d = input.definition;
    if ((input.initial && !input.initial->cell.empty()) || input.restart.cell) {
        throw std::invalid_argument("isolated MD does not support a cell");
    }
    if (!std::isfinite(d.schedule.nstep * d.dt)) { throw std::invalid_argument("nonfinite terminal time"); }
    std::set<std::string> fields;
    for (const auto& name : d.estimators) {
        if ((name != "kinetic_energy" && name != "potential_energy" && name != "total_energy") ||
            !fields.insert(name).second) {
            throw std::invalid_argument("unsupported or duplicate estimator " + name);
        }
    }
    const Registry<MdAdvance> updates{
        {"velocity_verlet", {velocity_verlet, {true}}},
        {"BAOAB",           {baoab, {true}}          }
    };
    const auto advance = select_component(updates, "solver.integrator", d.integrator, request);
    if ((advance == baoab) != d.thermostat.has_value()) {
        throw std::invalid_argument("BAOAB requires a Langevin thermostat and velocity_verlet requires no thermostat");
    }
    return advance;
}

md_io::MdTrajectory initialize_md(const MdInput& input, Step id, md_io::TrajectoryWriter& writer) {
    const auto& d = input.definition;
    if (input.restart.mode == Start::resume) { return writer.restore(input.restart.file); }

    // Both new-segment paths draw only for an explicitly requested Maxwell distribution.
    const auto initialize = [&](const InitialConfiguration& initial, RandomEngine& rng) {
        MdState state(d.system.ndof());
        state.particles.position = initial.position;
        if (input.thermal_energy) {
            sample_momenta(d.system.physical_mass, *input.thermal_energy, state.particles.momentum, rng);
        } else if (!initial.momentum.empty()) {
            state.particles.momentum = initial.momentum;
        } else if (!input.import_momentum.empty()) {
            state.particles.momentum = input.import_momentum;
        }
        validate_md_state(d.system.ndof(), state);
        return state;
    };
    if (input.restart.mode == Start::import) {
        const auto source = md_io::read_initial(input.restart, d, id);
        return import_initial(d, id, source, input.restart, initialize);
    }
    RunState run(d.seed, id);
    auto     state = initialize(input.initial.value(), run.rng);
    return {std::move(run), std::move(state)};
}

}  // namespace

MdCalculation::MdCalculation(MdInput input, std::filesystem::path directory)
    : input_(std::move(input)),
      directory_(std::move(directory)),
      params_(input_.definition.system.physical_mass, input_.definition.dt, input_.definition.thermostat),
      potential_(input_.definition.model.make_potential(input_.definition.system)),
      layout_{params_.mass.size(), input_.definition.system.dimension, false, {}},
      advance_(select_md(input_, layout_.request)) {
    validate_potential(potential_, layout_);
}

void MdCalculation::propagate(Step id, const EvaluateBeads& evaluate) const {
    const auto&             d = input_.definition;
    md_io::TrajectoryWriter writer(directory_, d, id);
    auto                    live  = initialize_md(input_, id, writer);
    auto&                   run   = live.run;
    auto&                   state = live.state;
    MdWorkspace             work;
    // A continuation already has a checked endpoint. Bind only after the final move into live.
    const auto force =
        evaluate.bind(state.particles.position, {}, {state.force.energy, state.force.gradient, {}, {}, {}});
    const MdRefresh refresh = [&](MdState&, MdWorkspace&, StepInfo) { force(); };

    Operations ops;
    ops.prepare    = [&](StepInfo info) { refresh(state, work, info); };
    ops.advance    = [&](StepInfo info) { advance_(params_, state, work, refresh, run.rng, info); };
    ops.check      = [&](StepInfo) { validate_md_values(state); };
    ops.record     = make_recorder([&](StepInfo) { return kinetic_energy(params_, state); },
                                   [&](StepInfo info, Real kinetic) { writer.record(info.step, state, kinetic); });
    ops.checkpoint = [&](const RunState&) { writer.checkpoint(live); };
    ops.finish     = [&](StepInfo) {
        validate_md_values(state);
        writer.close();
    };
    try {
        run_trajectory(d.schedule, run, ops);
    } catch (const std::exception& error) {
        throw std::runtime_error("next step " + std::to_string(run.next_step) + ": " + error.what());
    }
}

bool MdCalculation::run(const TrajectoryGroups& groups) const {
    RunLeader leader;
    if (!on_each_rank(MPI_COMM_WORLD, "MD leader binding", [&] {
            if (groups.is_leader()) {
                leader = [this](int id, const EvaluateBeads& evaluate) {
                    try {
                        propagate(id, evaluate);
                    } catch (const std::exception& error) {
                        throw std::runtime_error("trajectory " + std::to_string(id) + ": " + error.what());
                    }
                };
            }
        })) {
        return false;
    }
    return run_trajectories(groups, 1, layout_, potential_, leader);
}

PreparedCalculation prepare_md(const input::Json& root, const LayoutCounts& layout, const std::string& directory) {
    auto calculation = std::make_shared<MdCalculation>(read_md_input(root, layout), directory);
    return {[calculation](const TrajectoryGroups& groups) { return calculation->run(groups); },
            "Classical MD completed."};
}

}  // namespace psiqmd::pimd
