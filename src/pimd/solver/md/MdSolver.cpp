#include "solver/md/MdSolver.h"

#include <cmath>

#include "core/evaluation/GroupEvaluator.h"
#include "solver/md/MdIntegrator.h"

namespace psiqmd::pimd {

MdSolver::MdSolver(const input::Json& root, const System& system, AbstractModel& model, GroupEvaluator& evaluator,
                   const std::string& directory, std::uint64_t seed)
    : AbstractSolver(read_md_schedule(root)),
      evaluator_(evaluator),
      cell_(model.reference_cell()),
      primary_(evaluator.add_model("primary", model, {system.ndof(), system.dimension, !cell_.empty(), {true}})),
      seed_(seed),
      parameters_(read_md_parameters(root, system)),
      files_(root, system, model, parameters_, schedule_, directory) {
    const auto& bath = parameters_.thermostat;
    read_start(root, start_, system, &model, bath ? std::optional<Real>{bath->temperature} : std::nullopt);
    if (start_.initial && !start_.initial->cell.empty()) {
        if (cell_.empty()) { throw std::invalid_argument("isolated MD does not support a cell"); }
        // Allow rounding from length conversion. The reference cell always remains in force.
        if (!same_fixed_cell(start_.initial->cell, cell_)) {
            throw std::invalid_argument("initialization.cell must match the model's fixed cell");
        }
    }
}

RunState& MdSolver::initialize_trajectory(Step id) {
    auto& trajectory = trajectory_.emplace(MdTrajectory{RunState(seed_, id), MdState(parameters_.mass.size())});
    auto& state      = trajectory.state;
    auto& particles  = state.particles;
    if (start_.initial) {
        particles.position = start_.initial->position;
        if (!start_.initial->momentum.empty()) { particles.momentum = start_.initial->momentum; }
    } else {
        files_.read_initial_state(start_, trajectory);
        if (!start_.import_momentum.empty()) { particles.momentum = start_.import_momentum; }
    }
    if (start_.thermal_energy) {
        sample_momenta(parameters_.mass, *start_.thermal_energy, particles.momentum, trajectory.run.rng);
    }
    validate_md_state(parameters_.mass.size(), state);
    // Arrays stay in place until finalization. A new segment always evaluates the current model.
    refresh_force_ =
        evaluator_.bind(primary_, particles.position, cell_, {state.force.energy, state.force.gradient, {}, {}, {}});
    refresh_force_();
    files_.open(trajectory.run, start_.restore_rng);
    return trajectory.run;
}

void MdSolver::advance_step(Step) { integrate_md_step(parameters_, *trajectory_, refresh_force_); }

void MdSolver::check_state() { validate_md_values(trajectory_->state); }

void MdSolver::sample_observables(Step step) {
    check_state();
    const auto& state     = trajectory_->state;
    const Real  kinetic   = kinetic_energy(parameters_, state);
    const Real  potential = state.force.energy[0];
    if (!std::isfinite(kinetic + potential)) { throw std::runtime_error("nonfinite MD energy"); }
    files_.record(step, state, {potential, kinetic, potential + kinetic});
}

void MdSolver::write_checkpoint() {
    check_state();
    files_.write_checkpoint(*trajectory_);
}

void MdSolver::finalize_trajectory() {
    refresh_force_ = {};
    files_.close();
}
}  // namespace psiqmd::pimd
