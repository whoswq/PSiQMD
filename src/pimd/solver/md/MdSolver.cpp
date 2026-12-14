#include "solver/md/MdSolver.h"

#include <cmath>
#include <stdexcept>

#include "solver/md/NptIntegrator.h"
#include "solver/md/NvtIntegrator.h"

namespace psiqmd::pimd {

namespace {
EvaluationLayout md_layout(const System& system, const AbstractModel& model, const MdParameters& params) {
    const bool periodic = !model.reference_cell().empty();
    if (params.barostat) {
        const auto mode     = params.barostat->mode;
        const auto required = mode == CellMode::Isotropic ? CellVariation::Isotropic
                              : mode == CellMode::Diag    ? CellVariation::Diagonal
                                                          : CellVariation::Triclinic;
        const auto caps     = model.capabilities();
        if (!periodic || !caps.explicit_cell || caps.cell_variation < required) {
            throw std::invalid_argument("NPT requires a periodic model supporting the requested cell variation");
        }
    }
    return {
        system.ndof(), system.dimension, periodic, {true, false, params.barostat.has_value()}
    };
}
}  // namespace

MdSolver::MdSolver(const input::Json& root, const System& system, AbstractModel& model, GroupEvaluator& evaluator,
                   const std::string& directory, std::uint64_t seed)
    : AbstractSolver(read_md_schedule(root)),
      evaluator_(evaluator),
      model_(model),
      seed_(seed),
      parameters_(read_md_parameters(root, system)),
      primary_(evaluator.add_model("primary", model, md_layout(system, model, parameters_))),
      files_(root, system, model, parameters_, schedule_, directory) {
    const auto& bath = parameters_.thermostat;
    read_start(root, start_, system, &model, bath ? std::optional<Real>{bath->temperature} : std::nullopt);
    if (start_.initial) {
        auto&      cell      = start_.initial->cell;
        const auto reference = model.reference_cell();
        if (reference.empty() && !cell.empty()) { throw std::invalid_argument("isolated MD does not support a cell"); }
        if (parameters_.barostat) {
            if (cell.empty()) { cell = reference; }
            validated_volume(parameters_.barostat->mode, cell);
            model.validate_cell(cell);
        } else if (!cell.empty() && !same_fixed_cell(cell, reference)) {
            throw std::invalid_argument("initialization.cell must match the model's fixed cell");
        } else {
            cell = reference;
        }
    }
}

RunState& MdSolver::initialize_trajectory(Step id) {
    auto& trajectory = trajectory_.emplace(MdTrajectory{RunState(seed_, id), MdState(parameters_.mass.size())});
    auto& state      = trajectory.state;
    auto& particles  = state.particles;
    if (parameters_.barostat) { state.npt.emplace(parameters_.barostat->mode); }
    if (start_.initial) {
        particles.position = start_.initial->position;
        state.cell.cell    = start_.initial->cell;
        if (!start_.initial->momentum.empty()) { particles.momentum = start_.initial->momentum; }
    } else {
        files_.read_initial_state(start_, trajectory);
    }
    if (start_.thermal_energy) {
        sample_momenta(parameters_.mass, *start_.thermal_energy, particles.momentum, trajectory.run.rng);
    }
    validate_md_state(parameters_.mass.size(), state);
    if (!state.cell.cell.empty()) { model_.validate_cell(state.cell.cell); }
    model_.reset_evaluation_cache();

    // Bind only after loading the initial arrays. Every run starts with a new force evaluation.
    const View virial = state.npt ? View(state.npt->virial) : View{};
    refresh_force_    = evaluator_.bind(primary_, particles.position, state.cell.cell,
                                        {state.force.energy, state.force.gradient, {}, virial, {}});
    if (state.npt) {
        initialize_npt(parameters_, state, refresh_force_);
    } else {
        refresh_force_();
    }
    files_.open(trajectory, start_.restore_rng);
    return trajectory.run;
}

void MdSolver::advance_step(Step) {
    if (parameters_.npt_split) {
        integrate_npt_step(parameters_, *trajectory_, refresh_force_, [this](ConstView h) { model_.validate_cell(h); });
    } else if (parameters_.nvt_split) {
        integrate_nvt_step(parameters_, *trajectory_, refresh_force_);
    } else {
        integrate_nve_step(parameters_, trajectory_->state, refresh_force_);
    }
}

void MdSolver::check_state() {
    validate_md_values(trajectory_->state);
    if (parameters_.barostat) { validate_npt_state(*parameters_.barostat, trajectory_->state); }
}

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
