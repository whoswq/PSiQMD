#include "solver/pathintegral/PimdSolver.h"

#include <algorithm>
#include <cmath>
#include <utility>

#include "core/types/NumericalFailure.h"
#include "solver/pathintegral/Action.h"
#include "solver/pathintegral/Estimator.h"
#include "solver/pathintegral/PimdNptIntegrator.h"
#include "solver/pathintegral/PimdNvtIntegrator.h"

namespace psiqmd::pimd::pathintegral {

PimdSolver::PimdSolver(const input::Json& root, const System& system, AbstractModel& model,
                       const std::string& directory, std::uint64_t seed)
    : PimdSolver(PimdInput(root, system, model), system, model, directory, seed) {}
PimdSolver::PimdSolver(PimdInput in, const System& system, AbstractModel& model, const std::string& directory,
                       std::uint64_t seed)
    : AbstractSolver(in.schedule),
      input_(std::move(in)),
      seed_(seed),
      files_(input_, directory),
      primary_(model, layout(system, CacheUse::path), input_.parameters.beads),
      probes_(model, layout(system, CacheUse::probe), input_.parameters.beads),
      measurements_(model, layout(system, CacheUse::measurement), input_.parameters.beads) {
    register_evaluation("primary", primary_);
    const auto& p = input_.parameters;
    if (p.action != Action::trotter) { register_evaluation("probes", probes_); }
    if (p.ppi == Ppi::full || p.action != Action::trotter) { register_evaluation("measurements", measurements_); }
}

EvaluationLayout PimdSolver::layout(const System& system, CacheUse use) const {
    const bool virial = use == CacheUse::path && input_.parameters.barostat.has_value();
    return {
        system.ndof(), system.dimension, !input_.reference_cell.empty(), {true, false, virial},
           use
    };
}

RunState& PimdSolver::initialize_trajectory(Step id) {
    const auto& p     = input_.parameters;
    auto&       t     = active_.emplace(PimdTrajectory{RunState(seed_, id), PimdState(p)});
    auto&       s     = t.state;
    const auto& start = input_.start;
    if (start.initial) {
        const auto x = start.positions(id, p.beads, p.ndof);
        for (std::size_t offset = 0; offset < s.position.size(); offset += x.size()) {
            std::copy(x.begin(), x.end(), s.position.begin() + offset);
        }
        s.cell = start.initial->cell;
        if (!start.initial->momentum.empty()) { p.transform.momentum_from_beads(start.initial->momentum, s.p); }
        if (start.thermal_energy) { sample_momenta(p.transform.mass, *start.thermal_energy, s.p, t.run.rng); }
    } else {
        files_.read_initial_state(t);
    }
    p.transform.to_modes(s.position, s.q);
    bind_force();
    if (!s.cell.empty()) { primary_.validate_cell(); }
    if (s.npt) { s.npt->volume = validated_volume(p.barostat->mode, s.cell); }
    refresh_force(p, s, primary_, probes_, 0);
    if (s.npt) { initialize_pressure(p, s); }
    check_state();
    files_.open(t);
    return t.run;
}

void PimdSolver::bind_force() {
    auto& s = active_->state;
    primary_.bind(s.position, s.cell, {s.energy, s.gradient, {}, s.virial, {}});
}

AbstractSolver::Restore PimdSolver::capture_recovery() {
    return [this, saved = static_cast<PimdSnapshot&>(active_->state)](const OutputProgress& output, Step count) {
        primary_.unbind();
        static_cast<PimdSnapshot&>(active_->state) = saved;
        bind_force();
        files_.rewind(output, count);
    };
}

void PimdSolver::advance_step(Step) {
    const auto& p = input_.parameters;
    if (p.npt_split) {
        integrate_npt(p, *active_, primary_, probes_);
    } else {
        integrate_nvt(p, *active_, primary_, probes_);
    }
}

void PimdSolver::check_state() {
    const auto& s     = active_->state;
    const auto  check = [](ConstView values, const char* field) {
        for (Real value : values) {
            if (!std::isfinite(value)) { throw NumericalFailure(std::string("nonfinite PIMD state in ") + field); }
        }
    };
    check(s.q, "q");
    check(s.p, "p");
    check(s.position, "position");
    check(s.cell, "cell");
    check(s.energy, "energy");
    check(s.gradient, "gradient");
    check(s.virial, "virial");
    check(s.sampling, "sampling");
    check(s.integration, "integration");
    if (s.npt) { validate_npt_state(*input_.parameters.barostat, s.cell, *s.npt); }
}

void PimdSolver::sample_observables(SamplePosition sample) {
    auto&      s      = active_->state;
    const auto result = estimate(input_.parameters, s, measurements_);
    files_.record(sample, s, result);
}

void PimdSolver::write_checkpoint() { files_.write_checkpoint(*active_); }
void PimdSolver::finalize_trajectory() {
    primary_.unbind();
    files_.close();
}
}  // namespace psiqmd::pimd::pathintegral
