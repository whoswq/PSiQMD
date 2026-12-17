#include "solver/pathintegral/io/PimdInput.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <set>

#include "solver/barostat/Barostat.h"
#include "solver/io/NptSampleWriter.h"
#include "solver/pathintegral/io/UmbrellaWriter.h"
#include "solver/thermostat/Langevin.h"

namespace psiqmd::pimd::pathintegral {

using namespace input;
Representation read_basis(const std::string& value) {
    if (value == "primitive") { return Representation::primitive; }
    if (value == "staging") { return Representation::staging; }
    if (value == "normal_mode") { return Representation::normal_mode; }
    throw std::invalid_argument("unsupported solver.representation " + value);
}

Action read_action(const std::string& a) {
    if (a == "chin4a") { return Action::chin4a; }
    if (a == "ti") { return Action::ti; }
    if (a == "g4t3v") { return Action::g4t3v; }
    if (a == "trotter") { return Action::trotter; }
    throw std::invalid_argument("unsupported solver.action " + a);
}

namespace {
Settings settings(const Json& root, const System& system, const AbstractModel& model) {
    const auto& s = root.at("solver");
    fields(s, "solver",
           {"method", "nbead", "representation", "normal_mode_convention", "action", "dt", "integrator", "sc_a",
            "split_t", "split_v", "split_c", "sc_fd_eps", "ppi_estimator_mode", "fd_eps1st", "fd_eps2nd", "umbrella"});
    Settings p{};
    if (s.at("method") != "pimd") { throw std::invalid_argument("expected solver.method pimd"); }
    p.beads = count(s.at("nbead"), "solver.nbead");
    p.basis = read_basis(s.value("representation", "staging"));
    const auto convention =
        s.value("normal_mode_convention", p.basis == Representation::normal_mode ? "scaled" : "legacy");
    p.scaled = convention == "scaled";
    if ((!p.scaled && convention != "legacy") || (p.scaled && p.basis != Representation::normal_mode)) {
        throw std::invalid_argument("invalid normal_mode_convention for representation");
    }
    p.action     = read_action(s.value("action", "trotter"));
    p.dt         = quantity(s.at("dt"), "solver.dt", units::Quantity::time);
    p.integrator = s.value("integrator", root.contains("barostat") ? "OACDB" : "BAOAB");
    if (!root.contains("thermostat")) { throw std::invalid_argument("PIMD requires a Langevin thermostat"); }
    p.thermostat = read_langevin(root.at("thermostat"), BathSchedule::Configurable);
    if (root.contains("barostat")) {
        auto       b    = root.at("barostat");
        const auto mode = b.value("mode_type", "allmodes");
        if (mode != "allmodes" && mode != "reduced") { throw std::invalid_argument("invalid barostat.mode_type"); }
        p.reduced = mode == "reduced";
        b.erase("mode_type");
        p.barostat                     = read_barostat(b, p.thermostat.temperature);
        p.barostat->cutoff_coefficient = model.cutoff_pressure_coefficient();
        const auto cell                = p.barostat->mode;
        const auto required            = cell == CellMode::Isotropic ? CellVariation::Isotropic
                                         : cell == CellMode::Diag    ? CellVariation::Diagonal
                                                                     : CellVariation::Triclinic;
        if (system.dimension != 3 || model.reference_cell().empty() || model.capabilities().cell_variation < required) {
            throw std::invalid_argument("PIMD NPT requires a compatible periodic 3D model");
        }
    }
    const auto mode = s.value("ppi_estimator_mode", "off");
    if (mode == "full") {
        p.ppi = Ppi::full;
    } else if (mode == "free_energy") {
        p.ppi = Ppi::free_energy;
    } else if (mode != "off") {
        throw std::invalid_argument("invalid solver.ppi_estimator_mode");
    }
    auto read = [&](const char* key, Real& x, bool allowed) {
        if (!s.contains(key)) { return; }
        if (!allowed) { throw std::invalid_argument(std::string("incompatible solver.") + key); }
        x = number(s.at(key), key);
    };
    read("sc_a", p.sc_a, p.action == Action::chin4a);
    read("split_t", p.split_t, p.action == Action::g4t3v);
    read("split_v", p.split_v, p.action == Action::g4t3v);
    read("split_c", p.split_c, p.action == Action::g4t3v);
    const bool high = p.action != Action::trotter;
    read("sc_fd_eps", p.sc_fd_eps, high);
    read("fd_eps1st", p.fd_eps1st, high || p.ppi == Ppi::full);
    read("fd_eps2nd", p.fd_eps2nd, high || p.ppi == Ppi::full);
    if (!(p.fd_eps1st > 0 && p.fd_eps2nd > 0 && p.sc_fd_eps > 0)) {
        throw std::invalid_argument("positive finite differences required");
    }
    if (s.contains("umbrella")) {
        p.umbrella = bias::read_umbrella(s.at("umbrella"), system, p.beads, !model.reference_cell().empty(),
                                         p.barostat.has_value());
    }
    return p;
}

void initial_path(const Json& root, PimdInput& input, const System& system, const AbstractModel& model) {
    const auto& p     = input.parameters;
    auto&       start = input.start;
    if (root.contains("restart")) {
        read_start(root, start, system, &model, p.thermostat.temperature);
        return;
    }
    const auto& init = root.at("initialization");
    fields(init, "initialization", {"position", "momentum", "cell", "temperature"});
    auto&       x   = start.initial.emplace();
    const auto& pos = init.at("position");
    if (pos == "reference") {
        start.reference_source = &model;
        x.position             = model.reference_position();
    } else {
        x.position = quantity_array(pos, "initialization.position", units::Quantity::length);
    }
    x.cell          = init.contains("cell") ? array(init.at("cell"), "initialization.cell") : input.reference_cell;
    // Replicate a single configuration only when the leader starts the trajectory.
    x.validate(system, x.position.size() == p.ndof ? 1 : p.beads);
    const auto momentum = init.value("momentum", Json("thermal"));
    if (momentum == "thermal") {
        start.thermal_energy =
            init.contains("temperature")
                ? quantity(init.at("temperature"), "initialization.temperature", units::Quantity::temperature)
                : p.thermostat.temperature;
    } else {
        if (init.contains("temperature")) {
            throw std::invalid_argument("initialization.temperature requires thermal momentum");
        }
        if (momentum != "zero") { x.momentum = array(momentum, "initialization.momentum"); }
    }
    if (!x.momentum.empty() && x.momentum.size() != phase_size(p.beads, p.ndof)) {
        throw std::invalid_argument("expected P*D bead momenta");
    }
    if (p.barostat) {
        validated_volume(p.barostat->mode, x.cell);
    } else {
        const auto& ref = input.reference_cell;
        if (x.cell.size() != ref.size()) { throw std::invalid_argument("incompatible fixed cell"); }
        for (std::size_t i = 0; i < ref.size(); ++i) {
            if (std::abs(x.cell[i] - ref[i]) > 8 * std::numeric_limits<Real>::epsilon() * std::abs(ref[i])) {
                throw std::invalid_argument("incompatible fixed cell");
            }
        }
        x.cell = ref;
    }
    if (!x.cell.empty()) { model.validate_cell(x.cell); }
}
}  // namespace
PimdInput::PimdInput(const Json& root, const System& system, const AbstractModel& model)
    : parameters(settings(root, system, model), system.physical_mass), reference_cell(model.reference_cell()) {
    fields(root, "input",
           {"solver", "system", "model", "control", "thermostat", "barostat", "random", "parallel", "restart",
            "initialization", "estimators", "output"});
    if (root.contains("parallel")) { fields(root.at("parallel"), "parallel", {"ranks_per_trajectory"}); }
    if (root.contains("random")) { fields(root.at("random"), "random", {"seed"}); }
    const auto& p      = parameters;
    const auto  output = root.value("output", Json::object());
    fields(output, "output", {"frame_fields", "frame_interval", "checkpoint_interval"});
    schedule = read_schedule(root.at("control"), output);
    if (output.contains("frame_fields")) { frames = names(output.at("frame_fields"), "output.frame_fields"); }
    std::set<std::string> seen;
    for (const auto& field : frames) {
        if (!seen.insert(field).second ||
            (field != "position" && field != "momentum" && field != "gradient" && field != "sampling_gradient")) {
            throw std::invalid_argument("unsupported or duplicate frame field " + field);
        }
    }
    if (frames.empty()) {
        schedule.frame_interval = 0;
    } else if (!schedule.frame_interval) {
        throw std::invalid_argument("frame fields require positive frame_interval");
    }
    schedule.validate();
    if (!std::isfinite(p.dt * schedule.nstep)) { throw std::invalid_argument("nonfinite terminal time"); }
    std::vector<std::string> columns(energies.begin(), energies.end());
    if (root.contains("estimators")) { columns = names(root.at("estimators"), "estimators"); }
    auto required = p.barostat ? required_npt_fields(*p.barostat) : std::vector<std::string>{};
    if (p.umbrella) {
        if (std::find(columns.begin(), columns.end(), energies[0]) == columns.end()) {
            columns.emplace_back(energies[0]);
        }
        append_umbrella_fields(required, !p.umbrella->bead);
    }
    const auto fields_by_index = estimator_fields(p);
    seen.clear();
    for (const auto& key : columns) {
        if (!seen.insert(key).second) { throw std::invalid_argument("duplicate estimator " + key); }
        if (std::find(required.begin(), required.end(), key) != required.end()) { continue; }
        const auto it = std::find(energies.begin(), energies.end(), key);
        if (it == energies.end()) { throw std::invalid_argument("unsupported or duplicate estimator " + key); }
        selected[it - energies.begin()] = *it;
    }
    for (const auto& key : required) {
        if (!seen.count(key)) { columns.push_back(key); }
    }
    const bool high = p.action != Action::trotter;
    for (std::size_t i = energies.size(); i < fields_by_index.size(); ++i) {
        if (!fields_by_index[i]) { continue; }
        selected[i] = fields_by_index[i];
        columns.emplace_back(selected[i]);
    }
    if (columns.empty() && !p.barostat && (schedule.initial_sample || schedule.sample_interval)) {
        throw std::invalid_argument("sampling requires estimators");
    }
    initial_path(root, *this, system, model);
    auto solver                      = root.at("solver");
    solver["dt"]                     = p.dt;
    solver["integrator"]             = p.integrator;
    solver["representation"]         = solver.value("representation", "staging");
    solver["action"]                 = solver.value("action", "trotter");
    solver["normal_mode_convention"] = p.scaled ? "scaled" : "legacy";
    solver["ppi_estimator_mode"]     = solver.value("ppi_estimator_mode", "off");
    if (p.action == Action::chin4a) { solver["sc_a"] = p.sc_a; }
    if (p.action == Action::g4t3v) {
        solver["split_t"] = p.split_t;
        solver["split_v"] = p.split_v;
        solver["split_c"] = p.split_c;
    }
    if (high) { solver["sc_fd_eps"] = p.sc_fd_eps; }
    if (high || p.ppi == Ppi::full) {
        solver["fd_eps1st"] = p.fd_eps1st;
        solver["fd_eps2nd"] = p.fd_eps2nd;
    }
    definition = {
        {"solver", solver},
        {"system",
         {{"dimension", system.dimension},
          {"physical_mass", system.physical_mass},
          {"atom_types", system.atom_types},
          {"bonds", system.bonds}}},
        {"model", p.umbrella ? model.ensemble_parameters() : model.parameters()},
        {"beta", p.beta},
        {"incoming_links", p.links},
        {"weights", p.weights},
        {"gradient_coefficients", p.coefficients},
        {"control",
         {{"type", "time_evolution"},
          {"nstep", schedule.nstep},
          {"check_interval", schedule.check_interval},
          {"sample_interval", schedule.sample_interval},
          {"initial_sample", schedule.initial_sample}}},
        {"thermostat", encode_langevin(p.thermostat, BathSchedule::Configurable)},
        {"estimators", columns},
        {"output",
         {{"frame_interval", schedule.frame_interval},
          {"frame_fields", frames},
          {"checkpoint_interval", schedule.checkpoint_interval}}}
    };
    if (p.umbrella) {
        definition["solver"]["umbrella"] = p.umbrella->definition;
        definition["umbrella"]           = p.umbrella->metadata;
    }
    if (p.barostat) {
        auto b                 = encode_barostat(*p.barostat);
        b["mode_type"]         = p.reduced ? "reduced" : "allmodes";
        definition["barostat"] = b;
        definition["stages"]   = {
            {"pressure",                 "last_piston_kick"                 },
            {"gradient",                 "last_force"                       },
            {"probe_cell",               "step_end"                         },
            {"cell_changes_after_force", p.npt_split->final_cell_change     },
            {"force_calls_per_step",     p.npt_split->force_calls           },
            {"pressure_at_end_volume",   p.npt_split->pressure_at_end_volume}
        };
        if (p.barostat->cutoff_coefficient != 0) {
            definition["model"]["cutoff_pressure_coefficient"] = p.barostat->cutoff_coefficient;
            definition["stages"]["pressure_cutoff_correction"] = "last_piston_kick";
        }
    }
}
}  // namespace psiqmd::pimd::pathintegral
