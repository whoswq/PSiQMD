#include "solver/Initialization.h"

#include <cmath>
#include <stdexcept>

namespace psiqmd::pimd {

using namespace input;

Array Initialization::positions(Step trajectory, std::size_t beads, std::size_t ndof) const {
    auto x = reference_source ? reference_source->initial_positions(trajectory, beads) : initial.value().position;
    if (x.size() != ndof && x.size() != checked_product(beads, ndof)) {
        throw std::invalid_argument("initial positions require one configuration or one per bead");
    }
    for (Real component : x) {
        if (!std::isfinite(component)) { throw std::invalid_argument("nonfinite initial position"); }
    }
    return x;
}

Schedule read_schedule(const Json& control, const Json& output) {
    fields(control, "control",
           {"type", "ntraj", "nstep", "check_interval", "sample_interval", "block_length", "initial_sample",
            "auto_recovery", "context_sstep", "max_context_history", "max_restart_count"});
    Schedule   schedule;
    const auto type = name(control.at("type"), "control.type");
    if (type == "md_mc") {
        schedule.flow = Flow::md_mc;
    } else if (type != "time_evolution") {
        throw std::invalid_argument("unsupported control.type " + type);
    }
    schedule.nstep               = integer(control.at("nstep"), "control.nstep");
    schedule.check_interval      = interval(control, "check_interval");
    schedule.sample_interval     = interval(control, "sample_interval");
    schedule.block_length        = interval(control, "block_length");
    schedule.initial_sample      = control.value("initial_sample", false);
    if (control.contains("auto_recovery") && !control.at("auto_recovery").is_boolean()) {
        throw std::invalid_argument("control.auto_recovery must be a boolean");
    }
    schedule.auto_recovery = control.value("auto_recovery", false);
    const auto positive    = [&](const char* key, Step& value) {
        if (control.contains(key)) { value = integer(control.at(key), std::string("control.") + key); }
        if (!value) { throw std::invalid_argument(std::string("control.") + key + " must be positive"); }
    };
    positive("context_sstep", schedule.context_sstep);
    positive("max_context_history", schedule.max_context_history);
    positive("max_restart_count", schedule.max_restart_count);
    schedule.checkpoint_interval = interval(output, "checkpoint_interval");
    schedule.frame_interval =
        output.contains("frame_interval") ? interval(output, "frame_interval") : schedule.sample_interval;
    return schedule;
}

Json encode_control(const Schedule& schedule) {
    Json control = {
        {"type",            "time_evolution"        },
        {"nstep",           schedule.nstep          },
        {"check_interval",  schedule.check_interval },
        {"sample_interval", schedule.sample_interval},
        {"initial_sample",  schedule.initial_sample }
    };
    if (schedule.auto_recovery) {
        control["auto_recovery"]       = true;
        control["context_sstep"]       = schedule.context_sstep;
        control["max_context_history"] = schedule.max_context_history;
        control["max_restart_count"]   = schedule.max_restart_count;
    }
    return control;
}

static void read_momentum(const Json& section, Initialization& input, const System& system,
                          std::optional<Real> bath_temperature) {
    const auto& momentum = section.at("momentum");
    if (momentum == "thermal") {
        if (section.contains("temperature")) {
            input.thermal_energy =
                quantity(section.at("temperature"), "initialization.temperature", units::Quantity::temperature);
        } else if (bath_temperature) {
            input.thermal_energy = *bath_temperature;
        } else {
            throw std::invalid_argument("thermal momentum requires a temperature");
        }
        return;
    }
    if (section.contains("temperature")) {
        throw std::invalid_argument("initialization.temperature requires thermal momentum");
    }
    if (momentum != "zero") {
        input.initial->momentum = array(momentum, "initialization.momentum");
        if (input.initial->momentum.size() != system.ndof()) {
            throw std::invalid_argument("initialization.momentum requires D components");
        }
    }
}

void read_start(const Json& root, Initialization& input, const System& system, const AbstractModel* model,
                std::optional<Real> bath_temperature) {
    if (root.contains("restart")) {
        const auto& section = root.at("restart");
        fields(section, "restart", {"file", "restore_rng"});
        if (root.contains("initialization")) { throw std::invalid_argument("use either restart or initialization"); }
        input.restore_rng  = section.value("restore_rng", false);
        input.restart_file = name(section.at("file"), "restart.file");
        if (input.restart_file.find('\0') != std::string::npos) { throw std::invalid_argument("NUL in restart.file"); }
        return;
    }
    const auto& section = root.at("initialization");
    fields(section, "initialization", {"position", "momentum", "cell", "temperature"});
    auto&       initial  = input.initial.emplace();
    const auto& position = section.at("position");
    if (position == "reference" && model) {
        input.reference_source = model;
        initial.position = model->reference_position();
    } else {
        initial.position = quantity_array(position, "initialization.position", units::Quantity::length);
    }
    if (section.contains("momentum") || section.contains("temperature")) {
        read_momentum(section, input, system, bath_temperature);
    }
    if (section.contains("cell")) { initial.cell = array(section.at("cell"), "initialization.cell"); }
    initial.validate(system);
}

}  // namespace psiqmd::pimd
