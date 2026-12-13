#include "solver/initialization.h"

namespace psiqmd::pimd {

using namespace input;

Schedule read_schedule(const Json& control, const Json& output) {
    fields(control, "control",
           {"type", "ntraj", "nstep", "check_interval", "sample_interval", "block_length", "initial_sample"});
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
    schedule.checkpoint_interval = interval(output, "checkpoint_interval");
    schedule.frame_interval =
        output.contains("frame_interval") ? interval(output, "frame_interval") : schedule.sample_interval;
    return schedule;
}

static void read_momentum(const Json& section, Initialization& input, Array& destination, const System& system,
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
        destination = array(momentum, "initialization.momentum");
        if (destination.size() != system.ndof()) {
            throw std::invalid_argument("initialization.momentum requires D components");
        }
    }
}

void read_start(const Json& root, Initialization& input, const System& system, const std::function<Array()>& reference,
                std::optional<Real> bath_temperature) {
    if (root.contains("restart")) {
        const auto& section = root.at("restart");
        if (root.contains("initialization") && (!section.contains("mode") || section.at("mode") != "import")) {
            throw std::invalid_argument("restart conflicts with initialization");
        }
        const auto mode    = name(section.at("mode"), "restart.mode");
        input.restart.file = name(section.at("file"), "restart.file");
        if (input.restart.file.find('\0') != std::string::npos) { throw std::invalid_argument("NUL in restart.file"); }
        if (mode == "resume") {
            fields(section, "restart", {"mode", "file"});
            input.restart.mode = Start::resume;
        } else if (mode == "import") {
            fields(section, "restart", {"mode", "file", "momentum", "cell"});
            input.restart.mode     = Start::import;
            input.restart.momentum = section.value("momentum", false);
            input.restart.cell     = section.value("cell", false);
            if (root.contains("initialization")) {
                if (input.restart.momentum) {
                    throw std::invalid_argument("imported momentum conflicts with initialization");
                }
                const auto& init = root.at("initialization");
                fields(init, "initialization", {"momentum", "temperature"});
                read_momentum(init, input, input.import_momentum, system, bath_temperature);
            }
        } else {
            throw std::invalid_argument("unsupported restart.mode " + mode);
        }
        return;
    }
    const auto& section = root.at("initialization");
    fields(section, "initialization", {"position", "momentum", "cell", "temperature"});
    auto&       initial  = input.initial.emplace();
    const auto& position = section.at("position");
    if (position == "reference" && reference) {
        initial.position = reference();
    } else {
        initial.position = quantity_array(position, "initialization.position", units::Quantity::length);
    }
    if (section.contains("momentum") || section.contains("temperature")) {
        read_momentum(section, input, initial.momentum, system, bath_temperature);
    }
    if (section.contains("cell")) { initial.cell = array(section.at("cell"), "initialization.cell"); }
    initial.validate(system);
}

}  // namespace psiqmd::pimd
