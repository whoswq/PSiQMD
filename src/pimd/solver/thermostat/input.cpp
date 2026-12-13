#include "solver/thermostat/input.h"

namespace psiqmd::pimd {

using namespace input;

LangevinInput read_langevin(const Json& section) {
    fields(section, "thermostat", {"type", "temperature", "gamma"});
    if (section.at("type") != "langevin") { throw std::invalid_argument("expected thermostat.type langevin"); }
    return {quantity(section.at("temperature"), "thermostat.temperature", units::Quantity::temperature),
            quantity(section.at("gamma"), "thermostat.gamma", units::Quantity::friction)};
}

Json encode_langevin(LangevinInput bath) {
    return {
        {"type",        "langevin"      },
        {"temperature", bath.temperature},
        {"gamma",       bath.gamma      }
    };
}

}  // namespace psiqmd::pimd
