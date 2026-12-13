#include "solver/thermostat/input.h"

#include "core/math/constants.h"

namespace psiqmd::pimd {

using namespace input;

LangevinInput read_langevin(const Json& section) {
    fields(section, "thermostat", {"type", "temperature", "gamma"});
    if (section.at("type") != "langevin") { throw std::invalid_argument("expected thermostat.type langevin"); }
    return {temperature(section.at("temperature")),
            quantity(section.at("gamma"), "thermostat.gamma", "au^-1", "fs^-1", 1 / units::fs)};
}

Json encode_langevin(LangevinInput bath) {
    return {
        {"type",        "langevin"      },
        {"temperature", bath.temperature},
        {"gamma",       bath.gamma      }
    };
}

}  // namespace psiqmd::pimd
