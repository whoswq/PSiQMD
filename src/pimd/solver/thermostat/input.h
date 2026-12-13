// Convert Langevin temperature and friction between JSON and atomic units.
#pragma once

#include "core/io/input.h"
#include "solver/thermostat/langevin.h"

namespace psiqmd::pimd {

LangevinInput read_langevin(const input::Json& section);
input::Json   encode_langevin(LangevinInput bath);

}  // namespace psiqmd::pimd
