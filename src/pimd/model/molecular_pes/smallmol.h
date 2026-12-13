// Isolated single-molecule PES in atomic units. Calls within a process must be serial.
#pragma once

#include "core/state/system.h"
#include "model/potential.h"
#include "model/species.h"

namespace psiqmd::pimd {

System    molecular_system(Species species);
Array     reference_position(Species species);
Potential smallmol(Species species, const System& system);

}  // namespace psiqmd::pimd
