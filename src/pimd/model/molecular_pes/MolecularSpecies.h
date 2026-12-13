// Atom ordering, default isotope masses and reference coordinates for the isolated molecule PESs.
#pragma once

#include "core/state/System.h"

namespace psiqmd::pimd {

enum class MolecularSpecies { h2o, h2o2, ch2o, ch4, nh3, h5o2 };
MolecularSpecies parse_species(const std::string& name);
const char*      species_name(MolecularSpecies species);
System           molecular_system(MolecularSpecies species);
Array            reference_position(MolecularSpecies species);

}  // namespace psiqmd::pimd
