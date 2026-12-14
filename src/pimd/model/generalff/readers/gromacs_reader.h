#pragma once

/**
 * @file gromacs_reader.h
 * @brief GROMACS .top + .gro -> generalff::Topology (atomic units).
 *
 * Populates the same Topology as the AMBER reader. Supports the common
 * AMBER/OPLS-port subset: [defaults] (comb-rule 2 = Lorentz-Berthelot or 3 =
 * geometric), [atomtypes], [moleculetype]/[atoms], [bonds] (func 1), [pairs],
 * [angles] (func 1, 5=Urey-Bradley), [dihedrals] (func 1/9 proper, 4 periodic
 * improper), [exclusions], and [molecules] expansion. Exclusions absent from the
 * file are generated from the bond graph up to nrexcl.
 *
 * The reader rejects the following constructs.
 * C-preprocessor #ifdef/#define (use `grompp -pp` to pre-flatten), comb-rule 1,
 * Ryckaert-Bellemans / harmonic-improper dihedrals and [settles]/[constraints].
 */

#include <string>

#include "../topology.h"

namespace psiqmd::pimd::generalff {

Topology read_gromacs(const std::string& top_path, const std::string& gro_path);

}  // namespace psiqmd::pimd::generalff
