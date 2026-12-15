#pragma once

/**
 * @file WaterInput.h
 * @brief Fixed O/H/H topology and resolved parameters for periodic flexible water.
 */

#include <string>

#include "core/io/input.h"
#include "core/math/constants.h"
#include "core/state/System.h"
#include "core/types/array.h"

namespace psiqmd::pimd::water {

/// Preserve the water parametrization's 332.0636 kcal/mol Å per squared elementary charge.
inline constexpr Real coulomb = 332.0636 / (units::au_2_kcal_per_mol * units::au_2_ang);

/// Parameters in atomic units. Only q-TIP4P/F uses a virtual charge and a quartic stretch.
struct Parameters {
    bool qtip;                 ///< True for q-TIP4P/F, false for SPC/Fw.
    bool intramolecular_only;  ///< SPC/Fw reference potential with stricter angle validation
    Real sigma;                ///< O-O LJ diameter, bohr
    Real epsilon;              ///< O-O LJ well depth, hartree
    Real r0;                   ///< Equilibrium O-H distance, bohr
    Real theta0;               ///< Equilibrium H-O-H angle, radians
    Real bend;                 ///< Harmonic bending constant, hartree/rad^2
    Real hydrogen;             ///< Charge per H in e
    Real negative;             ///< Charge on O or M in e
    Real alpha;                ///< Ewald splitting parameter, bohr^-1
    Real cutoff;               ///< Hard cutoff for both real-space terms, bohr
    Real skin;                 ///< Extra neighbor radius, bohr
    int  kmax;                 ///< Reciprocal integer range per axis
    Real stretch;              ///< SPC/Fw harmonic stretch constant, hartree/bohr^2
    Real depth;                ///< q-TIP4P/F Morse energy scale, hartree
    Real range;                ///< q-TIP4P/F inverse Morse length, bohr^-1
    Real gamma;                ///< Oxygen weight of the M site
};

/// Read a single water configuration in Angstrom, with a row-major BOX= cell in the comment.
InitialConfiguration read_xyz(const std::string& path);

/// Parse the optional opendf parameter file, normalize units and populate effective file metadata.
Parameters read_parameters(input::Json& metadata);

}  // namespace psiqmd::pimd::water
