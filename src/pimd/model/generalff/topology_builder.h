#pragma once

/**
 * @file topology_builder.h
 * @brief Unit conversions (raw AMBER/GROMACS physical units -> atomic units) and
 *        post-read validation for generalff::Topology.
 *
 * The PIMD unit scales convert AMBER and GROMACS parameters at setup.
 */

#include <cmath>
#include <string>

#include "core/math/constants.h"
#include "topology.h"

namespace psiqmd::pimd::generalff {
namespace units {

/// AMBER stores charges as q_e * 18.2223, where 18.2223 = sqrt(332.0637...) is
/// AMBER's electrostatic conversion constant. Dividing recovers e (= au charge).
constexpr Real kAmberChargeUnit = 18.2223;

/// 1 thermochemical kcal = 4.184 kJ (exact by definition).
constexpr Real kKJPerKcal = 4.184;

// --- base factors -----------------------------------------------------------
inline Real ene_kcal() { return 1.0 / psiqmd::pimd::units::au_2_kcal_per_mol; }  ///< kcal/mol -> Eh
inline Real len_ang() { return 1.0 / psiqmd::pimd::units::au_2_ang; }            ///< Angstrom -> Bohr
inline Real ene_kj() { return ene_kcal() / kKJPerKcal; }                         ///< kJ/mol -> Eh
inline Real len_nm() { return 10.0 * len_ang(); }                                ///< nm -> Bohr

/// Convert a value with units (energy^e_pow * length^l_pow) to au.
inline Real to_au(Real value, int e_pow, int l_pow, Real ene, Real len) {
    return value * std::pow(ene, e_pow) * std::pow(len, l_pow);
}

// --- AMBER (kcal/mol, Angstrom) ---------------------------------------------
inline Real amber_length(Real x) { return to_au(x, 0, 1, ene_kcal(), len_ang()); }
inline Real amber_energy(Real e) { return to_au(e, 1, 0, ene_kcal(), len_ang()); }
inline Real amber_mass(Real m) { return m / psiqmd::pimd::units::au_2_amu; }
inline Real amber_charge(Real q) { return q / kAmberChargeUnit; }
inline Real amber_bond_k(Real k) { return to_au(k, 1, -2, ene_kcal(), len_ang()); }
inline Real amber_angle_k(Real k) { return to_au(k, 1, 0, ene_kcal(), len_ang()); }
inline Real amber_lj_A(Real a) { return to_au(a, 1, 12, ene_kcal(), len_ang()); }
inline Real amber_lj_B(Real b) { return to_au(b, 1, 6, ene_kcal(), len_ang()); }

// --- GROMACS (kJ/mol, nm) ---------------------------------------------------
inline Real gmx_length(Real x) { return to_au(x, 0, 1, ene_kj(), len_nm()); }
inline Real gmx_energy(Real e) { return to_au(e, 1, 0, ene_kj(), len_nm()); }
inline Real gmx_mass(Real m) { return m / psiqmd::pimd::units::au_2_amu; }
inline Real gmx_bond_k(Real k) { return to_au(k, 1, -2, ene_kj(), len_nm()); }
inline Real gmx_angle_k(Real k) { return to_au(k, 1, 0, ene_kj(), len_nm()); }
inline Real gmx_lj_C12(Real c) { return to_au(c, 1, 12, ene_kj(), len_nm()); }
inline Real gmx_lj_C6(Real c) { return to_au(c, 1, 6, ene_kj(), len_nm()); }

}  // namespace units

/// Cross-check structural invariants and core physical parameter domains after
/// a reader fills `topo`. On failure writes a human-readable reason to `err`
/// (if non-null) and returns false.
bool validate_topology(const Topology& topo, std::string* err = nullptr);

}  // namespace psiqmd::pimd::generalff
