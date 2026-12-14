// CODATA 2022 physical constants and atomic unit conversions for PIMD.
#pragma once

#include "core/types/scalar.h"

namespace psiqmd::pimd::units {

inline constexpr Real pi       = 3.141592653589793238462643;
inline constexpr Real two_pi   = 2 * pi;
inline constexpr Real half_pi  = pi / 2;
inline constexpr Real sqrt_two = 1.414213562373095048801689;

// NIST 2022 adjustment, archived in codata/allascii-2022.txt.
inline constexpr char constants_version[] = "CODATA 2022";

// Exact SI definitions and the reduced Planck constant.
inline constexpr Real speed_of_light    = 299792458.;       // m/s
inline constexpr Real planck            = 6.62607015e-34;   // J s
inline constexpr Real hbar              = planck / two_pi;  // J s
inline constexpr Real boltzmann         = 1.380649e-23;     // J/K
inline constexpr Real avogadro          = 6.02214076e23;    // mol^-1
inline constexpr Real elementary_charge = 1.602176634e-19;  // C

// Adjusted values. The tabulated electron mass in u is more precise than the
// ratio of the two separately rounded masses in kg.
inline constexpr Real electron_mass       = 9.1093837139e-31;                    // kg
inline constexpr Real proton_mass         = 1.67262192595e-27;                   // kg
inline constexpr Real neutron_mass        = 1.67492750056e-27;                   // kg
inline constexpr Real amu_mass            = 1.66053906892e-27;                   // kg
inline constexpr Real vacuum_permittivity = 8.8541878188e-12;                    // F/m
inline constexpr Real coulomb_constant    = 1 / (4 * pi * vacuum_permittivity);  // N m^2/C^2

inline constexpr Real au_2_amu   = 5.485799090441e-4;    // u
inline constexpr Real au_2_m     = 5.29177210544e-11;    // m
inline constexpr Real au_2_joule = 4.3597447222060e-18;  // J
inline constexpr Real au_2_s     = 2.4188843265864e-17;  // s

inline constexpr Real fs                = 1e-15 / au_2_s;  // atomic time units per fs
inline constexpr Real au_2_ang          = au_2_m * 1e10;
inline constexpr Real au_2_K            = au_2_joule / boltzmann;
inline constexpr Real au_2_ev           = au_2_joule / elementary_charge;
inline constexpr Real au_2_fs           = 1 / fs;
inline constexpr Real au_2_ps           = au_2_fs / 1000;
inline constexpr Real au_2_ang_per_ps   = au_2_ang / au_2_ps;
inline constexpr Real au_2_j_per_mol    = au_2_joule * avogadro;
inline constexpr Real au_2_kcal_per_mol = au_2_j_per_mol / 4184;
inline constexpr Real au_2_wn           = au_2_joule / (100 * planck * speed_of_light);  // cm^-1
inline constexpr Real au_2_newton       = au_2_joule / au_2_m;
inline constexpr Real au_2_pascal       = au_2_newton / (au_2_m * au_2_m);

// Non-averaged masses from opendf elements.h, distinct from explicit isotope labels.
inline constexpr Real mass_h_amu = 1.00782503207;
inline constexpr Real mass_c_amu = 12.0;
inline constexpr Real mass_n_amu = 14.00307400478;
inline constexpr Real mass_o_amu = 15.99491461956;
inline constexpr Real mass_h     = mass_h_amu / au_2_amu;
inline constexpr Real mass_c     = mass_c_amu / au_2_amu;
inline constexpr Real mass_n     = mass_n_amu / au_2_amu;
inline constexpr Real mass_o     = mass_o_amu / au_2_amu;

}  // namespace psiqmd::pimd::units
