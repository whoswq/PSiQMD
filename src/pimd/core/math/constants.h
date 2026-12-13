// PIMD conversion scales and historical SI constants from opendf d26e2b6e utils/phys.h.
#pragma once

#include "core/types/scalar.h"

namespace psiqmd::pimd::units {

inline constexpr Real pi       = 3.141592653589793238462643;
inline constexpr Real two_pi   = 2 * pi;
inline constexpr Real half_pi  = pi / 2;
inline constexpr Real sqrt_two = 1.414213562373095048801689;

// SI values belong to the original parameter set, including its rounding of h and hbar.
inline constexpr Real speed_of_light    = 299792458.;            // m/s
inline constexpr Real planck            = 6.62607004081e-34;     // J s
inline constexpr Real hbar              = 1.05457180013e-34;     // J s
inline constexpr Real boltzmann         = 1.3806490351e-23;      // J/K
inline constexpr Real avogadro          = 6.02214085774e23;      // mol^-1
inline constexpr Real elementary_charge = 1.602176620898e-19;    // C
inline constexpr Real electron_mass     = 9.1093835611e-31;      // kg
inline constexpr Real proton_mass       = 1.67262189821e-27;     // kg
inline constexpr Real neutron_mass      = 1.67492749804e-27;     // kg
inline constexpr Real amu_mass          = 1.66053886e-27;        // kg
inline constexpr Real coulomb_constant  = 8.9875517873681764e9;  // N m^2/C^2

// Retain the exact PSiQMD input/restart scales. In particular fs is atomic time per fs.
inline constexpr Real fs       = 41.34137333518211;
inline constexpr Real au_2_amu = 0.00054857996886022891;
inline constexpr Real au_2_ang = 0.52917721042605914;
inline constexpr Real au_2_K   = 315775.01172361453;
inline constexpr Real au_2_ev  = 27.211386033116707;

inline constexpr Real au_2_fs           = 1 / fs;
inline constexpr Real au_2_ps           = au_2_fs / 1000;
inline constexpr Real au_2_ang_per_ps   = au_2_ang / au_2_ps;
inline constexpr Real au_2_m            = au_2_ang * 1e-10;
inline constexpr Real au_2_joule        = au_2_ev * elementary_charge;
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
