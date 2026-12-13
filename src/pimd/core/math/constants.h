// Physical conversions from opendf d26e2b6e utils/phys.h and non-averaged isotope masses from elements.h.
#pragma once

#include "core/types/scalar.h"

namespace psiqmd::pimd::units {

inline constexpr Real fs       = 41.34137333518211;  // atomic time per fs, retained from the PSiQMD input contract
inline constexpr Real au_2_amu = 0.00054857996886022891;
inline constexpr Real au_2_ang = 0.52917721042605914;
inline constexpr Real au_2_K   = 315775.01172361453;  // hartree / Boltzmann constant in kelvin
inline constexpr Real au_2_ev  = 27.211386033116707;

// Neutral isotope masses in electron masses.
inline constexpr Real mass_h = 1.00782503207 / au_2_amu;
inline constexpr Real mass_c = 12.0 / au_2_amu;
inline constexpr Real mass_n = 14.00307400478 / au_2_amu;
inline constexpr Real mass_o = 15.99491461956 / au_2_amu;

}  // namespace psiqmd::pimd::units
