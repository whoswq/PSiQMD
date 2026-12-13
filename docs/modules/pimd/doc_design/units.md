# Physical units and isotope masses

The [JSON reader](../../../../src/pimd/core/io/input.cpp) converts inputs once during setup. MD and ring-polymer setup use the same conversions. The [MD guide](../doc_guide/md.md#units-and-isotopes) lists the accepted JSON forms. Scalar fields require positive finite values. Positions can have either sign or be zero. Unknown units, malformed numbers, extra tokens and nonfinite results fail before propagation.

## Unit conversions

Construct a [Unit](../../../../src/pimd/core/math/physics.h) with a quantity and a case-sensitive symbol. Reuse it across array entries. For example, `units::to_atomic(x, {units::Quantity::length, "Å"})` returns a length in bohr. Use `from_atomic` for the reverse direction. The [conversion table](../../../../src/pimd/core/math/physics.cpp) also covers area, volume, frequency, angular frequency, energy, velocity, force, pressure and mass density for C++ callers. Each symbol represents a complete unit. A JSON field accepts only the units in its guide.

Friction is an inverse time. Frequency counts cycles and angular frequency counts radians in the supplied interval. Each converts to its own count per atomic time. The library does not infer a conversion between them. Spectroscopic `cm^-1` denotes energy through $E=hc\tilde{\nu}$ with Planck's constant $h$, the speed of light $c$ and wavenumber $\tilde{\nu}$. A temperature in kelvin gives $k_\mathrm{B}T$ in hartree. Energy units specify this thermal energy directly. A molar energy is divided by the Avogadro constant once to obtain energy per particle. One thermochemical kcal is 4184 J.

The [constants](../../../../src/pimd/core/math/constants.h) preserve the historical opendf `d26e2b6e` SI parameters and PSiQMD input scales. The original `utils/phys.h` derives 41.34137336036822 atomic time units per fs. PSiQMD uses **41.34137333518211** to preserve time steps and thermostat parameters in existing files. All time, rate and velocity conversions follow this convention. Convert ps through fs and inverse ps through inverse fs before applying the original factors. Length uses 0.52917721042605914 Å per bohr, including for derived units. Constants internal to fitted Fortran potentials retain their fit conventions.

## Mass selection

The [element table](../../../../src/pimd/core/math/element.cpp) retains all 118 elements and 354 explicit neutral isotope masses from opendf `d26e2b6e` `utils/elements.h`. The [lookup interface](../../../../src/pimd/core/math/element.h) returns masses in amu. Its average column includes nominal masses for some elements. Position in a period counts the full row including the f block. Atomic numbers start at one.

A bare symbol selects the historical non-averaged column. A positive decimal mass number followed by the symbol selects an independent isotope entry. For example, `H` selects 1.00782503207 amu and `1H` selects 1.00782503223 amu. These data preserve the original precision and may differ from newer tabulations. Do not infer a default by rounding a mass number. The input reader divides each selected mass by 0.00054857996886022891 amu per electron mass and repeats it for each Cartesian component.

The [model reader](../../../../src/pimd/model/registry.cpp) checks a fixed molecule's element order for both explicit and built-in systems. Isotope substitution changes masses while preserving the underlying element labels, potential and reference geometry. The [file definition](md-files.md) stores the resolved system. Only the original input snapshot retains the spelling of the isotope and unit labels.

## Checks

The [math test](../../../../tests/pimd/math.cpp) checks existing scales exactly. Independent decimal calculations use $a_0=\hbar^2/(m_e k_e e^2)$ and $E_\mathrm{h}=k_e e^2/a_0$ with electron mass $m_e$, Coulomb constant $k_e$ and elementary charge $e$. One hartree gives 627.5094742071363 kcal/mol or 219474.63146818128 inverse centimetres. The test allows a relative error of 2e-14 for rounded binary64 conversions.

The [element test](../../../../tests/pimd/element.cpp) checks ordering, uniqueness, positivity, round trips and selected source values. [Input checks](../../../../tests/pimd/control.cpp) cover dimension and unit errors. The [MD tests](../../../../tests/pimd/md.py) compare trajectories for isotope labels and explicit masses, check equivalent time units on resume and verify kinetic energy after importing momentum with changed masses.
