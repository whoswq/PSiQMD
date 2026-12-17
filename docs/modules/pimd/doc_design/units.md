# Physical units and isotope masses

The [JSON reader](../../../../src/pimd/core/io/input.cpp) converts inputs once during setup. MD and PIMD setup use the same conversions. The [MD guide](../doc_guide/md.md#units-and-isotopes) lists the accepted JSON forms. Time steps, thermal energies, masses and frictions must be positive and finite. Positions and external pressure may have either sign or be zero. Unknown units, malformed numbers, extra tokens and nonfinite results fail before propagation.

## Unit conversions

Construct a [Unit](../../../../src/pimd/core/math/physics.h) with a quantity and a case-sensitive symbol. Reuse it across array entries. For example, `units::to_atomic(x, {units::Quantity::length, "Å"})` returns a length in bohr. Use `from_atomic` for the reverse direction. The [conversion table](../../../../src/pimd/core/math/physics.cpp) also covers area, volume, frequency, angular frequency, energy, velocity, force, pressure and mass density for C++ callers. Each symbol represents a complete unit. A JSON field accepts only the units in its guide.

Friction is an inverse time. Frequency counts cycles and angular frequency counts radians in the supplied interval. Each converts to its own count per atomic time. The library does not infer a conversion between them. Spectroscopic `cm^-1` denotes energy through $E=hc\tilde{\nu}$ with Planck's constant $h$, the speed of light $c$ and wavenumber $\tilde{\nu}$. A temperature in kelvin gives $k_\mathrm{B}T$ in hartree. Energy units specify this thermal energy directly. A molar energy is divided by the Avogadro constant once to obtain energy per particle. One thermochemical kcal is 4184 J.

The [pair models](model/builtins.md#pair-models) accept mass density in electron masses per bohr³, kg/m³ or g/cm³. The LJ well depth accepts the [energy units](../doc_guide/md.md#units-and-isotopes) of the JSON reader. Water XYZ and parameter files have [fixed file units](../doc_guide/builtins.md#supply-water-data).

The [NPT input](../doc_guide/md.md#run-at-constant-pressure) accepts external pressure as a bare number in $E_\mathrm{h}/a_0^3$ or a value with `au`, `Pa`, `bar`, `atm` or `GPa`. One bar is $10^5$ Pa and one atmosphere is 101325 Pa. The scalar strain inertia $W$ is a bare number in $m_e a_0^2$. Both baths take the same thermal energy. The [input tests](../../../../tests/pimd/md/npt_restart.cpp) check pressure conversion against the SI length and energy scales directly.

## CODATA 2022

PIMD uses the [2022 CODATA adjustment published by NIST](https://physics.nist.gov/cuu/Constants/Table/allascii.txt). The [local copy of the complete table](../../../../src/pimd/core/math/codata/allascii-2022.txt) preserves the original values, standard uncertainties and units. The [C++ constants](../../../../src/pimd/core/math/constants.h) are compiled into PIMD. Neither building nor running a calculation requires network access.

| Quantity | Value used by PIMD | Source |
| --- | ---: | --- |
| Bohr radius $a_0$ | 5.29177210544e−11 m | Atomic unit of length |
| Hartree $E_\mathrm{h}$ | 4.3597447222060e−18 J | Atomic unit of energy |
| Atomic time $t_0$ | 2.4188843265864e−17 s | Atomic unit of time |
| Electron mass $m_e$ | 9.1093837139e−31 kg | Electron mass |
| Electron mass in u | 0.0005485799090441 u | Electron mass in u |
| Atomic mass constant $m_u$ | 1.66053906892e−27 kg | Atomic mass constant |

Use the published electron mass in u directly. It has a smaller relative uncertainty than the individual masses in kg. The symbol `amu` means u throughout the input reader and both GeneralFF topology readers. The molar mass constant $N_\mathrm{A}m_u$ is 1.00000000105(31) g/mol. This distinction affects the [OpenMM trajectory comparison](model/generalff-openmm.md#trajectories).

One fs corresponds to about 41.34137333517015 atomic time units. PIMD derives the remaining scales from these tabulated values and the SI definitions of $h$, $c$, $e$, $k_\mathrm{B}$ and $N_\mathrm{A}$. For example, one hartree corresponds to $E_\mathrm{h}/k_\mathrm{B}$ in kelvin. Independently rounded NIST entries can differ in the last digits. The constants internal to fitted Fortran potentials retain their fit conventions. This change applies only to PIMD.

## Mass selection

The [element table](../../../../src/pimd/core/math/element.cpp) retains all 118 elements and 354 explicit neutral isotope masses from opendf `d26e2b6e` `utils/elements.h`. The [lookup interface](../../../../src/pimd/core/math/element.h) returns masses in amu. Its average column includes nominal masses for some elements. Position in a period counts the full row including the f block. Atomic numbers start at one.

A bare symbol selects the historical non-averaged column. A positive decimal mass number followed by the symbol selects an independent isotope entry. For example, `H` selects 1.00782503207 amu and `1H` selects 1.00782503223 amu. These data preserve the original precision and may differ from newer tabulations. Do not infer a default by rounding a mass number. The input reader divides each selected mass by 0.0005485799090441 amu per electron mass and repeats it for each Cartesian component.

The [model factory](../../../../src/pimd/model/ModelFactory.cpp) supplies the selected model's default system to the [system reader](../../../../src/pimd/core/io/input.cpp). An unmodified reader keeps its original masses, including average masses where applicable. Both `system.isotopes` and `system.isotope_file` use the same resolution and validation in MD and PIMD. Explicit systems can also use Cartesian `physical_mass`. The three sources are mutually exclusive. The [input examples](../doc_guide/md.md#units-and-isotopes) show label order and file syntax.

For a fixed system the reader checks the dimension, atom count and element at each position. [GeneralFF](model/generalff.md) and [PyOpenMM](model/python.md#openmm) supply topology atomic numbers in `System::atomic_numbers`. When this array is present, a missing atomic number (zero) prevents isotope selection. This preserves original names such as `C0` and avoids interpreting a topology name as a chemical symbol. Other molecular readers supply element symbols in `atom_types`. The model checks the resulting system, including its required bonds and any restrictions on mass changes. In particular, analytic and pair models retain their configured masses and Python callbacks retain the masses returned by `ForceField_init`.

Isotope selection changes the kinetic masses and leaves the potential and reference geometry unchanged. Each rank reads the same label file once at setup. The input snapshot retains the path. Keep the label file alongside the inputs for reuse. The [MD](md-files.md) and [PIMD](solvers/pathintegral.md#files-and-import) file definitions store resolved masses, atom labels, dimension and bonds. Neither the isotope file path nor the auxiliary atomic numbers enter the system definition.

## Checks

The [math test](../../../../tests/pimd/core/math.cpp) checks the SI and adjusted constants and compares conversions against independent decimal calculations with a relative tolerance of 2e−14. For example, multiplying the tabulated hartree in joules by $N_\mathrm{A}/4184$ gives 627.50947406289746 kcal/mol. Dividing by $100hc$ gives 219474.6313631411 inverse centimetres with $c$ in m/s.

The [element test](../../../../tests/pimd/core/element.cpp) checks ordering, uniqueness, positivity, round trips and selected source values. [Input checks](../../../../tests/pimd/core/control.cpp) cover dimension and unit errors. The [MD tests](../../../../tests/pimd/md/md.py) require exact agreement of trajectories and checkpoints for file labels, inline labels and explicit masses. They also check invalid files and kinetic energy after importing momentum with changed masses. The [water tests](../../../../tests/pimd/fluids/dynamics.py) check the initial potential and the Cartesian masses for SPC/Fw and q-TIP4P/F. The [PIMD tests](../../../../tests/pimd/pathintegral/dynamics.py) compare serial inline input with file input under each MPI layout.
