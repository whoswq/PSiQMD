# Run a built-in potential

[Build psipimd](startup.md#build-and-install) and start from the repository root. Each example uses a single classical bead and a known random seed. Give every run a fresh output directory.

```sh
inputs=docs/modules/pimd/doc_guide/examples/fluids
./build/psipimd -p "$inputs/liquidne.json" -d neon
./build/psipimd -p "$inputs/qtip4pf.json" -d water-tip
```

Each run should finish with `Classical MD completed.` and write 11 samples including step zero to `trajectory_000000.h5`. Check that the cell volumes stay positive and the energies and pressures stay finite. For the supplied reference geometries, the initial potential energies should be about −0.10993936 hartree for Ne and 0.0004628261 hartree for q-TIP4P/F. The final checkpoint covers step 10. The water examples use just two molecules in a 24 Å box. These runs check the interface. They are too short and the water system is too dilute to measure bulk properties.

## Choose the system

Use the same string for `model.type` and `system.reader`. Use `initialization.position="reference"` for the model lattice, molecular geometry or input XYZ. To start elsewhere, supply all coordinates in the same order.

| opendf model | Structured model and runnable example | Input and defaults |
| --- | --- | --- |
| `LennardJones` | [lj](examples/fluids/lj.json) | Supply `natom`, `mass` and either `density` or `cell`. Defaults are `epsilon=1`, `sigma=1`, `soft_cutoff=2.75`, `r_cutoff=3`, `hard_cutoff=false` and `tail_correction=true`. |
| `SG_potential` | [sg](examples/fluids/sg.json) | One para-hydrogen molecule per site. Supply `natom` and either `density` or `cell`. Mass defaults to twice the H mass. The cutoff is 16 bohr. Set `tail_correction=false` to omit the dispersion tail. |
| `LiquidNe` | [liquidne](examples/fluids/liquidne.json) | Fixed 216 Ne atoms with the original cubic reference lattice. No mass, density or LJ parameters required. |
| `water_spcfw` | [SPC/Fw](examples/fluids/spcfw.json) or [q-SPC/Fw](examples/fluids/qspcfw.json) | Use the built-in SPC/Fw defaults or set `input_parm` to the [q-SPC/Fw parameters](examples/fluids/qspcfw.parm). |
| `water_qtip4pf` | [q-TIP4P/F](examples/fluids/qtip4pf.json) | Uses the [q-TIP4P/F parameters](examples/fluids/qtip4pf.parm). Supply three real atoms per molecule. The model constructs the M site. |
| `md1d` | [md1d](examples/fluids/md1d.json) | `ffflag` selects `#ho` (default), `#quartic`, `#doublewell` or `#asymmetric_anharmonic`. |
| `oho` | [oho](examples/fluids/oho.json) | Move `model_parm.type` to `model.variant`. Choose `#fixed_oo_1d` (default), `#mobile_oo_2d` or `#three_site_collinear_3dof`. |
| `NPTsmallmol`, `#1dcos` | [cosine](examples/fluids/cosine.json) | `mass`, `omega` and `box_length` default to one. Use a bare atomic value for angular frequency. The 1D cell stays fixed. |
| `smallmol`, `generalff` | [Isolated molecules](md.md#choose-the-molecule-and-ensemble), [GeneralFF](md.md#run-a-periodic-system) | Continue to use `model.species` or the topology reader. |

For H₂O₂ use `model.type="smallmol"` and `model.species="#h2o2"` for the [full molecular surface](../doc_design/model/smallmol.md). Reference potentials are unsupported. The `"reference"` initialization option selects starting coordinates only.

The two-cell `LennardJonesGEMD` potential is available through the [GEMD C++ API](../../../../src/pimd/model/pair/LennardJonesGemd.h). It needs two cells and a transfer coordinate per site. The [two-cell example in the test](../../../../tests/pimd/fluids/gemd.cpp) shows how to evaluate it.

The periodic 3D fluids run with [NPT](md.md#run-at-constant-pressure), NVT or NVE. For fixed volume remove `barostat`, remove `pressure` and `volume` from `estimators`, and choose BAOAB or velocity Verlet as in the [ensemble guide](md.md#choose-the-molecule-and-ensemble). Remove the thermostat interval for BAOAB. For velocity Verlet remove the thermostat and supply an initialization temperature or zero momentum. The analytic and isolated models support NVE and NVT. The [model contract](../doc_design/model/builtins.md) also describes the two-cell GEMD library interface.

## Convert an opendf input

The [legacy startup check](startup.md#check-an-opendf-input) leaves old JSON unchanged. To run dynamics, start with a structured example above and transfer the following fields. Unknown fields fail validation.

| Old field | Structured input |
| --- | --- |
| `model`, `model_parm` | Select `model.type` from the table and move the relevant parameters under `model`. |
| `rdim`, `Ndim` | For LJ and SG set `model.natom=rdim/3`. Water takes its count from XYZ. Ne expects 648 Cartesian entries. Omit `Ndim`. |
| `dens`, `boxL` | Use `model.density` for mass per volume, or `model.cell` for nine row-major entries with lattice vectors in columns. For the old default LJ density specify 0.5. Only one may be set. |
| `mass`, `sigma`, `epsilon`, `soft_cutoff`, `r_cutoff`, `hard_cutoff`, `tail_correction` | Keep the supported keys in `model`. For hard LJ use `hard_cutoff_include_repulsive_tail=false` to retain only the attractive tail. The default includes both terms. |
| Neighbor options | LJ, SG and Ne accept `model.neighbor_skin` in length units. Ne defaults to 0.4 bohr and SG to 1 bohr. Zero rebuilds on movement. Omit legacy adaptive and scheduled rebuild controls. Water reads `skin` from its parameter file. |
| `input_xyz`, `input_parm`, `electrostatics_backend` | Keep these keys under `model`. Paths are relative to the working directory. All ranks must have access, including on restart. |
| `solver`, `solver_parm.nbead`, `NPTintegrator`, `dt` | Use `solver.method="md"`, `nbead=1`, `representation="cartesian"`, `action="classical"`, `integrator` and `dt`. For multiple beads, preserve the path settings with [solver.method=pimd](pimd.md). |
| `thermostat_parm.temp`, `gammal`, `nthstp` | Use `thermostat.temperature`, `gamma` and the NPT `interval` with `type="langevin"`. |
| `barostat_parm.baro_mass`, `pressure`, nested bath | Use `barostat.mass`, `pressure` and `thermostat`. Choose `isotropic` or `flexible` with `Diag` or `Upper`. |
| `ntraj`, `tend`, `sstep` | Set `control.ntraj`, integer `control.nstep` for the desired duration and `control.sample_interval`. Set frame and checkpoint intervals in `output`. |

Bare numbers use atomic units. See [JSON units](md.md#units-and-isotopes) for strings and arrays. For LJ and SG a cubic density input gives side length $(Nm/\rho)^{1/3}$. Keep the shortest nonzero lattice vector strictly longer than twice the physical cutoff throughout each run. This also applies to Ne and to water in skew cells. Orthorhombic water boxes may equal twice the cutoff. Leave room for contraction during NPT runs.

## Supply water data

Use one frame in the [XYZ format](examples/fluids/water.xyz). The first line gives the atom count. The comment contains `BOX=` followed by nine row-major entries. List O, H, H consecutively for each molecule. The lengths in this file are in Å. The reader supplies the O–H bonds and average atomic masses. To change isotopes supply [inline labels or a label file](md.md#units-and-isotopes) with one entry per real atom. For q-TIP4P/F omit the virtual site. To use custom numeric masses from an older input, expand each mass over x, y and z in `system.physical_mass`. An explicit system must preserve the molecular order and bonds.

The optional parameter file contains a key and a number per line. Keys are case insensitive. Use `#` or `!` for comments. Omitted entries keep their model defaults. Lengths are in Å, energies in kcal/mol, charges in elementary charges, and reference angles in degrees unless the key ends in `_rad`. The bend stiffness is per radian squared. Charges must sum to zero per molecule. Use `water_spcfw` with the q parameters explicitly. The old `water` and `#qspcfw` names are unsupported.

IntelLLVM Release and RelWithDebInfo builds use vector math for the pair, water electrostatics, direct Ewald and PME files. Set `-DPSIPIMD_VECTOR_MATH=OFF` at configure time to keep the precise compiler mode throughout. The vector path keeps finite-value checks enabled. Both modes use the compiler's default math library order when linking HDF5. Changing math libraries or reduction order can affect the last bits of a trajectory.

For large direct water Ewald sums, set `OMP_NUM_THREADS` to the cores available per rank when OpenMP is enabled. Without an explicit thread budget these loops run serially. The PME thread count remains separate.

The default `ewald` backend works in both builds. To use `pme` build with `PSIPIMD_ENABLE_HELPME=ON`. The mesh accepts `helpme_grid_a`, `helpme_grid_b`, `helpme_grid_c`, `helpme_spline_order` (default 5) and `helpme_threads` (default 1). Check convergence against direct Ewald for your system. Inspect the resolved settings in the HDF5 definition. Pressure already includes any [cutoff correction](../doc_design/model/builtins.md#pressure-at-a-hard-cutoff).
