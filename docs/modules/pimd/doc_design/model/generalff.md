# GeneralFF molecular force field

[GeneralFF](../../../../../src/pimd/model/generalff/GeneralFFModel.cpp) evaluates one Cartesian configuration on each active rank. The [periodic examples](../../doc_guide/md.md#run-a-periodic-system) run velocity Verlet in NVE and Langevin BAOAB in NVT. Both use a fixed orthorhombic cell. The model can evaluate a changed cell and return a virial for pressure control. The [MD solver](../solvers/md.md) has no barostat or NPT trajectory mode.

The implementation and the five-site chain inputs come from the OpenQMD development tree (opendf revision `b82a6df5`). All required sources and test data reside in this repository. The [factory](../../../../../src/pimd/model/ModelFactory.cpp) creates a local model with its own topology, neighbor list and reciprocal workspace.

## Input files

Set `model.type` and `system.reader` to `generalff`. Choose one file pair. Each MPI rank opens the files relative to its working directory. Keep the files unchanged for reproducible restarts. The JSON snapshot stores their paths.

| `model.input_format` | Required model fields | Supported input |
| --- | --- | --- |
| `amber` (default) | `input_prmtop`, `input_inpcrd` | [AMBER reader](../../../../../src/pimd/model/generalff/readers/amber_reader.cpp) for flagged topology and text coordinates in Å. A periodic topology requires six box values including three 90° angles. |
| `gromacs` | `input_top`, `input_gro` | [GROMACS reader](../../../../../src/pimd/model/generalff/readers/gromacs_reader.cpp) for explicit parameters, fixed-width GRO coordinates in nm and a three- or nine-entry box. All tilt entries must vanish. |

The readers convert parameters, masses and coordinates to [atomic units](../units.md). Atom names and bonds retain topology order. Each mass is repeated for xyz. Use `"position": "reference"` for the file coordinates. Select momenta through `initialization` even if the coordinate file includes velocities. See the [MD guide](../../doc_guide/md.md#choose-the-molecule-and-ensemble) for explicit positions, thermal momenta and restart.

The [topology](../../../../../src/pimd/model/generalff/topology.h) contains harmonic bonds and angles, optional Urey–Bradley terms, periodic proper and improper torsions, exclusions, scaled 1–4 pairs, LJ coefficients and fixed charges. GROMACS supports combination rules 2 and 3, bond function 1, angle functions 1 and 5, periodic dihedrals 1, 4 and 9, and generated LJ parameters for listed function-1 pairs. Flatten macros and conditionals before reading. Constraints, SETTLE, virtual sites and polarizable models are outside this contract.

## Periodic settings

Use a positive diagonal cell with each edge strictly greater than twice the real-space cutoff. With `vacuum` omitted the coordinate file selects periodicity. Set `vacuum` to false to require a cell. True selects the isolated all-pairs branch, which is outside the periodic validation below. An optional `initialization.cell` must match the reference matrix in row-major bohr. The [file contract](../md-files.md#recovery) defines the same check on import.

| Model key | Default | Meaning |
| --- | --- | --- |
| `r_cutoff` | `"10 angstrom"` | Absolute real-space cutoff. Bare lengths are in bohr. |
| `neighbor_skin` | `"2 angstrom"` | Extra [Verlet list](../../../../../src/pimd/model/support/neighbor_list.h) radius. Numeric zero disables the buffer. |
| `dispersion_correction` | true | Add the homogeneous LJ tail energy and its volume derivative. |
| `electrostatics_backend` | `ewald` | [Direct Ewald](../../../../../src/pimd/model/electrostatics/ewald.cpp) or [compressed PME](../../../../../src/pimd/model/electrostatics/pme.cpp) with `pme`. |
| `ewald_alpha` | 0 | A positive number is in inverse Å. Zero selects $3.12341/r_c$. The HDF5 definition records `ewald_alpha_per_bohr`. |
| `ewald_kmax` | 8 | Maximum absolute integer mode index along each axis. Zero omits nonzero reciprocal modes. Direct Ewald rejects ranges that exceed the addressable mode count at setup. |
| `helpme_spline_order` | 5 | PME interpolation order, at least 3 for forces. |
| `helpme_grid_a`, `helpme_grid_b`, `helpme_grid_c` | 0 | Zero chooses a mesh from the reference edge, order and range. A positive size is raised to at least the order and $2k_{max}+2$ to keep all axes in compressed mode. Mesh dimensions stay fixed across cell probes. |
| `helpme_threads` | 1 | OpenMP workers per PME instance. Zero uses the OpenMP maximum. Multi-threaded execution requires a fixed team of the requested size. |

Direct Ewald requires no mesh library. For PME follow the [build guide](../../doc_guide/startup.md#build-and-install). The optional build uses system FFTW and OpenMP. The [preparation script](../../../../../thirdpart/helpme/prepare_helpme.py) patches a build-tree copy of the [bundled header](../../../../../thirdpart/helpme/helpme_standalone.h) at helPME revision `00d1e3d3fe54e2b1b2e0df753f3393ed9ac7a19e`. It keeps wrapped fractional coordinates in $[0,1)$ when rounding lands on the upper grid boundary. It also fixes FFT plan ownership, cache invalidation and the [compressed convolution](../../../../../thirdpart/helpme/helpme_compressed_efv.inc) for energy, forces and virial. A PME request in a build without this backend fails during setup.

## Energy and derivatives

For a neutral periodic system the real-space kernel applies the minimum image and a strict cutoff to ordinary 12–6 LJ and screened Coulomb pairs. The [bonded kernels](../../../../../src/pimd/model/generalff/bonded_kernels.h) use minimum-image displacements. The reciprocal sum omits the zero mode and includes the self correction. No surface or neutralizing background term is added. The exclusion correction cancels the reciprocal pair contribution independently of the cutoff. Scaled 1–4 interactions then enter once with unscreened Coulomb and their own LJ coefficients. Check cutoff, reciprocal range and mesh convergence for the system of interest.

For $N$ sites the model overwrites the energy in hartree and any requested positive gradient in hartree/bohr, ordered as $N$ xyz triples. Physical force is the negative gradient. The optional row-major $3\times3$ virial in hartree is the affine derivative $D=-W$, where $W$ is the force virial including reciprocal and volume contributions. For a diagonal strain, scale the corresponding components of both the positions and the cell by the same factor. At fixed cutoff the LJ tail varies as $1/V$, so each diagonal of $D$ receives $-U_{\rm tail}$. A virial-only call uses private gradient storage. Hessians and explicit cell derivatives at fixed Cartesian positions are unsupported.

A changed cell updates the real-space search and reciprocal lattice on the next evaluation. The reference cell stays unchanged. Tilted cells and edges at or below twice the cutoff fail before pair evaluation. A failed evaluation invalidates the result for propagation.

## Verification

Build `pimd_tests` as in the [test guide](../runtime.md#failure-handling-and-checks). Run `ctest --test-dir build -R '^pimd_generalff' --output-on-failure` with each PME build setting.

The [data directory](../../../../../tests/pimd/generalff/data/) contains the ParmEd inputs for eight five-site chains in a 20 Å cube. The OpenMM Reference platform generated the archived single point and trajectory from the AMBER files with an 8 Å Ewald cutoff and error tolerance of $10^{-8}$. The trajectory starts at rest and uses a velocity Verlet CustomIntegrator with a 0.25 fs step, no constraints, no center-of-mass removal and no dispersion correction. The tests read these results without requiring ParmEd or OpenMM. To reproduce the trajectory with OpenMM 8.1.1, run the [offline generator](../../../../../tests/pimd/generalff/openmm_reference.py) from the repository root with a new output path, for example `python3 tests/pimd/generalff/openmm_reference.py check.npz`. The separate `frozen.json` file records the source implementation's response to a deterministic perturbation and checks continuity across the port. The test converts the archived cutoff, perturbation, coordinates and cell to [CODATA 2022](../units.md#codata-2022) at fixed physical length. It converts the energy and affine virial by the ratio of old to new hartrees in kJ/mol and the gradient by the energy ratio divided by the length ratio.

| Check | Acceptance |
| --- | --- |
| [Model regression](../../../../../tests/pimd/generalff/periodic.cpp) | The perturbed GeneralFF case from the source migration baseline matches energy within $10^{-12}$ hartree and each saved component within $10^{-12}(1+\lvert x\rvert)$ in atomic units. AMBER and GROMACS energy and gradients agree within $10^{-5}$ at identical positions. |
| OpenMM single point | At reciprocal range 14, energy with and without the LJ tail and all 120 physical force components agree within $10^{-6}$ in atomic units. |
| Central differences | Steps of $10^{-5}$ and $5\times10^{-6}$ bohr check all gradient components to $10^{-7}$ hartree/bohr. The same dimensionless strains check the three diagonal virial components to $10^{-5}$ hartree. |
| PME and direct Ewald | At range 12 and mesh $36^3$, compare energy, gradient and all nine virial entries within $2\times10^{-4}$ in atomic units while changing one box edge and restoring it. |
| [Periodic MD](../../../../../tests/pimd/generalff/periodic.py) | Compare all 101 frames of 100 NVE steps with OpenMM velocity Verlet. Direct Ewald limits are $10^{-8}$ nm for position, $2\times10^{-7}$ kJ/mol for potential energy and $10^{-7}$ kJ/mol for total energy. A 512-site LJ case checks segmented neighbor rows against direct summation across all faces of a 2 × 2.5 × 3 nm box. |
| NVT restart | Compare 100 steps with two 50-step segments at absolute and relative tolerances of $10^{-11}$ for saved fields and exact equality for the final random engine state. The four-rank test changes from hybrid to calculation parallelism for three trajectories. |

With `ewald_kmax=14`, the chain example selects a $35^3$ automatic PME mesh at order 5. Its maximum energy difference reaches 0.00777 kJ/mol. The automatic mesh test checks completion and finite values. For the same reciprocal range, the $48^3$ order-7 test requires both energy errors below $10^{-4}$ kJ/mol. The $64^3$ order-8 test requires potential and total energy errors below $10^{-5}$ and $10^{-6}$ kJ/mol respectively. Both require position errors below $10^{-8}$ nm. The [direct Ewald comparison](generalff-openmm.md) separates reciprocal truncation from other sources of error.

The short NVT check establishes replay consistency. It does not measure equilibrium sampling, pressure statistics or NPT stability.
