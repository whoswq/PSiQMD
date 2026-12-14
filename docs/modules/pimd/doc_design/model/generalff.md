# GeneralFF molecular force field

[GeneralFF](../../../../../src/pimd/model/generalff/GeneralFFModel.cpp) evaluates one Cartesian configuration on each active rank. Periodic GeneralFF advertises `CellVariation::Triclinic` and supplies the energy, positive gradient and full affine virial to the [MD solver](../solvers/md.md). The [periodic examples](../../doc_guide/md.md#run-a-periodic-system) cover fixed and variable cells. The vacuum model only supports a fixed, isolated system.

The implementation and the five-site chain inputs come from the OpenQMD development tree (opendf revision `b82a6df5`). All required sources and test data reside in this repository. The [factory](../../../../../src/pimd/model/ModelFactory.cpp) creates a local model with its own topology, neighbor list and reciprocal workspace.

## Input files

Set `model.type` and `system.reader` to `generalff`. Choose one file pair. Each MPI rank opens the files relative to its working directory. The JSON snapshot stores their paths.

| `model.input_format` | Required model fields | Supported input |
| --- | --- | --- |
| `amber` (default) | `input_prmtop`, `input_inpcrd` | [AMBER reader](../../../../../src/pimd/model/generalff/readers/amber_reader.cpp) for flagged topology and text coordinates in Å. A periodic topology requires lengths $a,b,c$ and opposite angles $\alpha,\beta,\gamma$ in degrees. The first vector lies along $+x$, the second in the $xy$ plane and the third has positive $z$. |
| `gromacs` | `input_top`, `input_gro` | [GROMACS reader](../../../../../src/pimd/model/generalff/readers/gromacs_reader.cpp) for explicit parameters, fixed-width GRO coordinates in nm and a three- or nine-entry box. The order is `a_x b_y c_z` followed, for a full cell, by `a_y a_z b_x b_z c_x c_y`. |

The readers convert parameters, masses and coordinates to [atomic units](../units.md). Atom names and bonds retain topology order. Each mass is repeated for xyz. Use `"position": "reference"` for the file coordinates. Select momenta through `initialization` even if the coordinate file includes velocities. See the [MD guide](../../doc_guide/md.md#choose-the-molecule-and-ensemble) for explicit positions, thermal momenta and restart.

The [topology](../../../../../src/pimd/model/generalff/topology.h) contains harmonic bonds and angles, optional Urey–Bradley terms, periodic proper and improper torsions, exclusions, scaled 1–4 pairs, LJ coefficients and fixed charges. GROMACS supports combination rules 2 and 3, bond function 1, angle functions 1 and 5, periodic dihedrals 1, 4 and 9, and generated LJ parameters for listed function-1 pairs. Flatten macros and conditionals before reading. Constraints, SETTLE, virtual sites and polarizable models are outside this contract.

At [restart](../md-files.md#recovery) GeneralFF evaluates the imported positions and cell with the current model files and settings. Keep the atom order consistent with the imported arrays.

## Periodic settings

The coordinate file selects periodicity unless `vacuum` is set. False requires a cell. True selects the isolated all-pairs branch, which is outside the periodic validation below. The model supplies a reference cell at initialization. A fresh fixed-cell run accepts an explicit `initialization.cell` only if it matches this reference. NPT can start from a different valid cell compatible with its barostat. The [file contract](../md-files.md#recovery) describes how to freeze the actual cell of an imported trajectory.

Store $\mathbf h=[\mathbf a,\mathbf b,\mathbf c]$ in row-major bohr with lattice vectors in columns. [Cell validation](../../../../../src/pimd/model/support/PeriodicCell.cpp) requires a finite positive $V=\det\mathbf h$ and a shortest nonzero lattice vector strictly longer than twice the real-space cutoff $r_c$.

$$ \min_{\mathbf n\in\mathbb Z^3\setminus\{\mathbf 0\}}\|\mathbf h\mathbf n\| > 2r_c $$

This condition ensures a unique image inside the cutoff even if a combination of several columns is shorter than each input column. The skin can extend beyond that bound. The solver calls `validate_cell` on changes, including after the last force evaluation. This check leaves model caches unchanged and adds no force request. Each evaluation also validates its own input.

| Model key | Default | Meaning |
| --- | --- | --- |
| `r_cutoff` | `"10 angstrom"` | Absolute real-space cutoff. Bare lengths are in bohr. |
| `neighbor_skin` | `"2 angstrom"` | Extra [Verlet list](../../../../../src/pimd/model/support/neighbor_list.h) radius. Numeric zero disables the buffer. |
| `dispersion_correction` | true | Add the homogeneous LJ tail energy and its volume derivative. |
| `electrostatics_backend` | `ewald` | [Direct Ewald](../../../../../src/pimd/model/electrostatics/ewald.cpp) or [compressed PME](../../../../../src/pimd/model/electrostatics/pme.cpp) with `pme`. |
| `ewald_alpha` | 0 | A positive number is in inverse Å. Zero selects $3.12341/r_c$. The HDF5 definition records `ewald_alpha_per_bohr`. |
| `ewald_kmax` | 8 | Maximum absolute integer mode index along each axis. Zero omits nonzero reciprocal modes. Direct Ewald rejects ranges that exceed the addressable mode count at setup. |
| `helpme_spline_order` | 5 | PME interpolation order, at least 3 for forces. |
| `helpme_grid_a`, `helpme_grid_b`, `helpme_grid_c` | 0 | Zero chooses a mesh from the reference lattice vector length, order and range. A positive size is raised to at least the order and $2k_{max}+2$ to keep all axes in compressed mode. Mesh dimensions stay fixed across cell probes. |
| `helpme_threads` | 1 | OpenMP workers per PME instance. Zero uses the OpenMP maximum. Multi-threaded execution requires a fixed team of the requested size. |

Direct Ewald requires no mesh library. For PME follow the [build guide](../../doc_guide/startup.md#build-and-install). The optional build uses system FFTW and OpenMP. The [preparation script](../../../../../thirdpart/helpme/prepare_helpme.py) patches a build-tree copy of the [bundled header](../../../../../thirdpart/helpme/helpme_standalone.h) at helPME revision `00d1e3d3fe54e2b1b2e0df753f3393ed9ac7a19e`. It keeps wrapped fractional coordinates in $[0,1)$ when rounding lands on the upper grid boundary. It also fixes FFT plan ownership, cache invalidation and the [compressed convolution](../../../../../thirdpart/helpme/helpme_compressed_efv.inc) for energy, forces and virial. A PME request in a build without this backend fails during setup.

## Periodic geometry

Positive diagonal cells use the existing orthorhombic grid and minimum-image kernel. Its long rows retain SIMD directives. Actual vectorization depends on the compiler and floating-point options. For other orientations and shapes, [PeriodicCell](../../../../../src/pimd/model/support/PeriodicCell.h) uses the lattice reduction and sphere search of opendf `b82a6df5`. Integer column operations give a shorter basis $\mathbf B=\mathbf h\mathbf U$ for the same lattice. The QR factors of $\mathbf B$ bound the remaining indices in each branch of the nearest-image search. A nearest-plane estimate bounds the initial search radius. The final Cartesian residuals use the input basis. Numerically tied images use the lexicographically smallest original shift. The shortest-vector query centers the sphere on zero and excludes the zero shift. The implementation rejects cells and coordinates whose precision cannot resolve the reduced fractional grid.

The [triclinic neighbor list](../../../../../src/pimd/model/support/neighbor_list.cpp) sorts sites into occupied reduced fractional bins. The search radius is the cutoff plus the skin. A separation inside this radius projects onto each fractional axis by at most the radius times the corresponding inverse row norm. Each bin width covers this bound with a rounding margin. The list visits adjacent periodic bins once per unordered pair of bins and tests candidate pairs by minimum image. A changed cell invalidates the list and its exclusion masks. With a fixed cell, reuse requires small enough displacements to stay within the skin. Every force call checks current distances against $r_c$.

When a call requests a virial, the model also rebuilds after any change from the positions used to order the list. This keeps the order of nonbonded sums independent of earlier trajectories on the same rank. A trajectory that imports a frozen cell discards any previously cached neighbor ordering before its initial force evaluation. The regression compares energies, gradients and virials for exact equality after an intervening displacement within the skin, for both a cube and a sheared cell.

When a new fixed-cell trajectory freezes a saved cell, `reset_evaluation_cache()` invalidates the initial neighbor list once. The first evaluation therefore uses that trajectory's positions even if a previous trajectory ended nearby with the same cell. Subsequent fixed-cell steps retain the usual skin criterion.

## Energy and derivatives

For a neutral periodic system the real-space kernel applies the minimum image and a strict cutoff to ordinary 12–6 LJ and screened Coulomb pairs. The [bonded kernels](../../../../../src/pimd/model/generalff/bonded_kernels.h) use minimum-image displacements. When $1-\cos^2\phi<10^{-12}$, the torsion kernel uses the signed orientation and the two plane normals to recover $\phi$ with `atan2`. This avoids the loss of precision in `acos` for nearly coplanar atoms translated across cell boundaries. The reciprocal sum omits the zero mode and includes the self correction. No surface or neutralizing background term is added. The exclusion correction cancels the reciprocal pair contribution independently of the cutoff. Scaled 1–4 interactions then enter once with unscreened Coulomb and their own LJ coefficients. Check cutoff, reciprocal range and mesh convergence for the system of interest.

The reciprocal modes are $\mathbf k=2\pi\mathbf h^{-\mathrm T}\mathbf n$ in the original basis. The cutoff, screening, integer index range and PME mesh stay fixed during propagation. Direct Ewald recomputes the mode weights when the cell changes. For helPME, factor the original cell as $\mathbf h=\mathbf Q\mathbf R$ with positive diagonal in $\mathbf R$. The library takes the lengths and three angles in its x-aligned convention. Rotate coordinates by $\mathbf Q^{\mathrm T}$, then rotate forces by $\mathbf Q$ and the force virial by $\mathbf Q\mathbf W'\mathbf Q^{\mathrm T}$ back to the laboratory frame. The wrapper rejects a lattice whose reconstructed volume differs by more than $10^{-10}$ in relative terms. Strongly sheared cells can also require larger reciprocal ranges and finer grids to maintain accuracy.

In compressed PME each worker sums a contiguous range of mode indices. The workers combine their energy and virial subtotals in range order so timing differences do not change the pressure on replay. Changing the thread count can change the grouping of terms and the last bits of the result.

For $N$ sites the model overwrites the energy in hartree and any requested positive gradient in hartree/bohr, ordered as $N$ xyz triples. Physical force is the negative gradient. The optional row-major $3\times3$ virial in hartree is the affine derivative $\mathbf D=-\mathbf W$, where $\mathbf W$ is the force virial including reciprocal and volume contributions. To differentiate with respect to strain $\epsilon_{ij}$, add $\epsilon_{ij}$ times component $j$ to component $i$ of each position and each lattice vector. At fixed cutoff the LJ tail varies as $1/V$, so each diagonal of $\mathbf D$ receives $-U_{\mathrm{tail}}$. The [pressure calculation](../../doc_develop/theory/classical-npt.md) uses this derivative once. A virial-only call uses private gradient storage. Hessians and explicit cell derivatives at fixed Cartesian positions are unsupported.

The reference cell stays unchanged. If validation or evaluation fails, the trajectory cannot publish the failed step as a sample or checkpoint.

## Verification

Build `pimd_tests` as in the [test guide](../runtime.md#failure-handling-and-checks). Run `ctest --test-dir build -R '^pimd_generalff' --output-on-failure` with each PME build setting.

The [data directory](../../../../../tests/pimd/generalff/data/) contains the ParmEd inputs for eight five-site chains in a 20 Å cube. The OpenMM Reference platform generated the archived single point and trajectory from the AMBER files with an 8 Å Ewald cutoff and error tolerance of $10^{-8}$. The trajectory starts at rest and uses a velocity Verlet CustomIntegrator with a 0.25 fs step, no constraints, no center-of-mass removal and no dispersion correction. The tests read these results without requiring ParmEd or OpenMM. To reproduce the trajectory with OpenMM 8.1.1, run the [offline generator](../../../../../tests/pimd/generalff/openmm_reference.py) from the repository root with a new output path, for example `python3 tests/pimd/generalff/openmm_reference.py check.npz`. The separate `frozen.json` file records the source implementation's response to a deterministic perturbation and checks continuity across the port. The test converts the archived cutoff, perturbation, coordinates and cell to [CODATA 2022](../units.md#codata-2022) at fixed physical length. It converts the energy and affine virial by the ratio of old to new hartrees in kJ/mol and the gradient by the energy ratio divided by the length ratio.

| Check | Acceptance |
| --- | --- |
| [Model regression](../../../../../tests/pimd/generalff/periodic.cpp) | The perturbed GeneralFF case from the source migration baseline matches energy within $10^{-12}$ hartree and each saved component within $10^{-12}(1+\lvert x\rvert)$ in atomic units. AMBER and GROMACS energy and gradients agree within $10^{-5}$ at identical positions. |
| OpenMM single point | At reciprocal range 14, energy with and without the LJ tail and all 120 physical force components agree within $10^{-6}$ in atomic units. |
| [Lattice enumeration](../../../../../tests/pimd/generalff/triclinic.cpp) | For three sheared and rotated cells, compare 256 displacements per cell with the full integer cube $[-8,8]^3$ to $10^{-12}$ bohr. Also check a shear whose shortest vector is $\mathbf b-18\mathbf a$, short lattice combinations and unique neighbor pairs through shear, skin exhaustion and a return to the diagonal grid. |
| [Independent triclinic sums](../../../../../tests/pimd/generalff/triclinic_reference.py) | Six ions with a full signed Ewald sum and six LJ sites with the tail. Compare energy to $10^{-6}$ kJ/mol, forces to $2\times10^{-5}$ kJ/mol/nm and all nine affine entries to $10^{-5}$ kJ/mol by differencing the independent energies. |
| Threaded PME | Sixteen calls with the same tilted six-ion cell and four workers must give identical energy, force and virial. The one-worker result must agree to $10^{-9}$ in kJ/mol or kJ/mol/nm. |
| Central differences | Steps of $10^{-5}$ and $5\times10^{-6}$ bohr check all gradient components to $10^{-7}$ hartree/bohr. The same dimensionless strains check diagonal components for the cube and all nine components for a rotated triclinic chain system with both backends to $10^{-5}$ hartree. Independent translations by lattice vectors and a common rotation must preserve the transformed outputs to $10^{-11}$ in atomic units. |
| PME and direct Ewald | At range 12 and mesh $36^3$, compare energy, gradient and all nine virial entries within $2\times10^{-4}$ in atomic units while changing one box edge and restoring it. In the rotated cell at range 10, the maximum error must stay below this limit and decrease at each of the three mesh refinements below. |
| [Periodic MD](../../../../../tests/pimd/generalff/periodic.py) | Compare all 101 frames of 100 NVE steps with OpenMM velocity Verlet. Direct Ewald limits are $10^{-8}$ nm for position, $2\times10^{-7}$ kJ/mol for potential energy and $10^{-7}$ kJ/mol for total energy. A 512-site LJ case checks segmented neighbor rows against direct summation across all faces of a 2 × 2.5 × 3 nm box. |
| NVT restart | Compare 100 steps with two 50-step segments at absolute and relative tolerances of $10^{-11}$ for saved fields and exact equality for the final random engine state. The four-rank test changes from hybrid to calculation parallelism for three trajectories. |

With `ewald_kmax=14`, the chain example selects a $35^3$ automatic PME mesh at order 5. Its maximum energy difference reaches 0.00777 kJ/mol. The automatic mesh test checks completion and finite values. For the same reciprocal range, the $48^3$ order-7 test requires both energy errors below $10^{-4}$ kJ/mol. The $64^3$ order-8 test requires potential and total energy errors below $10^{-5}$ and $10^{-6}$ kJ/mol respectively. Both require position errors below $10^{-8}$ nm. The [direct Ewald comparison](generalff-openmm.md) separates reciprocal truncation from other sources of error.

In the rotated triclinic case, the three meshes are $36\times40\times44$, $48\times52\times56$ and $64\times68\times72$ at orders 5, 7 and 8. In the GCC release build with one helPME thread, the largest absolute discrepancies across energy, gradient and affine components were $1.56\times10^{-6}$, $6.16\times10^{-9}$ and $1.26\times10^{-10}$ in the respective atomic units. These compare fixed-mode calculations on the test cells. The NVT check establishes replay consistency. For the statistical tests of the barostat see the [NPT derivation](../../doc_develop/theory/classical-npt.md).
