# Isolated molecular potentials

[smallmol](../../../../../src/pimd/model/molecular_pes/SmallMoleculeModel.cpp) binds one three-dimensional molecule. The [system reader](../../../../../src/pimd/model/molecular_pes/MolecularSpecies.cpp) supplies neutral isotope masses and reference positions. The [isotope and mass rules](../units.md#mass-selection) apply to both explicit systems and the built-in reader. Explicit masses may differ. If atom labels are supplied, they must match the order below.

| Species | Atom order | Cartesian dimension | Backend |
| --- | --- | ---: | --- |
| `#h2o` | H O H | 9 | Water potential and derivatives |
| `#h2o2` | H O O H | 12 | KCH, corrected Hessian conversion |
| `#ch2o` | O C H H | 12 | Fitted polynomial, analytic gradient, differenced Hessian |
| `#ch4` | C H H H H | 15 | SP2001 |
| `#nh3` | N H H H | 12 | Generated polynomial graph with expanded reference |
| `#h5o2` | O O H H H H H | 21 | Protonated water dimer, generated gradient and specialized Hessian |

The model takes Cartesian positions in bohr, atom then xyz. It overwrites the energy in hartree and any requested positive gradient and row-major Cartesian Hessian in hartree per bohr and hartree per bohr squared. The factory selects the Fortran entry point for the species. [Evaluation](../runtime.md#evaluation-service) checks the requested derivatives against the Cartesian layout and model capabilities before propagation. Direct calls with new views check shapes and unsupported outputs on entry.

Each model instance holds one fixed 21 by 21 workspace for the mandatory Fortran Hessian argument. MD requests only the energy and gradient. It allocates no Hessian per trajectory, bead or force call. For explicit second derivatives the adapter transposes the active matrix into the caller’s row-major output. It copies coordinates and supplies private gradient storage for Hessian-only requests.

A cell, strain response, pressure or higher derivatives are unsupported. Coincident atoms and reported internal coordinate failures invalidate the request. Bound MD calls follow the [scheduled state checks](../solvers/md.md#validation-and-storage). Serialize calls within each process because AD stack and error status are shared. The 12- and 21-direction modules are distinct. AD stack allocation failure terminates the process with failure status.

## Equivalence and limits

The [contract test](../../../../../tests/pimd/pes/smallmol.cpp) compares every requested component with [opendf d26e2b6e results](../../../../../tests/pimd/pes/opendf.json) at the [archived coordinates](../../../../../tests/pimd/pes/historical.json). The bound is 1e-12 times one plus the absolute reference. For the H₂O₂ geometry check, the test converts the built-in angstrom geometry back to the archive’s bohr scale before applying the archived displacement. The potential checks use the saved atomic coordinates unchanged. The historical H₂O₂ Hessian is multiplied by 0.5291772109 only for comparison. The test checks that any historical exceedance also occurs in the external baseline. The [derivative sweep](../../../../../tests/pimd/pes/smallmol_derivatives.cpp), [NH₃ expanded calculation](../../../../../tests/pimd/pes/nh3.cpp) and [H₅O₂⁺ Tapenade comparison](../../../../../tests/pimd/pes/h5o2.cpp) test the numerical paths separately.

At the archived positions, 13 H₂O₂ and 45 CH₂O Hessian entries and the H₅O₂⁺ energy exceed the historical tolerance. The counts depend on coordinate rounding and compiler reductions. The comparison preserves the original data and tolerances. GNU vectorization of the H₅O₂⁺ distance reductions gave a finite-difference translation residual of 9.35e-7 against an 8e-7 limit in both projects. The [kernel target](../../../../../src/pimd/model/molecular_pes/CMakeLists.txt) disables tree vectorization for that source and uses precise Intel floating-point semantics.

NH₃ passes cyclic hydrogen permutation checks but exchanging two hydrogens changes the fitted energy and derivatives at the archived geometry. Keep the atom order fixed and see the [open symmetry question](../../doc_proposals/model/nh3-exchange.md) before using symmetry-related configurations.
