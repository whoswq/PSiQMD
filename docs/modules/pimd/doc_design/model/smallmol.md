# Isolated molecular potentials

[smallmol](../../../../../src/pimd/model/molecular_pes/smallmol.cpp) binds one three-dimensional molecule. The [system reader](../../../../../src/pimd/model/molecular_pes/species.cpp) supplies neutral isotope masses and reference positions. Explicit masses may differ. If atom labels are supplied, they must match the order below.

| Species | Atom order | Cartesian dimension | Backend |
| --- | --- | ---: | --- |
| `#h2o` | H O H | 9 | Water potential and derivatives |
| `#h2o2` | H O O H | 12 | KCH, corrected Hessian conversion |
| `#ch2o` | O C H H | 12 | Fitted polynomial, analytic gradient, differenced Hessian |
| `#ch4` | C H H H H | 15 | SP2001 |
| `#nh3` | N H H H | 12 | Generated polynomial graph with expanded reference |
| `#h5o2` | O O H H H H H | 21 | Protonated water dimer, generated gradient and specialized Hessian |

The model takes Cartesian positions in bohr, atom then xyz. It overwrites the energy in hartree and any requested positive gradient and row-major Cartesian Hessian in hartree per bohr and hartree per bohr squared. The factory selects the Fortran entry point for the species. The local evaluator binds the derivative order after checking the Cartesian layout and model capabilities. Direct calls with new views check shapes and unsupported outputs on entry. The adapter copies coordinates, supplies private gradient storage for Hessian-only requests and transposes Fortran storage. A cell, strain response, pressure or higher derivatives are unsupported. Coincident atoms and reported internal coordinate failures invalidate the request. The local evaluator checks finite inputs and outputs. Serialize calls within each process because AD stack and error status are shared. The 12- and 21-direction modules are distinct. AD stack allocation failure terminates the process with failure status.

## Equivalence and limits

The [contract test](../../../../../tests/pimd/pes/smallmol.cpp) compares every requested component with [opendf d26e2b6e results](../../../../../tests/pimd/pes/opendf.json) at the [archived coordinates](../../../../../tests/pimd/pes/historical.json). The bound is 1e-12 times one plus the absolute reference. The historical H₂O₂ Hessian is multiplied by 0.5291772109 only for comparison. The test checks that any historical exceedance also occurs in the external baseline. The [derivative sweep](../../../../../tests/pimd/pes/smallmol_derivatives.cpp), [NH₃ expanded calculation](../../../../../tests/pimd/pes/nh3.cpp) and [H₅O₂⁺ Tapenade comparison](../../../../../tests/pimd/pes/h5o2.cpp) test the numerical paths separately.

The plan recorded 21 H₂O₂ and 76 CH₂O Hessian differences and H₅O₂⁺ differences in energy, 15 gradient and 95 Hessian entries. Counts depend on coordinate rounding and compiler reductions. At the exact archived positions with the stage 4 build, 13 H₂O₂ and 45 CH₂O Hessian entries and the H₅O₂⁺ energy exceed the historical tolerance. These comparisons preserve the original data. GNU vectorization of the H₅O₂⁺ distance reductions gave a finite-difference translation residual of 9.35e-7 against an 8e-7 limit in both projects. The [kernel target](../../../../../src/pimd/model/molecular_pes/CMakeLists.txt) disables tree vectorization for that source and uses precise Intel floating-point semantics.

NH₃ passes cyclic hydrogen permutation checks but exchanging two hydrogens changes the fitted energy and derivatives at the archived geometry. Keep the atom order fixed and see the [open symmetry question](../../doc_proposals/model/nh3-exchange.md) before using symmetry-related configurations.
