# Hydrogen exchange in the NH3 fit

Does the fitted model require an orientation convention, or is the asymmetric response to odd hydrogen permutations an error in the original expression?

At the [NH₃ test geometry](../../../../../tests/pimd/pes/historical.json), exchanging the last two hydrogens raises the energy by 2.35677307488e-6 hartree. After restoring index order the maximum absolute differences in positive gradient and Hessian are 7.09509565903e-4 hartree per bohr and 2.84205561036e-2 hartree per bohr squared. The unmodified opendf d26e2b6e kernel gives the same differences. A cyclic permutation passes. The [migrated model](../../doc_design/model/smallmol.md) preserves the original fit.

Run `ctest --test-dir build -R '^pimd_(smallmol|nh3)$' -V` to reproduce the archived case. The [exchange test](../../../../../tests/pimd/pes/smallmol.cpp) pins the discrepancy. A separate correction would require checking the coordinate convention against an independent potential definition, comparing the generated and expanded forms and testing all six hydrogen permutations at multiple geometries. Require energy, reindexed gradient and Hessian agreement within the existing symmetry bounds of 5e-11, 2e-11 and 2e-10 in atomic units before claiming full exchange symmetry.
