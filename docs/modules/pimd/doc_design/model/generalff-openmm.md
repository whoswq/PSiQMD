# GeneralFF and OpenMM comparison

The [periodic examples](../../doc_guide/md.md#run-a-periodic-system) use the direct Ewald range of OpenMM 8.1.1 Reference for this particular cell and cutoff. The earlier five-site chain comparison used a smaller reciprocal sum in PSiQMD. Matching the sums reduces the initial energy difference from 7.74e−5 to 6.18e−9 kJ/mol. The following results use the [CODATA 2022 scales](../units.md#codata-2022) in PIMD.

## Reproduce the checks

After [building the tests](../runtime.md#failure-handling-and-checks), run the [stored single points](../../../../../tests/pimd/generalff/data/points.json) and the chain trajectory with CTest. To repeat the full study, use Python with NumPy, h5py and OpenMM 8.1.1. Run from the repository root and give the live run a fresh output directory.

```sh
ctest --test-dir build -R '^pimd_generalff' --output-on-failure
python3 tests/pimd/generalff/compare.py build/test_pimd_single_point \
    --live build/psipimd --output build/generalff-comparison
```

The [comparison script](../../../../../tests/pimd/generalff/compare.py) writes `points.json` and `errors.json`. The [single-point driver](../../../../../tests/pimd/generalff/single_point.cpp) calls the production model factory. The [OpenMM calculation](../../../../../tests/pimd/generalff/openmm_diagnostics.py) reads the same input files independently. CTest uses the archived data without importing OpenMM. The live calculation repeats the single points before running any trajectories.

All systems are neutral and use a 2 nm cubic cell, a 0.8 nm cutoff, no constraints, no dispersion correction and no removal of center-of-mass motion. OpenMM's Ewald tolerance of $10^{-8}$ gives $\alpha=5.263009708598366$ nm⁻¹. Its exclusive upper mode bound of 15 corresponds to PSiQMD's inclusive `ewald_kmax=14`. An independent sum over the full reciprocal cube checks the reciprocal energy including the self term to 1e−9 kJ/mol. A different cell or tolerance requires a new check of these bounds.

## Single points

All numbers below are absolute differences. Energy and the configurational affine virial $D=-W$ are in kJ/mol per simulation box. Forces are in kJ/(mol nm). Maxima cover every Cartesian component and all nine tensor entries. Stored-reference limits for energy, force and virial are 1e−6, 2e−5 and 1e−5 in these units.

| System | Isolated terms or features | Energy | Max force | Max virial |
| --- | --- | ---: | ---: | ---: |
| lj6 | Two LJ types, including pairs across a boundary | 1.78e−15 | 4.22e−15 | 6.22e−15 |
| bonded4 | Bonds, angles and a torsion with a 37° phase | 4.09e−14 | 1.06e−11 | 1.27e−12 |
| ions6 | Six charges of ±0.5 e with LJ disabled | 1.83e−7 | 3.00e−7 | 2.28e−7 |
| water4 | Four flexible three-site molecules with exclusions | 1.28e−8 | 1.99e−6 | 7.78e−7 |
| periodic_chain5 | Eight AMBER chains with scaled 1–4 pairs | 6.18e−9 | 8.71e−9 | 5.76e−9 |

OpenMM supplies energy and forces. The tensor reference combines the direct force group with a separately calculated reciprocal derivative. For whole molecules the direct term is $-\sum_i r_i\otimes F_i^{\rm direct}$ plus $\sum_{i<j}s_{ij}\otimes F_{ij}$ for ordinary pairs crossing the boundary. Here $s_{ij}$ is the raw separation minus its minimum image. At fixed fractional coordinates each reciprocal phase stays constant. Differentiating the reciprocal weights with respect to affine strain gives

$$ D_{\rm rec}=\sum_{k\ne0} w_k \left[\left(\frac{2}{k^2}+\frac{1}{2\alpha^2}\right)kk^T-I\right], \qquad w_k=\frac{2\pi C}{V}\frac{\exp[-k^2/(4\alpha^2)]}{k^2} \left|\sum_i q_i e^{i k\cdot r_i}\right|^2 . $$

A second check scales each edge and the matching coordinates together in one OpenMM context. Central differences at strains 2e−5 and 1e−5 with Richardson extrapolation agree with the three diagonals to 5.44e−7 kJ/mol or better, within the 2e−6 limit. This check does not strain a triclinic cell.

## Sources of the differences

The following scan changes only the inclusive PSiQMD reciprocal bound for the initial chain configuration. OpenMM stays fixed. Agreement with this finite sum is distinct from convergence to an infinite sum.

| Bound | Energy | Max force | Max virial |
| ---: | ---: | ---: | ---: |
| 10 | 7.74e−5 | 7.44e−5 | 7.72e−4 |
| 12 | 7.33e−7 | 5.16e−7 | 1.39e−5 |
| 14 | 6.18e−9 | 8.71e−9 | 5.76e−9 |
| 16 | 8.71e−9 | 1.12e−8 | 4.46e−8 |

Three independent calculations explain the remaining single-point differences at bound 14. The live check subtracts each predicted contribution component by component before taking maxima. A residual above 1e−8 in any field fails the check.

- The [CODATA 2022 conversions](../../../../../src/pimd/core/math/constants.h) give a Coulomb prefactor of 138.9354575503861 kJ nm/(mol e²). This is the product of the hartree in kJ/mol and the bohr in nm. [OpenMM 8.1.1](https://github.com/openmm/openmm/blob/8.1.1/platforms/reference/include/SimTKOpenMMRealType.h) uses 138.93545764438198. Scaling an electrostatics-only reference by the relative difference predicts a signed PSiQMD minus OpenMM contribution of +6.46e−9 kJ/mol for the chains and +1.83e−7 for the ions.
- The [real-space table](../../../../../src/pimd/model/electrostatics/erfc_exp_table.h) interpolates erfc in 1024 cubic Hermite intervals. Evaluating the Hermite basis and its derivative against analytic erfc predicts contributions of 1.85e−6 to the maximum water force error and 7.69e−7 to the virial error. Differentiation amplifies the interpolation error.
- For the chains, the AMBER file stores rounded CT/CM cross coefficients. OpenMM combines the like-type parameters for ordinary unlike pairs. Evaluating the difference of the two LJ expressions gives −2.81e−10 kJ/mol in energy. After all three corrections, the chain residuals are 1.02e−12 in energy, 5.08e−11 in force and 1.27e−11 in virial.

## Trajectories

Each NVE run starts at rest with the same masses and positions. Both implementations perform one half kick, two half drifts and one half kick with the new forces for 100 steps of 0.25 fs. OpenMM uses a CustomIntegrator to keep momenta at integer times. Results include step zero. The live limits on position, potential energy and total energy are 1e−8 nm, 1e−6 kJ/mol and 1e−6 kJ/mol. The [chain regression](../../../../../tests/pimd/generalff/periodic.py) further requires potential and total energy differences below 2e−7 and 1e−7 kJ/mol, respectively.

| System | Max position (nm) | Max potential | Max total | Max force along separate paths | Max force at identical positions |
| --- | ---: | ---: | ---: | ---: | ---: |
| lj6 | 8.19e−14 | 1.15e−12 | 1.75e−14 | 2.32e−12 | 1.11e−14 |
| bonded4 | 6.62e−12 | 6.14e−9 | 4.28e−12 | 2.39e−6 | 2.25e−11 |
| ions6 | 5.45e−12 | 1.87e−7 | 1.83e−7 | 3.90e−7 | 3.80e−7 |
| water4 | 6.71e−11 | 4.86e−8 | 1.56e−8 | 4.09e−6 | 2.74e−6 |
| periodic_chain5 | 5.15e−12 | 6.59e−8 | 6.22e−9 | 2.86e−6 | 8.75e−9 |

The last column evaluates GeneralFF at every OpenMM frame. The preceding column includes the response of stiff bonds to small changes in coordinates. These are differences between programs, independent of the energy drift within either trajectory.

The [test conversions](../../../../../tests/pimd/generalff/codata2022.py) take one atomic unit as $M=0.0005485799090441$ u, $L=0.0529177210544$ nm, $T=0.000024188843265864$ ps and $E=2625.499639479163$ kJ/mol. In nm/ps² the numerical acceleration for a given force in kJ/(mol nm) and mass in u includes the factor $s=ML^2/(ET^2)=0.999999998951365$. OpenMM uses $s=1$ with its molar mass convention. The former PIMD scales gave $s=1.000000107314465$ and a maximum chain potential difference of 6.12e−6 kJ/mol under the same conditions.

The separate `codata_units` control multiplies OpenMM velocity kicks by $s$ and divides its kinetic energy by $s$. It leaves the inputs, nominal step, electrostatic coefficient and PIMD code unchanged. In this control the chain position and potential discrepancies fall to 1.18e−13 nm and 6.26e−9 kJ/mol. The bonded-only position discrepancy falls to 9.44e−16 nm. The primary results above use unmodified OpenMM units. These deterministic comparisons establish neither stochastic trajectory equivalence nor equilibrium sampling.
