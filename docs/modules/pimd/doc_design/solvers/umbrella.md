# Harmonic umbrella on a closed path

Use the [run guide](../../doc_guide/umbrella.md) for inputs and the [analysis contract](../umbrella-analysis.md) for unbiasing. One run has one window. The [input reader](../../../../../src/pimd/solver/bias/UmbrellaInput.cpp) constructs a [scalar collective variable](cv.md), one harmonic potential and its placement. The [path settings](../../../../../src/pimd/solver/pathintegral/PimdSolverState.cpp) require a closed Trotter path with explicit `free_energy` measurements. Only NVT and isotropic NPT are supported. A single bead uses the same path with no quantum correction. Flexible cells, full PPI, high-order actions and the classical `md` solver reject this option.

## Single insertion

Let $N=N_{\mathrm{bead}}$, $\beta$ denote the inverse thermal energy and $\xi_s$ the coordinate of bead $s$. A window with center $z$ and stiffness $\kappa\geq 0$ has component energies $B_s=\kappa d_s^2/2$, with $d_s=\xi_s-z$ reduced to the nearest periodic displacement where applicable. A half-period tie makes the derivative ambiguous and stops propagation.

For a fixed insertion, $B=B_{s_0}$ and $w_s=\delta_{s,s_0}$. The discrete Trotter measure is invariant under cyclic bead relabeling. Averaging the fixed insertion's Boltzmann factor over equivalent labels preserves its partition sum. The resulting energy and conditional probabilities are

$$ B=-\beta^{-1}\log\left(\frac{1}{N}\sum_s e^{-\beta B_s}\right),\qquad
 w_s=\frac{e^{-\beta B_s}}{\sum_t e^{-\beta B_t}}. $$

Differentiation gives $\nabla_s B=w_s\kappa d_s\nabla_s\xi_s$. The [bias kernel](../../../../../src/pimd/solver/bias/HarmonicSingleInsertionUmbrella.cpp) shifts the exponent by the minimum component energy. No label is drawn. It reuses one sparse Jacobian and rebuilds its periodic geometry when the cell changes.

## Force and pressure stages

1. The group leader receives physical gradients and optional virials after the usual [distributed bead evaluation](../runtime.md#evaluation-service). The model has no window state.
2. [Force refresh](../../../../../src/pimd/solver/pathintegral/Action.cpp) copies the physical gradient into the sampling buffer. The bias kernel adds $N\nabla_s B$ before the representation transform divides by $N$. This yields the gradient of $N^{-1}\sum_s U_s+B$ in addition to the usual spring terms. It leaves the bare gradients and energies intact. The physical force projection for the density correction is $q_s=-\nabla_s\xi_s^{\mathrm T}\mathbf M^{-1}\nabla_s U_s$ with physical masses. Both $q_s$ and the force contraction exclude the bias.
3. Scaling positions and cell by $e^\lambda$ gives the bias response $D_B=\sum_s w_s\kappa d_s a_{\xi,s}$, where $a_{\xi,s}=\mathrm d\xi_s/\mathrm d\lambda$ at zero. The isotropic virial receives $D_B/3$ on each diagonal. Only its trace has physical meaning for this contribution. The direct pressure increment is $-D_B/(3V)$. With reduced coupling the [internal displacement correction](../../doc_develop/theory/pathintegral.md#pressure) already uses the biased sampling gradient. Adding a second correction would count the same displacements twice.
4. Samples use the last force stage, including its cell. In `ODABC`, `OADBC`, `OABDC` and `GROMACS_vv` this cell can precede the step-end cell. Follow the [pressure stage table](pathintegral.md#pressure-stages) when comparing trajectories. The centroid-virial kinetic estimate also uses the sampling gradient. Estimates from a biased run require the corresponding ensemble interpretation.

## Output and recovery

The [writer](../../../../../src/pimd/solver/pathintegral/io/UmbrellaWriter.cpp) attaches the following fields to the v5 sample grid independently of the Cartesian frame selection. Here $S$ denotes the valid sample count. All quantities use Hartree atomic units with radians for angles.

| Placement | Shape | Datasets |
| --- | --- | --- |
| Both | $[S]$ | `potential_energy` (physical bead mean), `umbrella_bias_energy` ($B$), `biased_potential_energy` (their sum), `force_contraction` |
| Fixed | $[S]$ | `reaction_coordinate`, `ppi_cv_force_projection` for the selected bead |
| Cyclic | $[S,N]$ | `reaction_coordinate_beads`, `ppi_cv_force_projection_beads` in bead order, before applying weights |
| Cyclic | $[S]$ | `umbrella_component_mean_energy` ($\sum_s w_s B_s$), `umbrella_effective_bead_count` ($1/\sum_s w_s^2$), `umbrella_weight_entropy` ($-\sum_s w_s\log w_s$), `umbrella_max_bead_weight` |

In the JSON definition attribute, `solver.umbrella` holds normalized parameters and `umbrella` holds the input, CV identifier, value kind, topology, period and schema version (1 fixed, 2 cyclic). [GeneralFF](../../../../../src/pimd/model/generalff/GeneralFFModel.cpp) also records the effective topology in the model definition so equal paths with different contents cannot silently identify two ensembles.

[Import](pathintegral.md#files-and-import) restores the physical initial state and optionally the checkpoint RNG. Derived CV values, posterior weights, gradients and pressure are recomputed under the destination settings, including when changing or removing the window. A failed force stage cannot publish a new sample. Discard the failed stage and follow the valid-count and checkpoint rules for v5.

## Verification

Run `ctest --test-dir build -R '^pimd_(cv|umbrella.*|free_energy_.*)$' --output-on-failure`.

- The [bias test](../../../../../tests/pimd/umbrella/umbrella.cpp) checks a four-term sum from opendf, finite differences within $3\times10^{-10}$ and cyclic permutations. For a single bead in $U=x^2/2$ with $B=(x-1)^2$ at $\beta=2$, both placements give identical endpoints. The mean and variance about the exact mean agree with $2/3$ and $1/6$ within five standard errors over 1,024 independent paths.
- The same test uses two collinear bonds of length 1 and 3 in a cube of volume 1,000. At $z=2$, $\kappa=2$ both component energies are 1. With all modes scaled, $-3V\Delta P$ is 6 for the second bead and 2 for the cyclic marginal. With reduced coupling it is 2 for fixed staging, 4 for fixed normal modes and zero for cyclic insertion. The tolerance is $10^{-12}(1+|x_{\mathrm{ref}}|)$.
- [Executable tests](../../../../../tests/pimd/umbrella/dynamics.py) reconstruct derivatives and physical projections for NH₃, H₅O₂⁺, H₂O₂ and reduced OHO. They also exercise periodic restarts, mismatched force and step-end cells, invalid input, a half-period tie, all four parallel layouts and failure during a grouped evaluation.
- For a direct opendf comparison, use the four-bead `unitests/test_integration/run_nh3_umbrella_short.py` case from revision `5cb1cca7`. Reevaluate each of its six saved paths at local step zero using the same coordinates, $\beta=1052.5833724120484$, $z=0.2$ and $\kappa=0.2$ in atomic units. The maximum absolute differences were $3.4\times10^{-16}$ bohr for height, $1.1\times10^{-17}$ hartree for bias and $3.1\times10^{-15}$ hartree/bohr for the sampling gradient. For the contraction and projected force the maximum difference divided by the maximum reference magnitude was $1.09\times10^{-7}$. Both scale with inverse mass. The source used $1.66053886\times10^{-27}/(9.1093835611\times10^{-31})$ electron masses per atomic mass unit. PSiQMD keeps its [CODATA 2022 conversion](../../../../../src/pimd/core/math/constants.h). This comparison concerns identical configurations only.
