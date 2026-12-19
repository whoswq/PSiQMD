# Classical molecular dynamics

[MdSolver](../../../../../src/pimd/solver/md/MdSolver.cpp) selects [NPT](npt.md) when `barostat` is present. At fixed volume it calls `integrate_nve_step` for velocity Verlet or `integrate_nvt_step` for BAOAB and OBABO. The [shared NVT sequences](../../../../../src/pimd/solver/integrator/NvtSplitting.h) select the bath duration and force point for each Langevin step. The [fixed-cell steps](../../../../../src/pimd/solver/md/MdNvtIntegrator.cpp) propagate one unconstrained Cartesian bead with diagonal physical masses and canonical momenta. Coordinates remain unwrapped. A periodic trajectory retains its cell from [GeneralFF](../model/generalff.md) or a [built-in model](../model/builtins.md), including a cell frozen by [import](../md-files.md#recovery). All quantities use atomic units.

## Complete steps

Let $h$ be the full time step. Over duration $s$, `A` adds $s\mathbf M^{-1}\mathbf p$ to positions, `B` subtracts $s\mathbf g$ from momenta and `O` applies the [Langevin bath](../../../../../src/pimd/solver/thermostat/Langevin.cpp). `F` refreshes the potential and positive gradient at the new position. Evaluate once at preparation.

| Integrator | Ordered operations, fractions of $h$ | Independent normals per step for $D$ coordinates |
| --- | --- | ---: |
| `velocity_verlet` | B½ A½ A½ F B½ | 0 |
| `BAOAB` | B½ A½ O1 A½ F B½ | $D$ |
| `OBABO` | O½ B½ A1 F B½ O½ | $2D$ |

These sequences follow `opendf` revision `b82a6df5`, `solvers/solvers_statistics/common/pimd/pimd_dynamics.cpp` at one bead with zero spring. Verlet retains two separately rounded half drifts. OBABO uses a single full drift and finishes its second bath before sampling or [checkpointing](../md-files.md#recovery). Never merge baths across step boundaries. A failed force call prevents the remaining kick and bath.

For Langevin friction $\gamma>0$ let $c=\exp(-\gamma s)$ and $\beta=1/(k_{\mathrm B}T)$. Each bath call draws fresh independent standard normals $\xi_i$ in coordinate order, two MT19937 words per component. The CPU [Box–Muller implementation](../../../../../src/pimd/core/math/random.cpp) draws 64 consecutive pairs of uniforms per full block and computes one scalar normal per pair. Any tail uses the same scalar transform. No draws carry over to the next bath or checkpoint.

$$ p_i'=c p_i+\sqrt{1-c^2}\sqrt{M_i/\beta}\,\xi_i $$

This preserves the Maxwell variance $M_i/\beta$ in the thermostat substep. Thermal initialization uses the same width without damping. The reported kinetic energy is the sum of $p_i^2/(2M_i)$ at a complete step. The total adds the physical potential. No translational or rotational components are removed. For an isolated molecule the unconstrained center of mass is free, so a stationary absolute position distribution is not implied.

## Validation and storage

[`MdParameters`](../../../../../src/pimd/solver/md/MdSolverState.h) defines the NVT and NPT step descriptors. Its [constructor](../../../../../src/pimd/solver/md/MdSolverState.cpp) selects the step and prepares the baths once per run. The Langevin coefficients and masses share one Cartesian layout. Initialization and import check that the state has D positions, momenta and gradient components and one potential energy. Bind the [evaluation arrays](../runtime.md#evaluation-service) after installing that state. The update, thermostat and kinetic energy kernels assume this layout throughout the trajectory. A refresh must overwrite the bound arrays in place.

[AbstractSolver](../../../../../src/pimd/core/control/AbstractSolver.cpp) checks the complete state at `control.check_interval`, before samples and before checkpoints, including the final save. Overlapping events share one check of unchanged state. Zero disables only the periodic check. With [automatic recovery](../../doc_guide/startup.md#retry-a-numerical-failure), snapshots also require validation. A terminal failure invalidates the trajectory.

Unless automatic recovery is enabled, bound single-bead calls skip separate scans of coordinates and derivatives. The model still enforces its geometry restrictions. MPI partitions check results before gathering. A nonfinite value may be detected late or overwritten before a scheduled check, for example by a second NPT force stage. A check at every full step does not inspect every substep.

## Independent checks

The [state test](../../../../../tests/pimd/md/md_state.cpp) checks bath selection, array sizes, initial pressure and invalid values without a solver, MPI or HDF5.

For a one-dimensional harmonic potential $kx^2/2$ and mass $m$, define $a=1-h^2k/(4m)>0$. The Verlet map preserves $p^2/(2m)+akx^2/2$. Starting from rest, the maximum relative physical energy error is bounded by $1-a$. The [NVE test](../../../../../tests/pimd/md/md_nve.cpp) checks a hand-computed step at 1e-13 scaled tolerance, reversal and the error ratio at fixed duration 60. The [H₅O₂⁺ test](../../../../../tests/pimd/pes/stability.cpp) uses two distorted configurations and compares 1 ps at 0.20 and 0.10 fs with the legacy gradient path.

For BAOAB, the first kick and drift map diagonal variances $(1/(\beta k),ma/\beta)$ to $(a/(\beta k),m/\beta)$. The bath preserves this pair, then the drift and kick restore the original variances. For OBABO, the inner Verlet step preserves the Gibbs density of the quadratic invariant above. Each half bath preserves its Maxwell momentum distribution. Thus OBABO has variances $(1/(\beta ka),m/\beta)$. Both have zero cross covariance. At finite $h$ the harmonic position variance is high for OBABO and the momentum variance is low for BAOAB.

The [NVT test](../../../../../tests/pimd/md/md_nvt.cpp) checks exact agreement with scalar draws and momentum updates across block boundaries and serialized engine restores. It checks fixed-noise endpoints to $10^{-13}$ and recovers each noise response separately. The relative covariance residual must stay below $2\times10^{-11}$. With unit mass and stiffness, $\beta=0.8$ and $\gamma=0.37$, the test runs 8192 independent trajectories from rest with seed 2026 to time 80 at $h=0.8,0.4,0.2$. Endpoint means and second moments must lie within five standard errors. For a centered Gaussian with variance $v$ the second-moment standard error is $v\sqrt{2/8192}$. The [executable checks](../../../../../tests/pimd/md/md.py) compare continuous and split trajectories and their final random engines across parallel layouts.
