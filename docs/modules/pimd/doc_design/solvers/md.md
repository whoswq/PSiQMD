# Classical molecular dynamics

The [MD update](../../../../../src/pimd/solver/md/MdIntegrator.cpp) propagates unconstrained Cartesian positions and canonical momenta with diagonal physical masses, one bead and either isolated boundaries or a fixed [GeneralFF cell](../model/generalff.md). In a periodic run the evaluator receives the same cell at every force call. The integrator leaves coordinates unwrapped and has no barostat. All quantities are in atomic units. Its state includes the endpoint potential and positive gradient. At preparation, evaluate once. Each complete step of duration $h$ uses the following operations.

1. Subtract $h\mathbf{g}/2$ from momentum.
2. Add $(h/2)\mathbf{M}^{-1}\mathbf{p}$ to position.
3. For BAOAB apply the [Langevin step](../../../../../src/pimd/solver/thermostat/Langevin.cpp). Velocity Verlet skips this operation and consumes no random draws.
4. Repeat the half drift, evaluate at the new position once and repeat the half kick with the new gradient.

For Langevin friction $\gamma>0$ let $c=\exp(-\gamma h)$ and $\beta=1/(k_{\mathrm B}T)$. Each component receives an independent scalar standard normal $\xi_i$ in coordinate order.

$$ p_i'=c p_i+\sqrt{1-c^2}\sqrt{M_i/\beta}\,\xi_i $$

This preserves the Maxwell variance $M_i/\beta$ in the thermostat substep. Thermal initialization uses the same width without damping. The reported kinetic energy is the sum of $p_i^2/(2M_i)$ at a complete step. The total adds the physical potential. No translational or rotational components are removed. For an isolated molecule the unconstrained center of mass is free, so a stationary absolute position distribution is not implied.

## Validation and storage

[MD assembly](../../../../../src/pimd/solver/md/MdSolver.cpp) checks the integrator and heat bath together before propagation. The Langevin coefficients and masses share one Cartesian layout. Initialization and import check that the state has D positions, momenta and gradient components and one potential energy. Bind the [force callback](../runtime.md#evaluation-service) after installing that state. The update, thermostat and kinetic energy kernels assume this layout throughout the trajectory. A refresh must overwrite the bound arrays in place.

The scheduled check scans the current state for nonfinite values. Checks before publishing samples or checkpoints and at completion also remain active when the check interval is zero. A failed update or check invalidates the live trajectory.

## Independent checks

For a one-dimensional harmonic potential $kx^2/2$ and mass $m$, define $a=1-h^2k/(4m)>0$. The Verlet map preserves $p^2/(2m)+akx^2/2$. Starting from rest, the maximum relative physical energy error is bounded by $1-a$. The [NVE test](../../../../../tests/pimd/md/md_nve.cpp) checks a hand-computed step at 1e-13 scaled tolerance, reversal and the error ratio at fixed duration 60. The [H₅O₂⁺ test](../../../../../tests/pimd/pes/stability.cpp) uses two distorted configurations and compares 1 ps at 0.20 and 0.10 fs with the legacy gradient path.

For BAOAB, the first kick and drift map diagonal variances $(1/(\beta k),ma/\beta)$ to $(a/(\beta k),m/\beta)$ with zero cross covariance. The Langevin step preserves the latter, then the drift and kick restore the former. Thus the finite-step stationary momentum variance differs from the Maxwell variance. The [NVT test](../../../../../tests/pimd/md/md_nvt.cpp) recovers the linear map and noise response by probing the update with fixed noise and requires a relative covariance residual below 2e-11. It checks one endpoint from each of 8192 independent trajectories started at rest with seed 2026, 100 steps of 0.8, unit mass and stiffness, inverse temperature 0.8 and friction 0.37. The Gaussian second-moment standard error is the predicted variance times $\sqrt{2/8192}$. The acceptance band is five standard errors.
