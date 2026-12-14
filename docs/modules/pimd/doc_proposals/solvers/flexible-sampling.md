# Finite-step errors in flexible cells

Which force and piston updates would reduce sampling error in the flexible-cell splittings? The [implemented steps](../../doc_design/solvers/npt.md#complete-steps) preserve the timings of `opendf` `b82a6df5`. An exact match to those operations does not establish the stationary distribution of a discrete method. In particular, a flexible piston bath changes the live momentum while the next cell exponential can still use the earlier value. A pressure kick can also use a derivative from a different cell.

## Endpoint experiment

Build the tests following the [runtime instructions](../../doc_design/runtime.md#failure-handling-and-checks). The [ensemble executable](../../../../../tests/pimd/md/npt_ensemble.cpp) uses five atoms of mass 1.5, $k_{\mathrm B}T=0.8$, $P_\mathrm{ext}=0.4$, $W=3.2$ and particle and piston frictions 1.4 and 1.6 in atomic units. Both baths act every step. All momenta, positions and initial tilts are zero. The isotropic ideal gas starts in a cube with $V=(N+1)k_{\mathrm B}T/P_\mathrm{ext}$. The flexible test uses $U=\kappa\mathbf h:\mathbf h/2-P_\mathrm{ext}V$ with $\kappa=1.2$ and initial edge $\sqrt{Nk_{\mathrm B}T/\kappa}$.

Each call covers both pressure drives and four cells, using one endpoint per independently seeded trajectory. The fourth argument multiplies the duration of 24 atomic time units. The default grids use steps of 0.06, 0.03 and 0.015 at fixed duration. An optional fifth argument selects a single grid by its number of steps per 24 time units. The larger run includes an additional grid of 3,200 steps to check for residual errors at 0.0075. Use a release build for these extended tests.

```sh
for method in OABCD OACDB OCDAB ODABC OADBC OABDC U_Middle GROMACS_vv GROMACS_vv_avek
do
    ./build/test_pimd_npt_ensemble "$method" 4096 2026 1
    ./build/test_pimd_npt_ensemble "$method" 8192 8729 2
    ./build/test_pimd_npt_ensemble "$method" 32768 14057 1
    ./build/test_pimd_npt_ensemble "$method" 32768 14057 1 3200
done
```

Each printed field gives the sample mean and second raw moment, then their signed deviations in [analytic standard errors](../../doc_develop/theory/classical-npt.md#analytic-distribution-checks). The program prints `FAIL` and exits with status 1 if any absolute deviation exceeds five. It finishes the other combinations before exiting. Common seeds across grids and methods correlate the comparisons. The threshold applies to each moment separately. Doubling the duration with a new seed checks sensitivity to starting at rest. Endpoint agreement alone cannot establish equilibration.

## Measurements

For the isotropic case test the scaled volume `V`, physical kinetic energy `K` and squared piston momentum `B`. For the flexible cells test the three scaled diagonal squares `a`, `b` and `c`, plus `xy`, `xz` and `yz` for upper cells. These give 648 moments per grid across the nine splittings. Also test 108 particle and 108 piston moments per grid for the flexible cells. Here `B` denotes $Y=\beta\mathbf B:\mathbf B/W$, with a chi-square reference of three degrees of freedom for `Diag` and six for `Upper`.

The three right columns report the largest absolute deviation in standard errors, with the number exceeding five in parentheses. The flexible kinetic columns are additional diagnostics.

| Replicas | Duration | Step | Ideal gas and cell shape | Flexible particle kinetics | Flexible $Y$ |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 4096 | 24 | 0.06 | 4.74 (0) | 1.96 (0) | 5.43 (6) |
| 4096 | 24 | 0.03 | 2.47 (0) | 1.70 (0) | 3.94 (0) |
| 4096 | 24 | 0.015 | 3.01 (0) | 1.41 (0) | 1.70 (0) |
| 8192 | 48 | 0.06 | 4.90 (0) | 1.93 (0) | 7.09 (30) |
| 8192 | 48 | 0.03 | 4.05 (0) | 1.03 (0) | 3.57 (0) |
| 8192 | 48 | 0.015 | 3.11 (0) | 2.27 (0) | 2.59 (0) |
| 32768 | 24 | 0.06 | 8.26 (51) | 2.07 (0) | 12.04 (48) |
| 32768 | 24 | 0.03 | 4.31 (0) | 2.34 (0) | 5.27 (2) |
| 32768 | 24 | 0.015 | 3.38 (0) | 2.88 (0) | 3.69 (0) |
| 32768 | 24 | 0.0075 | 3.34 (0) | 1.25 (0) | 2.84 (0) |

In the 4,096-replica run the six outliers were second moments of $Y$ for `OCDAB`, `OADBC` and `OABDC` with `kT` and either upper measure. For `OCDAB` with `MTK` they were 52.985, 50.566 and 48.081 under refinement, against 48 with standard error 0.919. The two late-cell variants give identical cell statistics for this thermal, position-independent potential.

With 8,192 replicas, the same three methods exceeded the threshold for the mean of $Y$ in both upper measures with both drives. The second moments did too, except for `OADBC` with `QR` and `Ek`. In `GROMACS_vv` the mean and second moment exceeded the threshold for `MTK` with both drives and `QR` with `kT`. The mean also exceeded it for `Diag` with `kT`. The largest deviation was the `OCDAB`, `MTK`, `kT` mean. It fell from 6.271 to 6.099 to 5.974 against a target of 6 with standard error 0.0383.

The 32,768-replica run resolved a shape bias at 0.06. All 51 outliers among the 648 gas and shape moments came from `Upper`. Of these, 25 used `MTK` and 26 used `QR`. Nine affected the mean scaled $a^2$ and 42 affected shear second moments. `OABCD`, `OACDB` and `U_Middle` gave low shear outliers. `OADBC`, `OABDC` and `GROMACS_vv` gave high ones. The largest discrepancy was the `xz` second moment for `GROMACS_vv` with `MTK` and `kT`. Neither `Diag` nor the isotropic gas exceeded the threshold on any tested grid.

At the same coarse step both moments of $Y$ exceeded the threshold for `OCDAB`, `OADBC`, `OABDC` and `GROMACS_vv` in all three flexible cells and both drives. At 0.03 only the mean for `OABDC` and the second moment for `GROMACS_vv` remained outside, both for `MTK` with `Ek`. All 864 moment checks passed at both 0.015 and 0.0075. At 0.0075 the largest absolute deviation was 3.34 standard errors for the `xz` second moment of `U_Middle` with `MTK` and `Ek`. The time steps here give no accuracy bound for a molecular force field.

## One shear mode

A restricted model separates two effects of the ordering. Hold $h_{22}$ and all other modes fixed except for $h_{12}$ and $B_{12}$. With $u=\sqrt{\beta\kappa}h_{12}$, $v=\sqrt{\beta/W}B_{12}$ and $\omega=h_{22}\sqrt{\kappa/W}$, the shear drift and kick satisfy $\dot u=\omega v$ and $\dot v=-\omega u$ in the thermal test. Write $d=\omega\Delta t$ and $c=\exp(-\gamma\Delta t)$ for piston friction $\gamma$. Let $u$ be the last force coordinate of the current step and $e$ its endpoint shear. Let $v$ be the endpoint piston for the first four rows below. In the GROMACS rows use the piston just after the first kick of the current step. The last kick then gives $w=v-du/2$ before the final half bath. The endpoint piston in these two rows has variance $c\,\operatorname{Var}(w)+1-c$.

Use $\eta=\sqrt{1-c^2}\xi$ with $\xi$ standard normal. The two independent piston half baths in `U_Middle` combine to this noise in law because the cell uses a fixed snapshot across both. In the GROMACS rows the last and next first half baths combine across a step boundary. The two half kicks on either side of these baths use the same force coordinate, giving $z=cv-(1+c)du/2+\eta$. With $w=v-du/2$ in all rows the recurrence from one force record to the next is

| Method | $u'$ | $v'$ | $e$ |
| --- | --- | --- | --- |
| `OABCD`, `OACDB`, `U_Middle` | $u+dw$ | $cw-du'/2+\eta$ | $u$ |
| `OCDAB` | $u+dw$ | $cw-du/2+\eta$ | $u$ |
| `OADBC`, `OABDC` | $u+dv$ | $cw-du'/2+\eta$ | $u+dv/2$ |
| `ODABC` | $u+dv$ | $cv-(1+c)du'/2+\eta$ | $u+dv/2$ |
| `GROMACS_vv` | $u+d(v+z)/2$ | $z$ | $u+dv/2$ |
| `GROMACS_vv_avek` | $u+dz$ | $z$ | $u$ |

In the first row, eliminating $w$ gives $u_{n+2}=(1+c-d^2)u_{n+1}-cu_n+d\eta_n$. For $0<c<1$ and $0<d^2<2(1+c)$, stationarity gives $\operatorname{Cov}(u_n,u_{n+1})=(1+c-d^2)\operatorname{Var}(u_n)/(1+c)$. The variance equation then gives

$$ \operatorname{Var}(u)=\frac{(1+c)^2}{2(1+c)-d^2},\qquad \operatorname{Var}(v)=1+\frac{(1-c)^2d^2}{4[2(1+c)-d^2]}. $$

At the initial edge $\omega^2=1.25$. The predicted shear variances at the first three step sizes are 0.9554, 0.9769 and 0.9882. The coupled `U_Middle` test with `MTK`, `kT` and 32,768 replicas gave second moments of 0.9587, 0.9797 and 0.9965 for `xy`. The moving diagonal and other shear components preclude an exact magnitude comparison.

For each stable row write $(u',v')^{\mathrm T}=M(u,v)^{\mathrm T}+\mathbf r\eta$. Solving $S=MSM^{\mathrm T}+(1-c^2)\mathbf r\mathbf r^{\mathrm T}$ for the stationary covariance and transforming to the two endpoint variables gives the following coefficients $L$ in $\operatorname{Var}=1+L\Delta t+O(\Delta t^2)$. A zero coefficient leaves possible higher-order errors.

| Method | Endpoint shear | Endpoint piston |
| --- | ---: | ---: |
| `OABCD`, `OACDB`, `U_Middle` | $-\gamma/2$ | $0$ |
| `OCDAB` | $(\omega^2-\gamma^2)/(2\gamma)$ | $\omega^2/(2\gamma)$ |
| `OADBC`, `OABDC`, `GROMACS_vv` | $\omega^2/(2\gamma)$ | $\omega^2/(2\gamma)$ |
| `ODABC`, `GROMACS_vv_avek` | $0$ | $0$ |

The [shear regression](../../../../../tests/pimd/md/npt_math.cpp) tests the force coordinate, pressure source and live piston for each ordering at a selected step. This restricted calculation explains how the force timing and propagation snapshot can produce errors linear in the step. It does not establish an order of convergence for the coupled cell.

## Diagonal shifts

In the coupled `kT` test, `OACDB` and `U_Middle` use a single flexible momentum snapshot $\mathbf B_n^*$ for both cell updates. Write $c=\exp(-\gamma\Delta t)$ as above. The last kick of one step and the first of the next use the same cell. The diagonal updates are therefore

$$ \log\frac{h_{ii,n+1}}{h_{ii,n}}=\frac{\Delta t}{W}B^*_{ii,n}, $$

$$ B^*_{ii,n+1}=c B^*_{ii,n}+\zeta_{i,n}+\Delta t\left[(N+1)k_{\mathrm B}T+Q_{ii}-\kappa\sum_j h_{ij,n+1}^2\right]. $$

Here $\zeta_{i,n}$ is the zero-mean bath noise and $\mathbf Q$ is the [measure correction](../../doc_develop/theory/classical-npt.md#rotation-and-the-qr-weight). At stationarity with finite moments and finite mean log edges, $\mathrm E[B^*_{ii,n}]=0$. Thus $\beta\kappa\sum_j\mathrm E[h_{ij}^2]=N+1+\beta Q_{ii}$. A downward bias in the two first-row shear variances can raise the scaled mean of $a^2$. At the coarsest step with 32,768 replicas, the scaled first-row sums for `MTK` with `kT` were 6.031 for `OACDB` and 5.978 for `U_Middle`. Their stationary target is 6. This identity relates the moments and provides no independent test of the individual marginals.

## Proposed comparison

Preserve the original substep order and the [physical initial state](../../doc_design/md-files.md#recovery) for each legacy splitting. Test any alternative as a separate method with an explicit force schedule and snapshot rule. Compare two changes independently, refreshing the rate after a flexible bath and evaluating the affine derivative at the cell used for each pressure kick. State the cost in force calls. Derive the stationary covariance of the restricted shear map before fitting any convergence order.

Require the [one-bead regression](../../../../../tests/pimd/md/npt_reference.cpp) to remain unchanged for the existing methods. For a candidate method, repeat the endpoint experiment for each drive and cell, including all kinetic moments. Require every tested moment to fall within five analytic standard errors on the claimed grids and compare at the same physical durations. Verify the stage metadata and the [restart from saved arrays](../../../../../tests/pimd/md/npt_restart.cpp) independently. No such change is selected by this investigation.
