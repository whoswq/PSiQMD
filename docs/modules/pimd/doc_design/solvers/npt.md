# Classical constant-pressure dynamics

[MdSolver](../../../../../src/pimd/solver/md/MdSolver.cpp) selects a constant-pressure step when the [input](../../doc_guide/md.md#run-at-constant-pressure) contains `barostat`. The calculation uses one Cartesian bead, three coordinates per atom and the same scalar physical mass along all three axes of an atom. All $3N$ momentum components participate. The model must supply a periodic reference cell, allow the requested cell changes and return positive gradients and the full affine energy derivative. Periodic [GeneralFF](../model/generalff.md) and the [3D fluids](../model/builtins.md) meet these requirements. Isolated systems, constraints, symmetric cell propagation, mass tensors, path integrals and other thermostats are outside this implementation.

## State and forces

The [trajectory](../../../../../src/pimd/solver/md/MdSolverState.h) owns the actual cell, positions, momenta, last potential and gradient, random engine and progress. The [pressure state](../../../../../src/pimd/solver/barostat/Barostat.h) adds the current piston momentum, a propagation snapshot, volume and the last force and pressure records. The model supplies the starting shape unless the user selects another compatible cell or imports one. No mutable cell is shared between trajectories.

The leader binds one request for energy, positive gradient and the nine entries of $\mathbf D$ at the current positions and cell. Here $\delta U=\mathbf D:\boldsymbol\epsilon$ for a common left strain of positions and cell. The [pressure kick](../../../../../src/pimd/solver/barostat/Pressure.cpp) forms $(\mathbf K_p-\mathbf D)/V$ for `Ek` and $(Nk_{\mathrm B}T\mathbf I-\mathbf D)/V$ for `kT`. For models with a [hard-cutoff pressure coefficient](../model/builtins.md#pressure-at-a-hard-cutoff) $C$, each force evaluation saves $C/V_F$ using its own cell. Add $C\mathbf I/(V_F V)$ to either pressure tensor at the piston kick. One third of the trace gives `NptState::int_pressure`, written to the `pressure` dataset. The affine derivative includes reciprocal-space and dispersion contributions. Adding another explicit volume derivative would count them twice.

At initialization and scheduled state checks, the scalar pressure and the mean of the three stored diagonal entries must agree within $8\epsilon\max_i|P_{ii}|$, where $\epsilon$ is double-precision machine epsilon. This permits rounding in a cancelling trace. Nonfinite values and nonpositive pressure volumes fail independently. The [state test](../../../../../tests/pimd/md/md_state.cpp) covers both cancellation and inconsistent pressure records.

The input `barostat.pressure` sets `BarostatParameters::ext_pressure`. The isotropic piston update subtracts this external pressure from the internal scalar. The flexible update subtracts it from each diagonal entry of the pressure tensor.

[Initialization](../../../../../src/pimd/solver/md/MdSolverState.cpp) computes the volume from the starting cell and evaluates the force once. A piston kick of duration zero computes the pressure and copies the live piston momentum into the propagation snapshot. The same initialization runs after every [import](../md-files.md#recovery).

## Cell choices

| Input | Cell and piston | Propagation |
| --- | --- | --- |
| `isotropic` | Any right-handed initial cell and one scalar piston | [Uniform dilation](../../../../../src/pimd/solver/barostat/CellUpdate.cpp) preserves all angles and length ratios. |
| `flexible` with `Diag` | Positive diagonal cell and diagonal piston | [Matrix flow](../../../../../src/pimd/solver/barostat/CellUpdate.cpp) permits three independent lengths. |
| `flexible` with `Upper` | Upper triangular cell with positive diagonal and upper triangular piston | The same flow permits six independent components. The default `MTK` and optional `QR` have different equilibrium shape distributions. |

The [continuous equations](../../doc_develop/theory/classical-npt.md) specify the momentum generator, trace correction and measures. `kT` omits direct momentum scaling and retains the physical kicks and both baths. For `Upper` the weights relative to the six cell differentials are $1/(a^2 b)$ for `MTK` and $1/(b c^2)$ for `QR`. The latter adds $2k_{\mathrm B}T\,\operatorname{diag}(1,0,-1)$ to the piston force only. This choice reproduces a static measure. It introduces no rotating-frame dynamics.

For each fixed generator $\mathbf L$, the [matrix routine](../../../../../src/pimd/core/math/Matrix3.cpp) evaluates $\exp(t\mathbf L)$ and $\varphi_1(t\mathbf L)$ together by scaling, a Taylor polynomial and doubling. An upper triangular matrix has diagonal exponential entries $\exp(t L_{ii})$. Recomputing these entries at each doubling prevents a large shear from erasing a much smaller dilation during scaling. The method needs neither an inverse rate nor a complete eigenbasis. The [matrix tests](../../../../../tests/pimd/md/npt_math.cpp) use Jordan blocks, pure shear with a constant source, a zero generator, small arguments, large finite dilations and shears up to $10^{16}$ at a repeated nonzero rate.

The [isotropic drift and kinetic momentum kick](../../../../../src/pimd/solver/barostat/CellUpdate.cpp) integrate a constant source over a substep of duration $t$. For a fixed rate $a$, the source coefficient is $t\varphi_1(z)$ with $z=at$. For $|z|\le 10^{-2}$, Horner evaluation of $\sum_{k=0}^{6}z^k/(k+1)!$ avoids dividing two small numbers and gives $\varphi_1(0)=1$ exactly. The absolute truncation error before rounding is at most $(10^{-2})^7/[8!(1-10^{-2}/9)]<2.5\times10^{-19}$. For larger $|z|$ the coefficient uses `expm1(z) / z`. The [scalar tests](../../../../../tests/pimd/md/npt_math.cpp) isolate both source terms at zero, at both signed thresholds and at their adjacent floating-point values.

## Complete steps

Each step uses one [`NptOperations`](../../../../../src/pimd/solver/md/MdNptIntegrator.h) instance to share the trajectory, bound evaluation, random engine and matrix cache. [`MdParameters::NptSplit`](../../../../../src/pimd/solver/md/MdSolverState.h) groups the step function, bath durations and output stages.

The [nine shared sequences](../../../../../src/pimd/solver/integrator/NptSplitting.h) follow `opendf` revision `b82a6df5`, `solvers/solvers_statistics/npt/nptpimd_dynamics.cpp`. Each row is read left to right. A substep is half a time step unless marked `1`. `F` is an instantaneous evaluation. The step starts with the last stored gradient and affine derivative.

- `A` drifts and dilates positions, `B` kicks and, for `Ek`, rescales momentum in the same flow. `C` updates the cell. `D` computes pressure, kicks the piston and refreshes the propagation snapshot.
- `O` applies the particle Langevin update and `V` the piston Langevin update. Each only runs when its own bath is due.
- `K` is a physical kick, `X` a free particle drift, `M` an `Ek` momentum scaling and `R` a position scaling. `A` and `R` wrap into the centered primitive cell at that point by subtracting the rounded fractional coordinates. `X` leaves positions unwrapped. The force field independently finds the nearest periodic image.
- `F` overwrites the force record, including its cell. The most recent `D` saves its denominator `pressure_volume` and affine derivative `pressure_virial` for [output and restart checks](../md-files.md#recovery). In `ODABC`, `OADBC` and `OABDC` a later `C` changes `volume` while `pressure_volume` retains the earlier cell volume.

| Integrator | Ordered operations | Force calls | Cell changes after last force | Last pressure uses final volume |
| --- | --- | ---: | --- | --- |
| `OABCD` | `D B C A O1 V1 A C F B D` | 1 | No | Yes |
| `OACDB` (default) | `B D C A O1 V1 A C F D B` | 1 | No | Yes |
| `OCDAB` | `B A F D C O1 V1 C D A F B` | 2 | No | Yes |
| `ODABC` | `C B A F D O1 V1 D A F B C` | 2 | Yes | No |
| `OADBC` | `C B D A O1 V1 A F D B C` | 1 | Yes | No |
| `OABDC` | `C D B A O1 V1 A F B D C` | 1 | Yes | No |
| `U_Middle` | `K M D C R V X O1 X V C R F D M K` | 1 | No | Yes |
| `GROMACS_vv` | `V O D C B A1 F B C D O V` | 1 | Yes | Yes |
| `GROMACS_vv_avek` | `V D B O C A1 C F O B D V` | 1 | No | Yes |

The single-bead spring vanishes and the Cayley half-step is a free drift. `U_BCOCB` therefore selects `U_Middle` and normalizes to that name in files. In every row the second `D` uses the first `F` of the step. In `OCDAB` and `ODABC` a second `F` subsequently changes the derivative carried to the next step. Sampling and checkpointing make no force calls.

Each bath runs when the number of completed steps in this run (`run.next_step - 1`) is divisible by its interval. Both baths are due on the first step, including after restart. The bath duration is the table entry even for an interval larger than one. Each due `V` draws one scalar for an isotropic piston, or all nine entries in row order before zeroing forbidden entries for a flexible piston. Isotropic propagation uses the live piston. Flexible propagation continues to use the snapshot from `D` across `V`. In both GROMACS steps a final bath can leave the live piston different from the snapshot. Only the live piston momentum enters the checkpoint.

Before propagation the [solver](../../../../../src/pimd/solver/md/MdSolver.cpp) checks the target cell and the piston and force inputs it uses. Every `control.check_interval` steps and before each sample or checkpoint, it checks both piston arrays and the pressure tensor. It compares the scalar pressure with one third of the tensor trace computed by [`matrix3::trace`](../../../../../src/pimd/core/math/Matrix3.h). Zero disables only the scheduled checks. Each check covers the latest kick, so an earlier pressure record may already have been overwritten.

The solver checks volume, box restrictions and [model geometry](../../../../../src/pimd/core/evaluation/AbstractModel.h) immediately after each `C`, including the final one. GeneralFF, LJ, SG and liquid Ne require the shortest nonzero lattice vector to exceed twice the cutoff. [Flexible water](../model/builtins.md#flexible-water) also allows equality in an orthorhombic cell. A failed geometry or force ends the trajectory through the [group execution path](../runtime.md#evaluation-service). No sample or checkpoint for that step is committed.

## Verification

The [one-bead reference](../../../../../tests/pimd/md/npt_reference.cpp) uses an independent event table, extended-precision series acting on vectors, a polynomial potential with nonsymmetric affine derivative, two different masses and positions crossing periodic faces. It compares every operation for four successive clock phases, all 72 splitting, pressure and cell choices, and eight alias cases. The scaled tolerance is $10^{-12}(1+|x_\mathrm{ref}|)$. Hand calculations check the initial pressure, the first piston kick and isotropic endpoints.

A separate comparison linked the pinned `opendf` one-bead operators to the same two-atom probe. It used `Staging`, `allmodes`, zero spring, the original thermostat, the centered wrap convention and identical random words. The alias comparison called the legacy Cayley half step directly. For the new QR cases the comparison driver added only the stated thermal drift after the legacy upper kick and refreshed its eigensystem. Across 3,568 initial and intermediate states including aliases, with 284,548 values compared, the largest $|x-x_\mathrm{ref}|/(1+|x_\mathrm{ref}|)$ was $3.22\times10^{-13}$. The next random word matched at each observation. These comparisons use diagonalizable probes. The analytic matrix tests cover the defective cases separately.

The [restart test](../../../../../tests/pimd/md/npt_restart.cpp) reads physical arrays independently from a five-step checkpoint. For all 72 choices it compares seven steps from these arrays with seven steps from the file, using either a new or a restored stream. Particle and piston intervals are 2 and 3. Both GROMACS methods also restart after a fourth-step piston bath. The test counts force evaluations and injects a failure in the second step. The [executable regression](../../../../../tests/pimd/md/npt.py) checks changed force fields and integrators, frame imports, cell freezing and all four MPI layouts.

For an extended GeneralFF comparison run these commands from the repository root with a helPME-enabled release build. The first command selects direct Ewald and also works without helPME. The second selects helPME with two threads and a $24\times27\times30$ mesh. Replace `mpiexec -n` with the local launcher and process count flag if necessary.

```sh
python3 tests/pimd/md/npt.py --all-splits ./build/psipimd . 0 mpiexec -n --
python3 tests/pimd/md/npt.py --all-splits ./build/psipimd . 1 mpiexec -n --
```

Each command checks all 72 choices with five trajectories. Five steps run in serial, trajectory and hybrid parallel modes. The serial and hybrid checkpoints then supply independent seven-step runs in serial and calculation-parallel modes. The inputs deliberately specify different seeds while restoring the saved streams. The test compares the fields, final physical state and random words within each backend for each run.

The [ensemble test](../../../../../tests/pimd/md/npt_ensemble.cpp) uses independent endpoints and [analytic moments](../../doc_develop/theory/classical-npt.md#analytic-distribution-checks). Its routine CTest runs 1,024 replicas for `U_Middle` in all cells and `OACDB` in the ideal gas. The [extended comparison](../../doc_proposals/solvers/flexible-sampling.md) covers all nine methods. With 32,768 replicas, 51 of the 648 ideal-gas and cell-shape checks exceeded five analytic standard errors at the coarsest step. All 51 involved upper triangular cells. Both finest grids passed these checks and the additional flexible kinetic checks. Matching the original operators therefore leaves a finite-step sampling error to assess for each system.
