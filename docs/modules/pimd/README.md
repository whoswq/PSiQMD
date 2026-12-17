# Path integral molecular dynamics (PIMD)

The `psipimd` executable runs classical MD and closed-path PIMD for isolated molecules, analytic potentials, periodic fluids, GeneralFF systems and optional external potentials. With a [legacy opendf input](doc_guide/startup.md#check-an-opendf-input), the executable checks the parallel layout and writes a snapshot and log.

The [opendf migration status (Chinese)](doc_design/migration-zh.md) lists runnable calculations, library interfaces, validation results and remaining work.

## User guides

Use the [PIMD guide](doc_guide/pimd.md) to run [NVT water](doc_guide/examples/water-pimd.json) and [NPT liquid water](doc_guide/examples/qspcfw-pimd-npt.json), choose a representation and read PPI fields.

Follow the [umbrella sampling guide](doc_guide/umbrella.md) to run a single NH₃ window, restart adjacent windows and obtain a potential of mean force (PMF).

Use the [classical MD guide](doc_guide/md.md) to run the [water example](doc_guide/examples/water-md.json), select NVE, NVT or [periodic NPT](doc_guide/md.md#run-at-constant-pressure) and start a new simulation from a checkpoint.

The [built-in potential guide](doc_guide/builtins.md) maps opendf inputs to structured examples for liquid Ne, LJ, SG, flexible water and analytic potentials.

Use the [external potential guide](doc_guide/external.md) to build each backend, batch a [PyTorch force field](doc_guide/examples/python/torch-pimd.json) or run [OpenMM](doc_guide/examples/python/openmm-md.json).

Follow the [startup guide](doc_guide/startup.md) to build and install `psipimd`, run a minimal input, and inspect the snapshot and log.

## Implementation

The [MD file contract](doc_design/md-files.md) describes HDF5 fields, checkpoint publication and import.

- The [design principles (Chinese)](doc_design/architecture-zh.md) describe the seven core directories, where to put new physics, which state each method owns and how to keep scheduling independent of the update rule.
- The [interface contracts (Chinese)](doc_design/contracts-zh.md) cover input, state ownership, execution, parallel evaluation and recovery.
- The [physical units and isotope masses guide](doc_design/units.md) describes the conversion scales, element tables and numerical checks.
- The [input interfaces](../../../src/pimd/core/io/input.h) share JSON parsing and layout checks. Use `parse_layout` for startup. The [solver factory](../../../src/pimd/solver/SolverFactory.cpp) creates a concrete solver. The [model factory](../../../src/pimd/model/ModelFactory.cpp) creates a rank-local model. The [input and output contract](doc_design/runtime.md#input-and-output) explains which inputs each accepts.
- The [runtime contract](doc_design/runtime.md) covers executable startup, MPI ownership, trajectory groups, bead evaluation and the [test command](doc_design/runtime.md#failure-handling-and-checks).

See the [module layout and build targets (Chinese)](../../shared/doc_design/module-layout-zh.md) for dependencies, the [project map](../../../PSiQMD.md) for source and test entry points, and the [shared standards](../../shared/README.md) for scientific checks.

### Models

The [model interface](../../../src/pimd/core/evaluation/AbstractModel.h) supplies energy and requested derivatives for a single configuration or a local batch. The [Evaluation](../../../src/pimd/core/evaluation/Evaluation.h) binds the model to a set of configurations. A model must specify units, sign, supported geometries and output capabilities. The [small-molecule contract](doc_design/model/smallmol.md) gives atom order, derivative conventions and comparison limits.

The [built-in model contract](doc_design/model/builtins.md) describes pair potentials, flexible water, hard-cutoff pressure, analytic models and two-cell LJ derivatives.

The [GeneralFF contract](doc_design/model/generalff.md) covers AMBER and GROMACS input, direct Ewald, optional helPME and the affine virial. The [OpenMM comparison](doc_design/model/generalff-openmm.md) separates force-field and trajectory errors in five periodic systems. Try the [periodic NVE](doc_guide/examples/generalff-nve.json), [periodic NVT](doc_guide/examples/generalff-nvt.json) and [periodic NPT](doc_guide/examples/generalff-npt.json) examples from the [MD guide](doc_guide/md.md#run-a-periodic-system).

The [MBX](doc_design/model/mbx.md) and [PACE](doc_design/model/pace.md) contracts cover the native libraries and pressure derivatives. The [Python and PyOpenMM contract](doc_design/model/python.md) defines the callback arrays and fixed-cell OpenMM bridge. The [QM contract](doc_design/model/qm.md) defines the single-state file protocol and workspaces.

### Solvers

The [closed-path solver and v5 files](doc_design/solvers/pathintegral.md) cover NVT, NPT, pressure stages, high-order actions, PPI measurements and momentum conversion at import.

[Scalar collective variables](doc_design/solvers/cv.md) supply coordinates and derivatives to the [harmonic umbrella](doc_design/solvers/umbrella.md). The [free energy analysis](doc_design/umbrella-analysis.md) covers MBAR, WHAM, PPI corrections and uncertainty.

The [classical MD contract](doc_design/solvers/md.md) covers velocity Verlet, BAOAB, OBABO, kinetic energy and harmonic checks. The [NPT contract](doc_design/solvers/npt.md) describes cell choices, the nine splitting sequences and the force and pressure stages carried between steps.

[MdSolver](../../../src/pimd/solver/md/MdSolver.h) owns the [parameters and trajectory](../../../src/pimd/solver/md/MdSolverState.h). [Preparation](../../../src/pimd/solver/md/MdSolverState.cpp) checks the settings and constructs the baths. The [fixed-cell](../../../src/pimd/solver/md/MdNvtIntegrator.h) and [NPT](../../../src/pimd/solver/md/MdNptIntegrator.h) integrators implement Cartesian substeps. MD and PIMD share the [NVT](../../../src/pimd/solver/integrator/NvtSplitting.h) and [NPT](../../../src/pimd/solver/integrator/NptSplitting.h) sequences that order substeps and force evaluations. [AbstractSolver](../../../src/pimd/core/control/AbstractSolver.h) uses the [schedule](../../../src/pimd/core/control/Schedule.h) to coordinate checks, sampling, exchange and checkpoints. New methods need independent checks of update order, retained state and physical and spring contributions.

## Theory

The [path measure and estimators](doc_develop/theory/pathintegral.md) give the spring normalization, pressure corrections and finite differences used in closed-path sampling.

The [classical NPT derivation](doc_develop/theory/classical-npt.md) gives the pressure drives, the two upper triangular measures and analytic distribution tests.

Use the [shared notation](../../shared/symbols.md) for beads, modes, masses and pressure. Specify the target ensemble, the path measure and the normalization of each estimator.

## Development procedures

Apply the [independent checks](../../shared/scientific-computing.md#independent-checks) to the proposed measure.

- Where a classical single-bead limit exists, compare with a matching classical reference.
- Vary the time step and bead count separately at fixed physical conditions.
- Check estimator normalization, coordinate transformations and the physical and spring contributions separately. For pressure control, check how the cell enters the calculation.

Keep local review and measurement evidence in [working records](../../README.md#working-records).

## Proposals

The [flexible-cell sampling investigation](doc_proposals/solvers/flexible-sampling.md) documents finite-step deviations in the flexible-cell test and how to reproduce them.

The [NH₃ exchange investigation](doc_proposals/model/nh3-exchange.md) records a permutation discrepancy in the original fit.

Record the proposed input, reference result, tolerance and convergence test with the [acceptance criteria](../../README.md#evidence-and-acceptance). Link the verified cases from the implementation page as they become available.
