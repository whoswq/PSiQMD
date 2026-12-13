# Path integral molecular dynamics (PIMD)

The `psipimd` executable runs classical MD for six isolated molecules or checks a parallel layout. Ring-polymer dynamics remains pending. For an [opendf input](doc_guide/startup.md#check-an-opendf-input), it preserves the scientific fields and stops before constructing a model or solver.

## User guides

Use the [classical MD guide](doc_guide/md.md) to run the [water example](doc_guide/examples/water-md.json), select NVE or NVT and resume from a checkpoint.

Follow the [startup guide](doc_guide/startup.md) to build and install `psipimd`, run a minimal input, and inspect the snapshot and log.

## Implementation

The [MD file contract](doc_design/md-files.md) describes HDF5 fields, checkpoint publication and import.

- The [design principles (Chinese)](doc_design/architecture-zh.md) describe the seven core directories, where to put new physics, which state each method owns and how to keep scheduling independent of the update rule.
- The [stage 3 contracts and tests (Chinese)](doc_design/contracts-zh.md) map stages 3.1 through 3.7 to code, acceptance tests and remaining limits. The stage 3 cases use test doubles to exercise execution and in-memory restart.
- The [input interfaces](../../../src/pimd/core/io/input.h) share JSON parsing and layout checks. Use `parse_layout` for startup. The [solver registry](../../../src/pimd/solver/registry.cpp) selects the method reader. The [model registry](../../../src/pimd/model/registry.cpp) selects the potential and its parameter reader. The [input and output contract](doc_design/runtime.md#input-and-output) explains which inputs each accepts.
- The [runtime contract](doc_design/runtime.md) covers executable startup, MPI ownership, trajectory groups, bead evaluation and the [test command](doc_design/runtime.md#failure-handling-and-checks).

See the [project map](../../../PSiQMD.md) for source and test entry points and the [shared standards](../../shared/README.md) for scientific checks.

### Models

The [single-configuration binding](../../../src/pimd/core/evaluation/potential.h) supplies energy and requested derivatives. The [evaluator](../../../src/pimd/core/evaluation/local.h) schedules configurations. A model must specify units, sign, supported geometries and output capabilities. The [small-molecule contract](doc_design/model/smallmol.md) gives atom order, derivative conventions and comparison limits.

### Solvers

The [classical MD contract](doc_design/solvers/md.md) covers velocity Verlet, BAOAB, kinetic energy and harmonic checks.

A [complete update](../../../src/pimd/core/control/update.h) controls its internal stages and evaluation points. The [schedule](../../../src/pimd/core/control/schedule.h) defines the time grid. The [trajectory controller](../../../src/pimd/core/control/trajectory.h) schedules checks, sampling, exchange and checkpoints. New methods need their own validation of update order, carried state and the physical and spring contributions.

## Theory

Use the [shared notation](../../shared/symbols.md) for beads, modes, masses and pressure. Specify the target ensemble, the path measure and the normalization of each estimator.

## Development procedures

Apply the [independent checks](../../shared/scientific-computing.md#independent-checks) to the proposed measure.

- Where a classical single-bead limit exists, compare with a matching classical reference.
- Vary the time step and bead count separately at fixed physical conditions.
- Check estimator normalization, coordinate transformations and the physical and spring contributions separately. For pressure control, check how the cell enters the calculation.

Keep local review and measurement evidence in [working records](../../README.md#working-records).

## Proposals

The [NH₃ exchange investigation](doc_proposals/model/nh3-exchange.md) records a permutation discrepancy in the original fit.

The [approved stage 3 plan (Chinese, original text)](doc_proposals/solvers/stage-3-approved-zh.md) preserves the decisions, proposed interfaces and future examples for comparison with the implementation.

See the [PSiQMD module architecture (Chinese)](../../shared/doc_proposals/psiqmd-pimd-architecture-approved.markdown) for the source tree and build targets. The [migration record (Chinese)](../../shared/doc_proposals/psiqmd-pimd-migration-zh.md) tracks the opendf source comparison, acceptance results and remaining work on path integrals.

Record the proposed input, reference result, tolerance and convergence test with the [acceptance criteria](../../README.md#evidence-and-acceptance). Link the verified cases from the implementation page as they become available.
