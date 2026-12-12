# Path integral molecular dynamics (PIMD)

The `psipimd` executable prepares a parallel run and reports its layout. For an [opendf input](doc_guide/startup.md#check-an-opendf-input), it preserves the scientific fields and stops before constructing a model or solver.

## User guides

Follow the [startup guide](doc_guide/startup.md) to build and install `psipimd`, run a minimal input, and inspect the snapshot and log.

## Implementation

The [runtime contract](doc_design/runtime.md) describes input validation, MPI ownership, trajectory batches, bead partitions and failure handling. See the [project map](../../../PSiQMD.md) for source and test entry points and the [shared standards](../../shared/README.md) for scientific checks.

### Models

Specify which coordinates the model receives and which energies, forces and derivatives it supplies. Give units, dimensions and supported configurations, including how quantities are indexed by bead where applicable.

### Solvers

Give the propagation or sampling sequence, the state carried between steps and the tests for each supported scheme. Distinguish physical and spring contributions when describing ring-polymer dynamics.

## Theory

Use the [shared notation](../../shared/symbols.md) for beads, modes, masses and pressure. Specify the target ensemble, the path measure and the normalization of each estimator.

## Development procedures

Apply the [independent checks](../../shared/scientific-computing.md#independent-checks) to the proposed measure.

- Where a classical single-bead limit exists, compare with a matching classical reference.
- Vary the time step and bead count separately at fixed physical conditions.
- Check estimator normalization, coordinate transformations and the physical and spring contributions separately. For pressure control, check how the cell enters the calculation.

Keep local review and measurement evidence in [working records](../../README.md#working-records).

## Proposals

See the [PSiQMD module architecture (Chinese)](../../shared/doc_proposals/psiqmd-pimd-architecture-approved.markdown) for the four PIMD directories and the [migration plan (Chinese)](../../shared/doc_proposals/psiqmd-pimd-migration-zh.md) for the source comparison, acceptance results and next steps on state, random streams, HDF5 and restart.

Record the proposed input, reference result, tolerance and convergence test with the [acceptance criteria](../../README.md#evidence-and-acceptance). Link the verified cases from the implementation page as they become available.
