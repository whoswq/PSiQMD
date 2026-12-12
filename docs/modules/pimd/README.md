# Path integral molecular dynamics (PIMD)

Classical molecular dynamics, ring-polymer propagation, and ensemble sampling.

This module currently describes how to specify and validate proposed methods. It has no published implementation pages or runnable guides yet. Use the [shared standards](../../shared/README.md) for design, coding and scientific checks.

## Implementation

Link each verified method here and add its source and test entry points to the [project map](../../../PSiQMD.md). Follow the [documentation policy](../../README.md#documentation-maintenance) for page locations and acceptance.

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

See the [approved PSiQMD architecture (Chinese)](../../shared/doc_proposals/psiqmd-pimd-architecture-approved.markdown) for the target module structure and the [PIMD migration guide (Chinese)](../../shared/doc_proposals/psiqmd-pimd-migration-zh.md) for the proposed `psipimd` startup sequence, MPI layouts, test cases and progress.

Record the proposed input, reference result, tolerance and convergence test with the [acceptance criteria](../../README.md#evidence-and-acceptance). Link the verified cases from the implementation page as they become available.
