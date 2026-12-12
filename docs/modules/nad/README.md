# Nonadiabatic dynamics (NAD)

NAD follows coupled electronic and nuclear motion. Use the [project map](../../../PSiQMD.md) for source files and tests and the [shared standards](../../shared/README.md) for design, coding and scientific checks.

## User guides

Start with [installation](doc_guide/installation.md) and [run the first FMO trajectory](../../../README.md). Choose a [serial or MPI executable](doc_guide/manual.md#basic-usage) and check the [restored MPI behavior](doc_design/overview.md#mpi-and-trajectory-state) before running multiple ranks. Some examples use earlier commands and parameter names. Use the [fixed-step FMO input](../../../tests/nad/resume_mode/fmo/param_seed.json) for current names.

| Task | Read |
| --- | --- |
| Configure a calculation and interpret output or restart files | [Manual](doc_guide/manual.md), [model inputs](doc_guide/models.md) and [solver settings](doc_guide/solvers.md) |
| Connect an electronic structure program | [Ab initio calculations](doc_guide/abinitio.md) and [QM/MM inputs](doc_guide/qmmm.md) |
| Follow a worked example | [Example topics](doc_guide/examples/examples.md) and [molecular motor dynamics with MNDO](doc_guide/examples/nonadiabatic.md) |
| Work through a tutorial in Chinese | [Model systems](doc_guide/tutorial/tutorial.md) and [quantum chemistry drivers](doc_guide/tutorial/scripts-tutorial.md) |

## Implementation

The [architecture overview](doc_design/overview.md) follows a calculation through the model, solver and kernels. The [API overview](doc_design/api.md) links the [C++ interface outline](doc_design/cpp.md) and [Python examples](doc_design/python.md).

### Models

Check the [model interface](../../../src/nad/core/include/psnd/Model.h) and [factory](../../../src/nad/models/src/ModelFactory.cpp) for the data and input names the executable accepts. The [Python extension example](doc_design/model/dev_models.md) illustrates how a kernel supplies model data.

### Solvers

The [solver guide](doc_design/solvers/dev_solvers.md) identifies the factory, fixed-step propagation sequence and trajectory test. Check [initial sampling](../../../src/nad/solvers/src/Sampling_Kernel.cpp) as well as [propagation](../../../src/nad/solvers/src/NAD_Kernel.cpp) when changing a force or electronic state update.

## Theory

Use the [shared notation](../../shared/symbols.md) for electronic states, basis changes and nuclear variables. Specify the representation of each operator and observable.

## Development procedures

- [NAD validation](doc_develop/runbooks/validation.md) covers targeted kernel and MPI tests, the FMO restart comparison, new physics and kernel timing.
- [Parameter loading](doc_develop/dev_basic.md) and the [developer guide](doc_develop/development.md) sketch the core types. Check the [kernel implementation](../../../src/nad/core/src/Kernel.cpp) for the current hooks.
- For C++ API comments use the [Doxygen template](../../../src/nad/core/include/psnd/doxygen_template.h) and [shared comment rules](../../shared/coding-style.md#comments). Keep local review and measurement evidence in [working records](../../README.md#working-records).

## Technical notes

- The [architecture review](doc_develop/notes/dynamics_architecture_review_zh.md) traces one FMO trajectory and examines extension points and validation results.
- The [SHARC interface log](doc_develop/notes/sharc_interface_dev_log.md) records backend decisions and test outcomes at each stage.

Both notes are in Chinese.

## Proposals

The [SHARC interface plan](doc_proposals/model/sharc_interface_plan.md) describes the adapter, backend requirements and staged validation in Chinese. Compare the planned checks with the outcomes in the [technical notes](#technical-notes).
