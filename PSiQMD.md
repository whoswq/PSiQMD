# PSiQMD project map

Use the [shared standards](docs/shared/README.md) to select the design, coding and scientific checks for a change.

| Task | Entry point | Verification or documentation |
| --- | --- | --- |
| Plan the NAD and PIMD directory changes | [PSiQMD module layout and build outputs (Chinese)](docs/shared/doc_proposals/psiqmd-pimd-architecture-approved.markdown) | [NAD MPI restoration, PIMD migration and verification (Chinese)](docs/shared/doc_proposals/psiqmd-pimd-migration-zh.md) |
| Add a NAD propagation method | The [solver factory](src/solvers/src/SolverFactory.cpp) selects the method. The [sampling assembly](src/solvers/src/Sampling_Kernel.cpp) builds the initial state and the [fixed-step assembly](src/solvers/src/NAD_Kernel.cpp) orders the updates. | [FMO restart procedure](docs/modules/nad/doc_develop/runbooks/validation.md#fmo-restart) · [Test script](tests/resume_mode/fmo/run.sh) · [Architecture review (Chinese)](docs/modules/nad/doc_develop/notes/dynamics_architecture_review_zh.md) |
| Add a NAD model | Implement the [model interface](src/core/include/psnd/Model.h) and register the input name in the [model factory](src/models/src/ModelFactory.cpp). | [Model inputs](tests/example_parm) · [NAD model design](docs/modules/nad/README.md#models) |
| Change a NAD kernel or tensor | [Kernel lifecycle](src/core/src/Kernel.cpp) · [Scalar types](src/core/include/psnd/Types.h) · [Field shapes](src/core/src/vars_list.cpp) | [Kernel tests](tests/unittest/test_Kernel.cpp) · [NAD checks](docs/modules/nad/doc_develop/runbooks/validation.md) |
| Change NAD trajectory partitioning or random streams | [MPI entry](src/cpprun/psinad_mpi.cpp) · [Worker groups and reductions](src/cpprun/mpi_guard.cpp) · [Trajectory seeds](src/kernels/src/Kernel_Random.cpp) | [Serial and MPI comparison](tests/mpi_trajectories.py) · [Test registration](tests/CMakeLists.txt) |
| Document a PIMD integrator or ensemble sampler | [Solver design](docs/modules/pimd/README.md#solvers) | [Theory](docs/modules/pimd/README.md#theory) · [Proposals and acceptance criteria](docs/modules/pimd/README.md#proposals) |

The [documentation index](docs/README.md) lists all reading routes. Add source and test entries here as module implementations become available.
