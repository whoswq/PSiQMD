# PSiQMD project map

Use the [shared standards](docs/shared/README.md) to select the design, coding and scientific checks for a change.

| Task | Entry point | Verification or documentation |
| --- | --- | --- |
| Build the modules | [Top-level CMake](CMakeLists.txt) · [NAD targets](src/nad/CMakeLists.txt) · [PIMD targets](src/pimd/CMakeLists.txt) | [Module layout (Chinese)](docs/shared/doc_proposals/psiqmd-pimd-architecture-approved.markdown) · [Migration and verification (Chinese)](docs/shared/doc_proposals/psiqmd-pimd-migration-zh.md) |
| Add a NAD propagation method | The [solver factory](src/nad/solvers/src/SolverFactory.cpp) selects the method. The [sampling assembly](src/nad/solvers/src/Sampling_Kernel.cpp) builds the initial state and the [fixed-step assembly](src/nad/solvers/src/NAD_Kernel.cpp) orders the updates. | [FMO restart procedure](docs/modules/nad/doc_develop/runbooks/validation.md#fmo-restart) · [Test script](tests/nad/resume_mode/fmo/run.sh) · [Architecture review (Chinese)](docs/modules/nad/doc_develop/notes/dynamics_architecture_review_zh.md) |
| Add a NAD model | Implement the [model interface](src/nad/core/include/psnd/Model.h) and register the input name in the [model factory](src/nad/models/src/ModelFactory.cpp). | [Model inputs](tests/nad/example_parm) · [NAD model design](docs/modules/nad/README.md#models) |
| Change a NAD kernel or tensor | [Kernel lifecycle](src/nad/core/src/Kernel.cpp) · [Scalar types](src/nad/core/include/psnd/Types.h) · [Field shapes](src/nad/core/src/vars_list.cpp) | [Kernel tests](tests/nad/unittest/test_Kernel.cpp) · [NAD checks](docs/modules/nad/doc_develop/runbooks/validation.md) |
| Change NAD trajectory partitioning or random streams | [MPI entry](src/nad/cpprun/psinad_mpi.cpp) · [WORLD reductions](src/nad/cpprun/mpi_guard.cpp) · [Random stream initialization](src/nad/kernels/src/Kernel_Random.cpp) | [Restored behavior and limits](docs/modules/nad/doc_design/overview.md#mpi-and-trajectory-state) · [NAD checks](docs/modules/nad/doc_develop/runbooks/validation.md#kernel-and-mpi-checks) |
| Start PIMD and inspect the input snapshot | [psipimd](src/pimd/cpprun/psipimd.cpp) · [Inputs](src/pimd/core/parameters.cpp) · [Startup and output](src/pimd/core/startup.cpp) | [Startup guide](docs/modules/pimd/doc_guide/startup.md) · [Executable tests](tests/pimd/startup.py) |
| Change PIMD grouping or communication | [MPI lifetime, groups and bead ranges](src/pimd/core/parallel.cpp) · [Collective operations](src/pimd/core/parallel.h) | [Runtime contract](docs/modules/pimd/doc_design/runtime.md) · [Partition tests](tests/pimd/partition.cpp) · [MPI tests](tests/pimd/parallel.cpp) |
| Document a PIMD integrator or ensemble sampler | [Solver design](docs/modules/pimd/README.md#solvers) | [Theory](docs/modules/pimd/README.md#theory) · [Proposals and acceptance criteria](docs/modules/pimd/README.md#proposals) |

The [documentation index](docs/README.md) lists all reading routes. Add source and test entries here as module implementations become available.
