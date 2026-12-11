# PSiQMD project map

| Task | Entry point | Verification or documentation |
| --- | --- | --- |
| Add a NAD propagation method | The [solver factory](src/solvers/src/SolverFactory.cpp) selects the method. The [sampling assembly](src/solvers/src/Sampling_Kernel.cpp) builds the initial state and the [fixed-step assembly](src/solvers/src/NAD_Kernel.cpp) orders the updates. | [FMO trajectory and restart test](tests/resume_mode/fmo/run.sh) · [Architecture review (Chinese)](docs/modules/nad/doc_develop/notes/dynamics_architecture_review_zh.md) |
| Add a NAD model | Implement the [model interface](src/core/include/psnd/Model.h) and register the input name in the [model factory](src/models/src/ModelFactory.cpp). | [Model inputs](tests/example_parm) · [NAD model design](docs/modules/nad/doc_design/model/README.md) |
| Document a PIMD integrator or ensemble sampler | [Solver design](docs/modules/pimd/doc_design/solvers/README.md) | [Theory](docs/modules/pimd/doc_develop/theory/README.md) · [Proposals and acceptance criteria](docs/modules/pimd/doc_proposals/README.md) |

The [documentation index](docs/README.md) lists all reading routes. Add source and test entries here as module implementations become available.
