# Shared development standards

These rules apply to project-owned code and scientific work in both modules. Choose the row that matches the change. Use the [project map](../../PSiQMD.md) to locate source and tests. See the [NAD](../modules/nad/README.md#implementation) and [PIMD](../modules/pimd/README.md#implementation) indexes for module-specific contracts and limits.

| Task | Read first | Check next |
| --- | --- | --- |
| Delegate part of a task | [Agent collaboration](agent-collaboration.md) | [File ownership and integration](agent-collaboration.md#file-ownership-and-integration) |
| Add a model, solver or observable | [Design principles](design-principles.md) | [Reference results and limits](scientific-computing.md#independent-checks) |
| Reject an input or handle a failed step | [Scientific fail-fast rules](design-principles.md#scientific-failures) | [Error handling](coding-style.md#error-handling) |
| Change a force or an integrator | [Responsibility boundaries](design-principles.md#responsibility-boundaries) | [Checks by change](scientific-computing.md#checks-by-change) |
| Optimize a calculation | [High-performance design](high-performance.md) · [Setup and hot loops](coding-style.md#setup-and-hot-loops) | [Performance comparisons](scientific-computing.md#performance-comparisons) |
| Declare data or an interface | [Arrays and views](coding-style.md#arrays-and-views) | [Headers and classes](coding-style.md#headers-and-classes) |
| Refactor a function or review a patch | [Control flow](coding-style.md#control-flow) | [Comments](coding-style.md#comments) and [review criteria](coding-style.md#review) |
| Write theory or an estimator | [Symbols and units](symbols.md) | [Scientific computing](scientific-computing.md) |
| Change MPI, random streams, output or restart | [State ownership](design-principles.md#state-ownership) | [Restart and parallel execution](scientific-computing.md#restart-and-parallel-execution) |
| Run or analyze trajectories | [Run evidence](scientific-computing.md#run-evidence) | [Analysis and uncertainty](scientific-computing.md#analysis-and-uncertainty) |

Open [code examples](code-examples.md) only for the convention under review. For module-specific checks use the [NAD validation guide](../modules/nad/doc_develop/runbooks/validation.md) or [PIMD procedures](../modules/pimd/README.md#development-procedures). Follow the [documentation policy](../README.md#documentation-maintenance) when publishing results or changing a contract.

## Cross-module proposals

- The [PSiQMD module architecture (Chinese)](doc_proposals/psiqmd-pimd-architecture-approved.markdown) describes the source tree, module dependencies, entry points and build outputs.
- The [migration record (Chinese)](doc_proposals/psiqmd-pimd-migration-zh.md) covers the NAD move and MPI restoration, maps opendf code to the PIMD interfaces and records the tests and limits of each stage.
