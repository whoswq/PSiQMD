# Shared development standards

Use the rows that apply. Find source and tests in the [project map](../../PSiQMD.md) and contracts in [NAD](../modules/nad/README.md#implementation) or [PIMD](../modules/pimd/README.md#implementation).

| Task | Read first | Check next |
| --- | --- | --- |
| Delegate part of a task | [Agent collaboration](agent-collaboration.md) | [File ownership and integration](agent-collaboration.md#file-ownership-and-integration) |
| Add a model, solver or observable | [Design principles](design-principles.md) | [Reference results and limits](scientific-computing.md#independent-checks) |
| Reject an input or handle a failed step | [Scientific fail-fast rules](design-principles.md#scientific-failures) | [Error handling](coding-style.md#error-handling) |
| Change a force or an integrator | [Responsibility boundaries](design-principles.md#responsibility-boundaries) | [Checks by change](scientific-computing.md#checks-by-change) |
| Optimize a calculation | [High-performance design](high-performance.md) · [Setup and hot loops](coding-style.md#setup-and-hot-loops) | [Performance comparisons](scientific-computing.md#performance-comparisons) |
| Declare arrays or views | [Arrays and views](coding-style.md#arrays-and-views) | [Bead distribution and work arrays](code-examples.md#bead-distribution-and-work-arrays) |
| Write a header or class | [Headers and classes](coding-style.md#headers-and-classes) | [PIMD header](code-examples.md#pimd-headers-and-records) · [Bias](code-examples.md#physical-class-definition) · [Writer](code-examples.md#output-views-and-writers) |
| Refactor a numerical function | [Statements and stages](coding-style.md#statements-and-stages) | [Force evaluation](code-examples.md#force-evaluation-stages) |
| Review a callback or repeated operation | [Control flow](coding-style.md#callbacks-and-repeated-operations) | [Sampling and publication](code-examples.md#sampling-and-publication) · [Repeated substeps](code-examples.md#substeps-and-callbacks) |
| Review a patch | [Coding conventions](coding-style.md) · [Comments](coding-style.md#comments) | [Review criteria](coding-style.md#review) |
| Write theory or an estimator | [Symbols and units](symbols.md) | [Scientific computing](scientific-computing.md) |
| Change MPI, random streams, output or restart | [State ownership](design-principles.md#state-ownership) | [Restart and parallel execution](scientific-computing.md#restart-and-parallel-execution) |
| Run or analyze trajectories | [Run evidence](scientific-computing.md#run-evidence) | [Analysis and uncertainty](scientific-computing.md#analysis-and-uncertainty) |

Read [examples](code-examples.md) by section. See [NAD validation](../modules/nad/doc_develop/runbooks/validation.md), [PIMD procedures](../modules/pimd/README.md#development-procedures) and the [documentation policy](../README.md#documentation-maintenance).

## Module layout and build targets

[PSiQMD architecture (Chinese)](doc_design/module-layout-zh.md) covers dependencies, entry points and build outputs.
