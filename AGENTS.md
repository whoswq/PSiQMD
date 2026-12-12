# Working on PSiQMD

Start with the [project map](PSiQMD.md) for source and tests. Before editing code, check the [NAD](docs/modules/nad/README.md#implementation) or [PIMD](docs/modules/pimd/README.md#implementation) index for the relevant contract and its limits. Check implemented behavior against the actual call path and targeted tests.

## Choose the relevant rules

Use the [shared index](docs/shared/README.md) to read only the sections relevant to the task. Open code examples as needed.

- For a new method or refactor, follow the [design principles](docs/shared/design-principles.md). Preserve the requested physics, parallel mode, restart semantics and data definitions. [Fail explicitly](docs/shared/design-principles.md#scientific-failures) if a required path is unavailable.
- For code and [review](docs/shared/coding-style.md#review), apply the [coding conventions](docs/shared/coding-style.md) to the changed code and its comments. Report the location, rule and impact of each finding.
- For an equation, estimator or ensemble, check the [assumptions and independent reference](docs/shared/scientific-computing.md#independent-checks). Use the [shared notation](docs/shared/symbols.md). Record discrepancies and limits in the owning module. Never change a derivation to fit the code.
- For simulations and analysis, check [restart and parallel execution](docs/shared/scientific-computing.md#restart-and-parallel-execution) and [data and uncertainty](docs/shared/scientific-computing.md#analysis-and-uncertainty). Use the established analysis tools and error method. Report any gap before proposing an alternative.

Update affected contracts and tests with the change. Follow the [documentation policy](docs/README.md#documentation-maintenance) for ownership, acceptance, indexes and working records. Maintain shared rules once in `docs/shared/`. Link new pages from their owning index and run `python3 docs/check_docs.py`.

## When to delegate

Handle routine fixes, documentation and explanations alone. Delegate for independent scientific checks, complex implementation, run analysis or requested review. Seek independent review for changes to MPI, random streams, restart or output semantics. Only when delegating, read the [collaboration guide](docs/shared/agent-collaboration.md) and assign disjoint files. Use one specialist when possible, at most two by default. Subagents never delegate.
