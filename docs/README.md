# PSiQMD documentation

| Start here | What you can find |
| --- | --- |
| [Shared standards](shared/README.md) | Design decisions, coding and review, scientific checks, notation and worked examples |
| [Nonadiabatic dynamics (NAD)](modules/nad/README.md) | Installation, trajectories, models, solver extension points, validation and proposals |
| [Path integral molecular dynamics (PIMD)](modules/pimd/README.md) | Build and start psipimd, compare layout and full input validation, and trace the model, state, update and recovery contracts |
| [PSiQMD module architecture (Chinese)](shared/doc_proposals/psiqmd-pimd-architecture-approved.markdown) | Source tree, executable locations and dependencies of the PIMD libraries |
| [Migration record (Chinese)](shared/doc_proposals/psiqmd-pimd-migration-zh.md) | NAD relocation and MPI restoration, opendf source comparison, PIMD stage 3 results and remaining work |

Use the [project map](../PSiQMD.md) to find source files and tests.

## Documentation maintenance

Give each topic one authoritative page. Keep common rules in `docs/shared/`, shared implementation contracts in `docs/shared/doc_design/` and cross-module proposals in `docs/shared/doc_proposals/`. Keep module-specific interfaces, tests, limits and exceptions in the owning module. The paths below are relative to `docs/modules/<module>/`.

| Page | Location | What to include |
| --- | --- | --- |
| Guide | `doc_guide/` | Prerequisites, commands, inputs, expected output and how to interpret it |
| Example or tutorial | `doc_guide/examples/` or `doc_guide/tutorial/` | A small runnable case, reference data, expected observable and checks alongside the steps. Link examples from the relevant guide. |
| Implementation | `doc_design/`, including `model/` and `solvers/` | Describe supported configurations, interfaces and data flow. Link the source and tests. For models, give quantities, units and dimensions. For solvers, give the entry point, update order and state passed between steps. |
| Theory | `doc_develop/theory/` | Physical question, assumptions, derivation and limits of validity. Link the implementation separately. |
| Procedure | `doc_develop/runbooks/` | Repeatable build, test, diagnostic or profiling steps and expected results |
| Technical note | `doc_develop/notes/` | Reproducible findings. For performance results include the system, inputs, build, comparison and measurement uncertainty. |
| Proposal | `doc_proposals/` under `guides/`, `model/`, `solvers/` or `theory/` | Question, evidence, remaining work and an executable acceptance check |

### Evidence and acceptance

Check implemented behavior against the code and targeted tests. Support scientific claims with assumptions and a derivation or independent reference result. For changes to equations, estimators or ensembles, apply the [scientific checks](shared/scientific-computing.md#independent-checks). If the evidence disagrees, record the supported range and open a proposal for the unresolved question.

A guide proposal identifies the reader, prerequisites and a trial run. A model proposal defines the interface or approximation, its scope and a reference calculation. A solver proposal specifies the proposed propagation or sampling change, assumptions and comparison. A theory proposal gives the proposed derivation and an independent reference or limiting case. After acceptance, document the verified behavior in the design page or guide and link to it from the proposal.

Update the design page in the same change as an interface, default, dependency, algorithm order, parallel behavior, output field, restart contract or validation limit. Include rejected inputs and the state left after failure. Update procedures when their steps change. Formatting edits alone do not require a new description.

### Updating links

- Create a directory with its first topic. Link the page directly from its module or shared index. Write indexes in English.
- A directory needs its own README only when a collection needs separate navigation or a tutorial can run independently. Link that README from the owning index and list its pages there.
- Update the top-level index when a reading route changes. Add a new module with its first design page. Update the project map when a source or test entry point moves.
- Use inline Markdown links with relative paths. For section links that work in both Markdown and Doxygen, use unique headings at levels 2 through 6 with English letters, digits, spaces and hyphens. For example, `## Development procedures` gives `#development-procedures`.

Run `python3 docs/check_docs.py` from the repository root. The [checker](check_docs.py) verifies local links, figures, section anchors and index coverage. CTest runs the same check as `documentation` when tests are enabled. Verify affected commands and rendered pages in a clean checkout with the files intended for publication.

### Working records

Git ignores local review and performance records. Use the ISO week-year and ten-week blocks from `W01-W10` through `W51-W53`. Paths are relative to the owning module.

| Record | Path | Evidence |
| --- | --- | --- |
| Review | `doc_develop/code-review/YYYY/Wxx-Wyy/YYYY-Www.md` | Append the question, evidence, change and test outcome. |
| Performance | `doc_develop/performance/YYYY/Wxx-Wyy/YYYY-MM-DD-topic/REPORT.md` | Record hardware, compiler and options, inputs, repetitions, comparison, metric, spread and limits. |

Preserve the inputs, results and measurement conditions before cleaning up profiler data. Publish lasting findings in a design page, proposal or technical note before citing them elsewhere.
