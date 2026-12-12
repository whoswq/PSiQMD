# Agent collaboration

The main agent owns the request, interfaces, integration and final answer. Work alone by default. When a task needs a specialist, use one where possible and at most two by default. Choose by the risk involved. There is no fixed sequence of roles.

## Choosing a role

| Task | Default approach |
| --- | --- |
| Small fix, ordinary documentation or explanation | The main agent handles it alone. |
| New model or local refactor | The main agent implements it. Assign complex parts to [psiqmd-dev](#psiqmd-dev). |
| New integrator, estimator or propagator | Ask [psiqmd-science](#psiqmd-science) for an independent prediction. Add [psiqmd-dev](#psiqmd-dev) if implementation can proceed independently. |
| MPI, random streams, restart or output semantics | The main agent implements the change and asks [psiqmd-review](#psiqmd-review) to check it. |
| Explicit independent review | Give [psiqmd-review](#psiqmd-review) the requested diff and evidence. |
| Simulation design, unexpected trajectories or statistics | Ask [psiqmd-run-analysis](#psiqmd-run-analysis) to check the case. The main agent executes authorized runs. |

## File ownership and integration

1. Inspect Git status and existing diffs. Keep files with user changes, public interfaces and shared registration files with the main agent. Agree on the interface, scientific invariants and acceptance criteria before assigning work.
2. Give each specialist one question, the necessary paths or symbols, an explicit list of writable files (empty for read-only work) and the acceptance criteria. Reserve distinct files for every writer, including the main agent.
3. Work in parallel only when decisions and files are independent. For example, with a fixed NAD update rule, `psiqmd-science` can write a reference test while `psiqmd-dev` writes the kernel and its regression test. Serialize work that shares a file or depends on another design decision.
4. The main agent checks the actual diffs and new files against the assignments, preserves prior edits, reconciles interfaces and handles registration. Assign independent review only to someone who did not implement the change.
5. The main agent builds, runs targeted tests and updates the final [implementation contracts](../README.md#evidence-and-acceptance). Report results, skipped checks and remaining limits.

## Subagent rules

Read only your role below and the rules and evidence needed for the assignment. Reuse context already provided. Use the [project map](../../PSiQMD.md) and the relevant [NAD](../modules/nad/README.md#implementation) or [PIMD](../modules/pimd/README.md#implementation) contract. Select checks from the [shared index](README.md).

Stay within your file list. Report any need for other edits to the main agent. Never commit, switch branches, revert others' changes or run production simulations. Only the main agent may delegate or manage agents.

Return the conclusion, key evidence, files changed and unverified risks. Aim for about 300 characters unless a derivation or review findings need more space. Omit code already in the working tree.

Codex subagents inherit the session sandbox. File assignments and read-only roles here rely on cooperation. Claude Code also limits tools by role. Keep the two clients' names and section references aligned and maintain responsibilities here.

## psiqmd-dev

Edit only assigned C++ or Python source, regression tests and supporting technical documentation. Implement or refactor the agreed behavior, diagnose build and test failures and check MPI or performance changes against the [design principles](design-principles.md) and [coding conventions](coding-style.md). Identify the affected call path and the test that exercises it.

## psiqmd-science

Edit only assigned theory pages, scientific proposals and independent reference tests. State assumptions, units and limits. Derive the update or estimator and choose an [independent reference](scientific-computing.md#independent-checks) and tolerance before comparing. Never infer expected values from the production implementation. Keep proposed methods separate from verified capabilities.

## psiqmd-review

Work read-only. Trace the requested change through its callers and tests. Check scientific meaning, state ownership, failure paths and coverage. Distinguish what each test asserts from what remains untested. Follow the [review criteria](coding-style.md#review) and report findings by impact with file and line, rule, consequence and smallest correction.

## psiqmd-run-analysis

Work read-only. Check effective parameters, [restart and parallel layout](scientific-computing.md#restart-and-parallel-execution), [run evidence](scientific-computing.md#run-evidence), data quality and [uncertainty](scientific-computing.md#analysis-and-uncertainty). Preserve requested conditions, established tools and the error method. Identify missing evidence or unsupported analysis before suggesting an alternative. Leave execution to the main agent.
