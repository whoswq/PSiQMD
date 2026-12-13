# Design principles

Begin with the quantity the user wants to calculate. Identify the physical model, the distribution or initial state, the propagation or sampling rule, and how a saved value becomes the reported observable. Determine which of these the change is meant to affect.

## Scientific choices

Preserve the user's Hamiltonian, potential energy surface, force field, representation, integrator, ensemble, estimator and parameters. Preserve the requested parallel layout, random stream, restart mode and data interpretation as well. Reuse decisions already supplied. Resolve only missing choices that affect the result or the work authorized.

For a new method, specify its inputs, assumptions, limiting cases, supported combinations and an [independent numerical check](scientific-computing.md#independent-checks) before relying on it. Give changed physics an explicit selection. Keep other defaults and existing input meanings stable. For a refactor, capture a baseline with the same inputs and state and test equivalence after the change.

## Responsibility boundaries

Trace a small case from the input name through registration, setup, computation, recording and analysis. Change the component that owns the operation.

| Responsibility | Design decision |
| --- | --- |
| Input and registration | Resolve the effective options and units once. Keep factory names, build conditions, capability checks and tests consistent. Test construction through the real input path. |
| Model or force field | Define the physical quantity at a specified configuration. Identify the basis, derivative sign, units, boundary conditions and which outputs the model can supply. |
| Propagation and sampling | Compose named operations. Expose the order, substep coefficients, evaluation points, acceptance decision and any refresh of dependent quantities. |
| Estimation and recording | Distinguish the state used to propagate from the physical quantity measured. Specify when sampling occurs, which axes are reduced and how weights and normalization enter the result. |
| Execution and storage | Keep resource management, parallel distribution, restart and output separate from the numerical definition. Give each piece of mutable state one owner. |

Keep dependencies directed from the solver to reusable numerical components. A common kernel should be usable without importing a particular ensemble or trajectory driver. Keep ensemble-specific choices in the assembly. A writer receives computed results and must not trigger a force evaluation, an estimator update or a random draw.

Reuse a kernel when its physical meaning, layout and update order agree across callers. Keep differences in a named policy or a small adapter at the boundary. Check that composing components preserves the full operation, including initial evaluation and the last recorded frame.

## Numerical kernels

Use the [high-performance design principles](high-performance.md) to place validation, establish aliasing guarantees and compare generated code with a hand-written pointer loop.

## State ownership

For every shared field, identify its producer, consumers, storage owner and lifetime. Define initialization, updates, invalidation, restore and disposal. Distinguish immutable configuration, accepted state, trial state, derived caches, scratch space and output. A borrowed view must not outlive its storage.

Specify what happens to coordinates, momenta, electronic or auxiliary state, gradients, virials, bias statistics, caches, counters and random streams on acceptance, rejection, retry and restart, as applicable. Commit coupled updates together. Advance valid output counts only after the corresponding writes succeed.

On recovery, restore each quantity at the stage the method requires. Recompute only quantities that can be reconstructed from the saved state. A force cached at a splitting substep can differ from a force evaluated at the final coordinates.

## Scientific failures

1. Reject an unsupported combination at the earliest point where it can be identified. Name the missing capability or incompatible value and the requested operation. A required surface, derivative, acceptance rule or estimator must be available.
2. An explicitly optional move may be disabled with a clear warning only if the remaining method still fulfills the requested scientific contract. Otherwise stop the affected calculation. A fallback requires the same physical result and estimator, with its equivalence and limits explicit in code, tests and documentation.
3. On failure, keep the last valid state intact or mark the calculation failed and prevent its reuse. Never leave partially updated state or publish plausible samples, completed trajectories or restart files from failed work. Test both the diagnostic and the state left behind.

Keep expected physical rejection distinct from a computation error. A rejected trial follows the method's rejection rule. A missing energy or an undefined acceptance probability cannot be counted as an ordinary rejection. See [error handling](coding-style.md#error-handling).
