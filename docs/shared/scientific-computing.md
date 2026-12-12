# Scientific computing and validation

State the observable and its units, the system and ensemble or initial distribution, and the comparison that would reveal an error. Registration identifies an entry point. A short run exercises one configuration. A regression tests a specific behavior. A scientific claim also needs a justified reference and a stated range of validity.

## Independent checks

1. **Define the calculation.** Give the Hamiltonian or action, coordinates and basis, measure, boundary conditions and relevant constraints. Separate physical parameters from sampling masses, biases and numerical settings. Define the estimator, averaging axes, weights, sign conventions and units with the [shared symbols](symbols.md).
2. **Derive the prediction.** Show how the assumptions lead to the update or observable. Identify exact identities, approximations, limiting cases, convergence order and stability conditions where applicable. Label empirical observations and unverified assumptions.
3. **Choose a reference before comparing.** For an equation, estimator or ensemble change, use an analytic result, a hand-computed small case, an independent implementation or a published value under matching assumptions. Trace the origin of the expected value. Two paths using the same production helper can share the same error.
4. **Specify acceptance.** Fix inputs, precision and justified absolute and relative tolerances or a statistical criterion. Record the reference, observed value, deviation and pass condition. Separate roundoff, discretization, finite-size effects and sampling uncertainty. Investigate a miss before changing a tolerance or regenerating expected values.
5. **Resolve discrepancies.** Recheck the derivation, effective input, implementation and reference separately. Preserve the smallest reproducer. Record the verified range in the owning design page and the unresolved question with an executable check in a [proposal](../README.md#evidence-and-acceptance).

## Checks by change

Use the rows affected by the change. Start at the first quantity that could differ and then exercise its consumers.

| Change | Direct check | Wider check |
| --- | --- | --- |
| Potential, force or derivative | Compare a fixed geometry against a reference. Where differentiable, compare analytic derivatives with energy differences at several displacements. | Check sign at the momentum update, units, component ordering, boundary cases and each requested output separately. |
| Integrator or representation | Work through one step, including evaluation points, coefficients and basis changes. | Refine the time step at fixed physical time. Check only invariants the method actually preserves and exercise the physical regime of interest. |
| Ensemble or Monte Carlo move | Write the target measure and proposal probabilities, including Jacobians and bias factors. Verify the appropriate balance or invariance condition. | Force acceptance and rejection. Test recovery and compare sampled moments with a solvable case using uncertainties. |
| Estimator or reduction | Independently reduce a small set of saved components, including nonuniform weights if supported. | Check normalization, sampling time, output axes, incomplete data and agreement between execution layouts. |
| Bug fix or optimization | Reproduce the failure or capture a numerical baseline before editing. | Run the same case and relevant regressions after the change, including rejected inputs and state after failure. |

Use the [NAD validation guide](../modules/nad/doc_develop/runbooks/validation.md) and [PIMD procedures](../modules/pimd/README.md#development-procedures) for module-specific cases.

## Restart and parallel execution

- Distinguish continuation of one trajectory from a new sample initialized from saved coordinates. For continuation, check the required physical and auxiliary state, random generator and cached draws, time grid, output history and counters. Define which fields can be recomputed. Reject incompatible or incomplete state before committing an update.
- Compare continuous and split runs from identical initial conditions. Check the join for duplicate or missing frames, then the subsequent state and observables. For stochastic replay, check events and random streams when replay is promised. State explicitly when only distributional agreement is expected.
- Specify the communicator, participants, collective order, root-only work, thread ownership, reductions and failure propagation. Keep trajectory identity independent of rank for trajectory partitioning. Test uneven partitions, idle ranks where supported and an error on one participant. Compare local values, global weights and results against the serial reference.
- On a rejected step or failed operation, verify the [state contract](design-principles.md#state-ownership), including cache validity and any intentional random draws. A retry must start from the correct accepted state.

## Run evidence

Record the effective parameters, input and restart paths, random seed or state source, executable and build options, working directory, command, parallel layout, output paths and results. Git tracks file revisions. Compare the actual scientific fields for compatibility. Do not add file digests, fingerprints, hash chains or sealing manifests.

Use separate output directories. Keep raw results, original inputs and checkpoints read-only during analysis. Verify the expected trajectory IDs, valid samples, time grid and terminal step, units, field meanings, dimensions and finite values. Check for truncation, gaps, duplicated frames and failed trajectories even when the process exited successfully. Apply equilibration cuts and strides within each trajectory's valid range.

When diagnosing a failure, capture the first error, exit status, trajectory, step and rank. Shorten a copy of the case while preserving the failing settings. Vary one condition at a time. Report the commands actually run, skipped tests and remaining limits.

## Analysis and uncertainty

Use the owning module's established analysis tools and default statistical error method where available. Limit routine custom scripts to aggregation and plotting. If an estimator, reader or error method is missing, describe the gap and its effect before proposing an extension. Implement a different statistical method only when requested or when that method is the subject of the work. Keep independent test calculations separate from production analysis.

- Define the sampling unit, output stride and physical time scale. For equilibrium data, justify equilibration removal and check stationarity, drift and convergence with sample length. For nonequilibrium dynamics, preserve time since preparation and compare independent trajectories at matched times.
- Account for correlations within a trajectory. Estimate correlations without creating pairs across trajectory boundaries. Give the lag in samples and the corresponding physical time using the saved-frame interval. Use independent replicas or blocks appropriate to the correlation scale. Check sensitivity to window or block length. Do not count beads in one path or duplicate samples as independent trajectories.
- For reweighting, check overlap and weight concentration separately from time correlations. Preserve whole path frames and trajectory boundaries in resampling. Recompute nonlinear estimates and fitted weights in each replicate when required by the method.
- Report the estimate and units, error definition, confidence level where relevant, retained sample counts, effective sample size where justified, convergence diagnostics and limitations. Distinguish pointwise intervals from simultaneous bands. Report inadequate sampling explicitly.

## Performance comparisons

Verify numerical equivalence over the claimed range before comparing speed. Use a representative short case and keep model, solver, restart source, precision, compiler flags, hardware, thread counts and rank placement fixed except for the factor under study. Separate setup, computation, communication and I/O costs.

Measure repeated runs and report the metric, spread and conditions. Locate the hotspot before attributing it to compute, vectorization, memory or communication. Use counters where needed. Compare timings with like instrumentation. Preserve reproducible inputs and results according to the [working record policy](../README.md#working-records).
