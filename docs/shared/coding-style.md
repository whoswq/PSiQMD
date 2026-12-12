# Coding and review conventions

Apply these rules to the project-owned C++ and Python you change. Follow the surrounding module for naming and comment language. Use the repository [.clang-format](../../.clang-format) for C++ layout. Leave generated and third-party code under its own conventions.

## Error handling

Apply the [scientific failure rules](design-principles.md#scientific-failures) at the boundary that first knows enough to act.

- Validate required options, units, support and fixed dimensions during construction or binding. Enforce structural invariants before starting a trajectory. Check geometry that changes with the frame at the point of use, gated by the relevant mode.
- Use the module's established error mechanism. For example, [parameter access](../../src/nad/core/src/Param.cpp) can raise `psnd_error`. Include the offending key or value, expected condition and enough context to locate the failure. Keep required checks effective in release builds.
- Preserve existing return and status contracts. Pure numerical helpers return their physical result. Do not encode an error as `-1`, `false`, NaN or another sentinel. A documented positive infinity for a Monte Carlo overlap can represent definite rejection if the method defines it that way.
- Keep exception handling out of inner calculations. Handle errors where the caller can coordinate ranks, release resources or restore state. Check finite values at input, sensitive operations and publication boundaries. Avoid an unconditional extra scan of every work array after every kernel call.

## Setup and hot loops

1. Parse options, convert units, derive constants and select the execution mode during setup. Defer construction only when required data arrive later. Keep repeated initialization to the necessary reset, copy or fill operations.
2. Allocate bounded workspaces and reuse them. Tie resources to object lifetime with RAII in C++ and context managers in Python. Key caches by stable physical identity and invalidate them when relevant inputs change. Avoid using temporary buffer addresses as identities.
3. Resolve optional gradient, virial and other output buffers once per evaluation. Leave unrequested buffers untouched. Decide whether each output is overwritten or accumulated. Clear only the destinations that require a reset, once before the loop. Keep raw derivatives separate when propagation needs a scaled or biased copy.
4. Select modes such as periodic or isolated geometry outside the pair loop. Keep the inner calculation flat and skip excluded pairs early. Avoid rechecking static capabilities, dimensions or fixed molecular shapes in each step. Retain checks for quantities that can change.

## Arrays and views

Use the module's scalar types. NAD provides [`psnd_real` and `psnd_complex`](../../src/nad/core/include/psnd/Types.h). Prefer small fixed-size arrays for local geometry of known size and `const auto&` for read-only iteration over nontrivial objects. Make ownership explicit when storing a pointer, span, reference or Python array view.

- Group arrays by physical role, lifetime and scope. Separate groups with a blank line and a short purpose or allocation condition, such as rank-local work or pressure-only buffers.
- Declare quantities with different meanings separately. Explain each array next to its declaration, including units, shape and index order. Distinguish physical force, raw gradient, propagated gradient, communication counts and offsets.
- Give the actual fixed size or a length in defined dimensions. For example, with `n_local` beads and `n_dof` coordinates per bead, positions have shape `[n_local, n_dof]` and per-bead energies have length `n_local`. State which axis is contiguous and whether offsets count elements or bytes.
- Specify the owner, validity period, mutability and aliasing of views. Identify the operation that reallocates, invalidates or overwrites the underlying data.

See the [array examples](code-examples.md#array-declarations).

## Headers and classes

Open a header with its purpose, main types and role in the module. Define what each struct represents and when it is valid. Describe the responsibility and collaborators of every nontrivial class, including writers and adapters. For a physical object or algorithm, state its definition, symbols, essential formula and mode differences before the declaration.

Keep the caller's interface public, implementation state and helpers private, and reserve protected access for deliberate extension points. Group construction, setup, evaluation, observations, configuration, results and reusable storage by function within each access section. Prefer a trailing underscore for new private data members where consistent with the surrounding class.

Name public parameters. Document inputs, outputs, preconditions, side effects and result lifetime where a declaration alone is ambiguous. Include gradient sign, normalization, accumulation and buffer layout when relevant. See the [interface examples](code-examples.md#interface-contracts).

## Control flow

- Give each independent statement its own line. Separate arguments with spaces or line breaks, space operators consistently and keep member and scope access compact. Expand loops and substantive branches into indented blocks. Wrap long calls by logical groups of arguments.
- Organize complex functions into physical stages with whitespace and short comments. Explain why a copy, conversion or synchronization belongs at that point. Use early exits and named kernels to keep mode selection, computation, state commit and error handling distinct.
- Use lambdas for small local callbacks. Extract multi-step work, parallel protocols and state commits into named functions. For a nontrivial callback, explain captures, lifetime, side effects and return semantics. Make participating ranks, root-only actions and error propagation visible to the caller.
- Check repeated operations against the lifecycle before merging them. Combine equivalent checks and updates. Preserve calls at distinct physical stages and explain why both are required. See [substeps and callbacks](code-examples.md#substeps-and-callbacks).

## Comments

Explain the physical meaning, design reason, validity range and non-obvious constraints. Define units, signs, dimensions and estimator conventions at the interface or definition. Note thread ownership, collective ordering and layout restrictions close to where they matter. Keep self-explanatory functions short.

Point a non-obvious formula to its theory section or a specific equation in the literature. Put the derivation in theory and label unverified assumptions. Update or remove stale comments with the behavior. Preserve license notices. Keep author, date, chat history and change logs out of new code comments. See [validation and comment examples](code-examples.md#validation-and-comments).

## Review

Check the diff and its callers for changed physics, failure behavior, registration, ownership, races, numerical range, output compatibility and missing tests. Compare against the [scientific checks](scientific-computing.md#independent-checks). Report findings in order of impact with a file and line, applicable rule, consequence and smallest useful correction. State what was checked and what remains untested.

Treat an incorrect sign or misleading units according to their scientific impact. Ordinary formatting deviations are minor. A formatter cannot check a physical argument, and personal preferences outside these rules do not constitute defects.
