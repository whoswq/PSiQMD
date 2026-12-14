# Coding and review conventions

Apply these rules when writing or reviewing project-owned C++ and Python. Check the changed code and its comments. Follow the module's conventions for naming, comment language, Doxygen and formula notation. Use the repository [.clang-format](../../.clang-format) for C++ layout. Leave generated and third-party code under its own conventions.

## Error handling

Apply the [scientific failure rules](design-principles.md#scientific-failures) at the boundary that first knows enough to act.

- Validate required options, units, support and fixed dimensions during construction or binding. Enforce structural invariants before starting a trajectory. Check geometry that changes with the frame at the point of use, gated by the relevant mode.
- Use the module's established error mechanism. For example, [parameter access](../../src/nad/core/src/Param.cpp) can raise `psnd_error`. Include the offending key or value, expected condition and enough context to locate the failure. Keep required checks effective in release builds.
- Preserve existing return and status contracts. If an interface defines zero as success, keep that convention. Pure numerical and geometry helpers return their physical result. Do not encode an error as `-1`, `false`, NaN or another sentinel. If a method defines positive infinity as definite rejection of a Monte Carlo overlap, document that meaning at the return site.
- Keep `try`/`catch` out of numerical kernels. Handle errors where the caller can coordinate ranks, release resources or restore state. Check finite values at input, sensitive operations and publication boundaries. Avoid an unconditional extra scan of every work array after every kernel call.

## Setup and hot loops

1. Parse options, convert units, derive constants and select the execution mode during setup. Defer construction only when required data arrive later. Keep repeated initialization to the necessary reset, copy or fill operations.
2. Allocate bounded workspaces and reuse them. Tie resources to object lifetime with RAII in C++ and context managers in Python. Key caches by stable physical identity and invalidate them when relevant inputs change. Avoid using temporary buffer addresses as identities.
3. Resolve optional gradient, virial and cell derivative buffers once per evaluation. Keep pointer checks out of the pair loop. Leave unrequested buffers untouched. Decide whether each output is overwritten or accumulated. Clear only the destinations that require a reset, once before the loop. Keep raw derivatives separate when propagation needs a scaled or biased copy.
4. Select modes such as periodic or isolated geometry outside the pair loop. Keep the inner calculation flat and skip excluded pairs early. Avoid rechecking static capabilities, dimensions or fixed molecular shapes in each step. Retain checks for quantities that can change.

## Arrays and views

Use the module's scalar types. NAD provides [`psnd_real` and `psnd_complex`](../../src/nad/core/include/psnd/Types.h) and PIMD provides [`Real`](../../src/pimd/core/types/scalar.h). Prefer small fixed-size local arrays for geometry of known size, such as `Real displacement[3]` in three dimensions. Use `const auto&` for read-only iteration over nontrivial objects. Make ownership explicit when storing a pointer, span, reference or Python array view.

- Group arrays by physical role, lifetime and scope. Separate groups with a blank line and a short purpose or allocation condition, such as rank-local work or pressure-only buffers.
- Declare quantities with different meanings separately, even when they share a type. A group comment gives the common context. Explain each array next to its declaration, including units, shape and index order. Distinguish physical force, raw gradient, propagated gradient, communication counts and offsets.
- Give the actual fixed size or a length in defined dimensions. For example, with `n_local` beads and `n_dof` coordinates per bead, positions have shape `[n_local, n_dof]` and per-bead energies have length `n_local`. State which axis is contiguous and whether offsets count elements or bytes.
- Specify the owner, validity period, mutability and aliasing of views. Identify the operation that reallocates, invalidates or overwrites the underlying data.

See the [array examples](code-examples.md#array-declarations).

## Headers and classes

Open a header with its purpose, main types and role in the module. Before each struct, define the data it represents and when to use it. For a borrowed view, describe both the physical content and the lifetime. Group fields by meaning with comments and blank lines. Give counts, indices, flags and handles their own declarations and explain how indices map to records. See the [output view and writer](code-examples.md#output-views-and-writers).

Describe the responsibility and collaborators of every nontrivial class, including writers and adapters. For a physical object or algorithm, state its definition, symbols, essential formula and mode differences before the declaration. See the [bias class](code-examples.md#physical-class-definition).

Keep the caller's interface public, implementation state and helpers private, and reserve protected access for deliberate extension points. Within each access section use short comments to group related operations and fields. Separate construction and setup from evaluation and observations. Distinguish configuration, current results and reusable storage. Use a trailing underscore for new private data members unless the surrounding class follows another convention. Give physical members their units.

Name public parameters. For public interfaces and complex helpers, document inputs, outputs, preconditions, state changes and result lifetime where a declaration alone is ambiguous. Include gradient sign, normalization, accumulation and buffer layout when relevant. For I/O, identify who owns the file and which records a call may change. See the [interface examples](code-examples.md#interface-contracts).

## Control flow

### Statements and stages

- Give each independent declaration, assignment, check and call its own line. The separators in a `for` header belong to its syntax. Put a space or line break after commas in declarations, argument lists and initializers. Space binary operators consistently and keep `.`, `->` and `::` tight.
- Expand loops and substantive branches into indented blocks. Wrap long calls by logical groups of arguments. Separate physical stages with blank lines and short comments that explain the inputs, outputs and ordering. For a copy, identify both buffers and why the original must survive. See the [force evaluation example](code-examples.md#force-evaluation-stages).
- Select the execution mode once. Use early exits and named kernels to keep computation, error handling and state commits distinct. Spell out non-obvious status conversions and their reasons. Keep synchronization in the same order on all participating ranks.

### Callbacks and repeated operations

- Use lambdas for small local callbacks with one purpose. Extract multi-step work, parallel protocols and state commits into named functions. For a nontrivial callback, explain captures, lifetime, side effects and return semantics. A caller must be able to identify participating ranks, root-only actions and how failures reach other ranks. See the [sampling callback example](code-examples.md#sampling-and-publication).
- Trace the reads, writes and invalidations between repeated operations. Combine equivalent checks and updates. Preserve calls at distinct physical stages and explain why both are required. See [substeps and callbacks](code-examples.md#substeps-and-callbacks).

## Comments

Explain the physical meaning, design reason, validity range and non-obvious constraints. Define shared units, signs, dimensions and estimator conventions once at the interface or definition. Note thread ownership, collective ordering and layout restrictions close to where they matter. Skip boilerplate for self-explanatory functions and avoid narrating individual statements.

Point a non-obvious formula to its theory section or a specific equation in the literature. Put the derivation in theory. Support claims about numerical or physical properties with a derivation or test. Where evidence is missing, state the assumption and what remains to verify. Update or remove stale comments with the behavior. Preserve license notices. Keep author, date, chat history and change logs out of new code comments. See [validation and comment examples](code-examples.md#validation-and-comments).

## Review

Check the diff and its callers for changed physics, failure behavior, registration, ownership, races, numerical range, output compatibility and missing tests. Compare against the [scientific checks](scientific-computing.md#independent-checks). Report findings in order of impact with a file and line, applicable rule, consequence and smallest useful correction. State what was checked and what remains untested.

After formatting, read the declarations and trace one complete call. Can the reader recover the dimensions, signs and owners, locate each physical stage and tell which state survives a failure? Treat an incorrect sign or misleading units according to their scientific impact. Ordinary formatting deviations are minor. Personal preferences outside these rules do not constitute defects.
