# Coding and review conventions

For project C++ and Python changes, follow module naming, comment language, Doxygen and notation. Use [.clang-format](../../.clang-format) for C++. Exclude generated and third-party code.

## Headers and classes

Document shared conventions once, as in the [PIMD `topology.h` excerpts](code-examples.md#pimd-headers-and-records).

- **File.** In PIMD data headers, follow `#pragma once` with a `/** ... */` block. Use `@file` and `@brief` for purpose, producers, consumers, units and ordering.
- **Includes.** Include the defining header for public types. Reserve forward declarations for include cycles and private implementation types.
- **Type.** Use `///` above structs, enums and classes for purpose and collaborators. Give the [physical definition](code-examples.md#physical-class-definition), symbols, prefactors and active fields per mode where relevant.
- **Fields.** Declare one per line, including counts, indices, flags and handles. Group by role, lifetime or allocation condition using blank lines and optional `//` labels. Align names, initializers and `///<` comments within groups.
- **Meaning.** Match names to symbols. Use `///<` for the physical quantity, units, index target and range or shape constraints. Use `///` above a field for longer explanations.

Keep helpers and state private. Suffix private fields with `_` unless local practice differs. Reserve `protected` for extension points. Separate setup, evaluation and observation, and group fields into configuration, results and scratch space.

Name public parameters. For [interfaces](code-examples.md#interface-contracts) and complex helpers, clarify preconditions, inputs, outputs, signs, normalization, overwrite or accumulation, state changes and result lifetime. Document [file ownership and affected records](code-examples.md#output-views-and-writers).

## Arrays and views

Use NAD [`psnd_real` and `psnd_complex`](../../src/nad/core/include/psnd/Types.h) or PIMD [`Real`](../../src/pimd/core/types/scalar.h). Prefer fixed-size locals such as [`Vector3`](../../src/pimd/core/math/Vector3.h). Use `const auto&` for read-only iteration over nontrivial objects.

- Annotate each [array](code-examples.md#array-declarations) with units, shape in defined dimensions and contiguous axis or flat index formula. Distinguish counts from offsets and elements from bytes.
- For borrowed storage, specify owner, lifetime, mutability, aliases and what overwrites or invalidates the view.

## Error handling

Keep [required checks](design-principles.md#scientific-failures) active in release builds.

- Validate options, units, capabilities and fixed dimensions at setup. Check frame geometry where used. Check finiteness at input, sensitive operations and publication. Avoid blanket scans after each kernel.
- Use module errors such as [`psnd_error`](../../src/nad/core/src/Param.cpp). Report context, offending key or value and required condition. Catch outside kernels where callers can coordinate ranks, clean up or restore state.
- Preserve status codes. Pure numerical helpers return physical results without error sentinels. If positive infinity means Monte Carlo overlap rejection, say so at the return site.

## Setup and hot loops

- Parse, convert units, derive constants and select modes once. Defer only work awaiting inputs. Reuse bounded buffers with C++ RAII or Python context managers. Key caches by stable physical identity, never temporary addresses. Invalidate on input changes.
- Resolve optional gradients, virials and cell derivatives once per evaluation. Leave unrequested outputs untouched. Clear accumulators once as needed. Distinguish force, raw gradient and scaled or biased propagation gradient.
- Dispatch outside pair loops. Skip excluded pairs early and keep static checks out of the loop.

## Control flow

### Statements and stages

Use one declaration or independent statement per line. Space binary operators and put whitespace after commas. Keep `.`, `->` and `::` tight. Expand loops and substantive branches into indented blocks. Wrap calls by argument group.

Separate [physical stages](code-examples.md#force-evaluation-stages) with blank lines. Explain ordering and why a copy must preserve its source. Use named kernels and early exits to separate computation, failures and commits. Explain status conversions.

### Callbacks and repeated operations

Keep lambdas short and local. Use named functions for multi-step work, commits and [parallel protocols](code-examples.md#sampling-and-publication). Clarify captures, lifetime, side effects, return values, participating ranks, root actions and failure propagation. Preserve collective order across ranks.

Trace reads, writes and invalidations before merging equivalent work. Explain [distinct substeps](code-examples.md#substeps-and-callbacks) that repeat a call.

## Comments

Explain [rationale](code-examples.md#validation-and-comments), validity, thread ownership and estimator conventions where needed. Skip narration and boilerplate. Cite theory or an equation for nontrivial formulas. Support scientific claims with derivations or tests and mark unverified assumptions. Update stale comments. Preserve licenses. Omit authors, dates, conversations and change logs.

## Review

Trace a call through the formatted diff, from registration to success and failure. Check [physics](scientific-computing.md#independent-checks), units, signs, dimensions, numerical range, ownership, races, surviving state, output compatibility and tests.

Report findings by impact with `file:line`, rule, consequence and smallest fix. State coverage and gaps. Misleading units can affect physics. Formatting is minor. Omit personal preferences.
