# PSiQMD documentation

| Module | Getting started | Theory | Implementation | Development | Proposals |
| --- | --- | --- | --- | --- | --- |
| [Nonadiabatic dynamics](modules/nad/README.md) | [Guides](modules/nad/doc_guide/README.md) | [Theory](modules/nad/doc_develop/theory/README.md) | [Implementation](modules/nad/doc_design/README.md) | [Development](modules/nad/doc_develop/README.md) | [Proposals](modules/nad/doc_proposals/README.md) |
| [Path integral molecular dynamics](modules/pimd/README.md) | [Guides](modules/pimd/doc_guide/README.md) | [Theory](modules/pimd/doc_develop/theory/README.md) | [Implementation](modules/pimd/doc_design/README.md) | [Development](modules/pimd/doc_develop/README.md) | [Proposals](modules/pimd/doc_proposals/README.md) |

Use the [project map](../PSiQMD.md) to locate source files and tests.

## Documentation maintenance

Give each topic one authoritative page in the module responsible for the behavior. The paths below are relative to that module.

| Kind of information | Location |
| --- | --- |
| Installation, worked examples, and tutorials | `doc_guide/`, with `examples/` and `tutorial/` |
| Implemented contracts and their validation | `doc_design/`, with `model/` and `solvers/` for subject-specific contracts |
| Theory, notation, assumptions, and derivations | `doc_develop/theory/` |
| Repeatable build, test, diagnostic, and profiling procedures | `doc_develop/runbooks/` |
| Reproducible technical findings and performance conclusions | `doc_develop/notes/` |
| Local review and measurement records | `doc_develop/code-review/` and `doc_develop/performance/` |
| Proposed guides, models, solvers, or theory | `doc_proposals/`, under the corresponding subject |

When both modules implement a common contract, document it once under `docs/shared/` and link to it from both module indexes. Cross-module proposals belong under `docs/shared/doc_proposals/`. Create these directories with their first topic.

### Evidence and acceptance

Describe implemented behavior using the code and targeted tests. Support scientific claims with their assumptions and a derivation or independent reference result. If the evidence disagrees, document the supported range and open a proposal with a reproducible acceptance check. After acceptance, record the verified contract on its design page and link to it from the proposal.

### Updating links

When a feature or its validation changes, update its page and the nearest index. Update the module table above when a reading route changes and the project map when a source or test entry point moves. Write indexes in English and use repository-relative links. Verify changed links, section anchors, figures, and commands in a clean checkout using tracked files.

### Working records

Use the ISO week-year and ten-week blocks for local review and performance records. Each record directory has a tracked index with naming and content conventions. Git ignores the local records themselves. Append evidence to existing entries. Publish lasting findings on a tracked design page, proposal, or technical note before citing them elsewhere. Before cleaning up profiler data, preserve the scientific inputs, measured results, and conditions needed to interpret them.
