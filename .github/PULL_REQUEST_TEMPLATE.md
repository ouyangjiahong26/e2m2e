<!-- Title format: [TYPE] one result sentence. AI generated titles add [AI Generated] first, and a breaking change adds [BREAKING] after the type tag. The type is one of [FEAT], [FIX], [DOCS], [TEST], [REFACTOR], [CHORE], [STYLE], matching the title tag column of the unified table in the Label taxonomy section of CONTRIBUTING.md. -->
<!-- A pull request that enters review links at least one issue in this repository: write Closes #NN for a fix or a feature, Related to #NN for a link without closing, and no issue for a small documentation-only change. Maintainers apply kind/* and area/* labels. -->
<!-- Write the body per the body writing conventions in CONTRIBUTING.md: full paragraphs under each heading, one language per document, structural views in code blocks or tables, details outside folded sections. -->

## Related issue

Closes #NN. Write Related to #NN for a link without closing. Delete this section for a small documentation-only change with no issue.

## Summary

What problem the change solves, why it is worth changing, why this approach was chosen, which alternatives were rejected, and what actually changed. Use pseudocode for logic or algorithms, a call tree for runtime control flow, a file tree for file responsibilities or directory changes, mermaid for process and data flow, and a diff when the shape already exists and the change is the point. A pure text change is one paragraph of narrative.

## Evidence

Evidence that the change takes effect, with Before and After. Attach screenshots for a visual change, and otherwise give the test command with its output, or point out which test failed before and passes now.

## Merge Danger

State first whether the change can be rolled back cheaply, then name every part whose reversal is expensive or irreversible. Then give the impact scope, including public interfaces, data formats, downstream callers, deployment, and build. A pure documentation change states that it does not affect runtime.
