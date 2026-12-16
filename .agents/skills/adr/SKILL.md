---
name: adr
description: >-
  Create, amend, or supersede a decision record in docs/decisions/. Use when
  adding public APIs, crates, dependencies, conventions, stratum families, or
  charts, or when changing a formula in docs/NUMERICS.md.
---

# Decision Records Workflow

## When a record is required

Start a decision record in `docs/decisions/` (never directly a PR) for any new
public item, crate, dependency, convention, stratum family, chart, or formula
change (a formula change edits `docs/NUMERICS.md` **and** adds/updates a record).
Skip records for bug fixes, behavior-preserving refactors, and dependency
bumps.

## Status semantics (`**Status:**` line)

- `draft` — open questions remain; **authorizes nothing**. `[drafts]` lint
  requires writing `draft` within three words of any citation in §0.0 status
  tables, amendment banners, `docs/NUMERICS.md` / `docs/API.md` body prose, or
  Rust comments under `crates/` and `xtask/`.
- `draft (awaiting a decision)` — evidence is in, awaiting owner choice (`0040`).
- `ready` — open questions resolved and implementation plan concrete; implement
  per step, one PR per step. Once `ready` and implemented (`**Implementation:**`
  populated), the record is frozen: only `**Status:**`, `**Implementation:**`,
  or a signed and dated amendment banner may change.
- `superseded by NNNN` — replaced; keep the document in place.

## Authoring checklist

1. Copy [`docs/decisions/template.md`](../../../docs/decisions/template.md) to
   `docs/decisions/NNNN-kebab-case-noun-phrase.md` using the next four-digit number.
2. Add a summary row in [`docs/decisions/README.md`](../../../docs/decisions/README.md).
3. Cite symbols, **never** `<file>.rs:<line>` (`[citations]` lint checks both).
4. Stage new files (`git add`) before `just lint` — `[untracked]` lint fails on
   unadded files in the checkout.
