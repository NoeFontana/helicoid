---
name: dep-bump
description: >-
  Safely review, bump, and verify Cargo (root workspace or excluded oracle
  runners) and uv (conformance/generate) dependencies in helicoid while
  respecting the 0007 budget, MSRV 1.85, and bit-identity rules.
---

# Dependency Bump Workflow

## 1. Respect library & runner constraints

- **Library closure (`0007`):** Library crates (`helicoid-linalg`, `helicoid`,
  `helicoid-spline`) depend only on `libm` (+ optional `mint`). Never add
  crates to their normal dependency closure; `[closure]` lint and `deny.toml`
  enforce this.
- **MSRV & targets:** Workspace `rust-version = "1.85"` (D17); verify compatibility
  across `1.85`, `thumbv7em-none-eabihf` (`no_std` + no `alloc`), and
  `wasm32-wasip1`.
- **Excluded oracle runners:** `runners/sophus_rs` and `runners/nalgebra` have
  their own `Cargo.lock` and `deny.toml`; `sophus_lie`/`sophus_autodiff` and
  `nalgebra` pins move only by explicit decision, never ad hoc.

## 2. Update lockfiles via package tools (never hand-edit)

- Workspace Rust: `cargo update -p <crate>` (or edit `[workspace.dependencies]`
  and run `cargo update --workspace`).
- Excluded runner: `cargo update --manifest-path runners/<name>/Cargo.toml -p <crate>`.
- Python generator: `cd conformance/generate && uv lock --upgrade-package <pkg>`.

## 3. Verify locally before pushing

```bash
just audit && just msrv && just no-std && just wasm && just lint && just test && just determinism
```

- If `cargo update` touched **`libm`**, also run `just exhaustive`.
- If `conformance/generate/uv.lock` changed, also run `just corpus-check`.
