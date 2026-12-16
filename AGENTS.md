# AGENTS.md

Machine-facing instructions (`CLAUDE.md` imports this via `@AGENTS.md`). Humans: [`CONTRIBUTING.md`](./CONTRIBUTING.md).
**The documents in [`docs/`](./docs/) are the contract.** Read `docs/PROJECT.md`, `docs/NUMERICS.md` (if touching a formula), and the phase spec you touch **before** changing code. When they do not answer a question, **stop and ask** — never invent a formula, series coefficient, switch point, tangent ordering, or sign. Ignore `docs/changelog/` (frozen release notes).

## Status & Docs

Each spec's **§0.0 status table** outranks prose, `README.md`, and this file. The current version is `[workspace.package].version` in `Cargo.toml` (`0.0.x` may break across releases until [`PHASE6.md`](./docs/PHASE6.md) §6). MSRV is **1.85** (D17, never above the lowest consumer MSRV).

| Doc | Scope |
|---|---|
| [`PROJECT.md`](./docs/PROJECT.md) | Overview, roadmap (§4), decisions D1–D18 (§5), gated work (§5.1), smells (§6). |
| [`NUMERICS.md`](./docs/NUMERICS.md) | Rotation-first formulas, coefficient catalogue (§4), domains (§12), reference twins (§14). |
| [`API.md`](./docs/API.md) | Six rules (§1), crate surfaces (§2–§4), stability (§5), new-surface checklist (§6). |
| [`PHASE1.md`](./docs/PHASE1.md)–[`PHASE7.md`](./docs/PHASE7.md) | Instrument (`PHASE1`), `-linalg` (`PHASE2`), core groups (`PHASE3`), geodesics (`PHASE4`), charts/`S²`/`Sim(3)` (`PHASE5`), integration (`PHASE6`), `-spline` (`PHASE7`). |
| [`decisions/`](./docs/decisions/README.md) | Check `**Status:**`: `grep -m1 -H '^\*\*Status:' docs/decisions/0*.md`. Draft [`0013`](./docs/decisions/0013-simd-lanes-owe-a-measurement.md) is **draft** and authorizes nothing. |

## Hard rules

- **Conventions (`0002`):** Hamilton quaternions, **`w` first**, active; `a * b = T_a_x · T_x_b`; rotation-first tangents `[φ; ρ₁; …; ρ_N]` (`[ω; v]` for twist); right perturbation default, every perturbation names its side (`rplus`/`lplus`/`rminus`/`lminus`). No `Add`/`Sub` for ⊕/⊖.
- **Scalar model (`0003`):** Generic over `S: Real` (`no PartialOrd` on purpose). Comparisons return `S::Mask`; branch via `S::branch`/`S::select` with safe arguments in exact arms.
- **Measured numerics (`0004`):** `crates/helicoid/src/coeffs/generated.rs`, `crates/helicoid/src/coeffs/generated_sim3.rs`, `xtask/src/seeded/generated.rs`, and `crates/helicoid-linalg/src/math/generated.rs` are generated (never hand-edited). Only `helicoid::coeffs` evaluates cancelling coefficients (`NUMERICS.md` §4). `Log` uses quaternion `atan2` (D5); no `acos` of a trace anywhere.
- **Instrument & twins (`0006`, `0088`, D6):** No routine ships without a corpus stratum, oracle domination + baseline no-regress (per-stratum max, paired swap `p ≤ 0.001`), and its `NUMERICS.md` §14 twin + `*_matches_reference` proptest.
- **Jacobians, budget & scope (`0005`, `0007`, D2, `0009`, `0011`, `0113`, `0012`, D16):** Structured `G::Jac` (`write_dense`/`sandwich` only). Library crates are `no_std`, no `alloc`, `#![forbid(unsafe_code)]`; deps are `libm` (+ optional `mint` in `-linalg`); `xtask`/oracle runners never enter library closures. No `Pod`/`Zeroable`/`serde`, no sensor models/solvers/preintegration, no SIMD `Real` (`0013` draft). Retractions are `Chart` types. Transcendentals go through `helicoid-linalg`'s `libm` kernel except `atan2`, which uses `helicoid_linalg::math`'s portable kernel (`0105`); no `mul_add`, `target-cpu`, or fast-math (bit-identical across `x86_64`, `aarch64`, `wasm32`).
- **Lints & citations:** `unwrap_used`, `expect_used`, `panic`, `todo`, `unimplemented`, `dbg_macro`, and `undocumented_unsafe_blocks` are denied; no panic on valid input (`debug_assert!` for stated domains, D11). Cite symbols, never `<file>.rs:<line>`. Never read/edit denied corpus/results/lockfiles (see `.claude/settings.json`); follow `.claude/rules/numerics.md` and `.claude/rules/oracles.md`.

## Commands

CI invokes `just` recipes 1:1 (`just --list`). Use `nextest` (`--cargo-profile ndebug` for `cfg(debug_assertions)` arms, never `--release` for tests). Single test: `cargo nextest run -p helicoid -- so3_exp_log_roundtrip`.

```bash
just dev [crate]      # fast check + quick lib tests (helicoid|linalg|spline, PROPTEST_CASES=32)
just test-fast        # quick workspace dev pass (no ndebug duplicate)
just check-fast       # quick clippy + check of library crates
just clean-stale      # prune stale target/ artifacts and conformance/results*
just build / test     # workspace build; full nextest (dev + ndebug, PROPTEST_CASES=256) + doctests + mint
just lint / audit     # fmt, clippy (dev/ndebug/default/mint), xtask lint; cargo deny checks
just doc / book       # rustdoc (-D warnings --cfg docsrs); mdbook build docs
just msrv / no-std / wasm  # cargo +1.85; thumbv7em-none-eabihf; wasm32-wasip1
just corpus / corpus-check # regenerate mpmath corpus / verify generator + bytes + tests
just conformance [--self-test]  # score in-process subjects or verify planted defects
just thresholds / thresholds-check  # regenerate/verify switch points and generated arms
just determinism      # verify host release/ndebug vs wasm32-wasip1 corpus digests
```

For measurement and oracles (`bench`, `envelope`, `compare`, `oracle-*`, `corpus-deep`), see `.claude/rules/oracles.md`.

## Skills (`.agents/skills/`)

Load the relevant `SKILL.md` before starting:
- `adr` — create, amend, or supersede decision records in `docs/decisions/`.
- `dep-bump` — safely update Cargo/uv deps (`0007`, MSRV `1.85`, runners, `libm` exhaustive guard).
- `release` — cut a `0.0.x` release (`0100`: changelog archival, crate bumps, OIDC publish).
