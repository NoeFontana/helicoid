# helicoid — Phase 1 Implementation Specification: Verification Instrument

> Where this spec is silent, check `docs/PROJECT.md`'s decision log first. Sections marked
> **NORMATIVE** are requirements; code blocks are illustrative, but file layouts, schemas and
> command names are normative.

**Scope:** the verification spine for `helicoid` — a committed mpmath corpus; a conformance
harness; a threshold sweep; oracle runners; the envelope and its bars; a bench gate — **all shown
to catch planted defects.**

## 0.0 Implementation status

| Area | Status |
|---|---|
| Workspace, lints, `justfile`, CI matrix (§3) | **Done** for workspace, lints, `justfile`, and CI (`build`/`test` on x86_64 and aarch64, `no-std`, `wasm`, `msrv`, `lint`, `audit`, `docs`, `corpus-shard`/`corpus-check`/`corpus-test`, `atan-fit-check`, `conformance --self-test`, `thresholds-check`; `determinism (compare)` is required per [`0109`](./decisions/0109-determinism-is-required-before-phase-6.md)). CI defines `envelope` (`just oracle-sophus-rs`, `just oracle-nalgebra`, `just envelope --check`, gated with `if: false` on noisy hosted runners); container oracles run locally (`just oracles`); `bench-check` CI job is owed. |
| Reference generator and committed corpus v1 (§4) | **Done** for Phase 1–5 and Phase 7 ids with 120-digit mpmath generation (150-digit recheck) across scalar, group, linalg, geometry, and spline strata (`docs/PHASE1.md` §4.3–§4.4). SE(2) ids (`so2_*`, `se2_*`) exist in the corpus; `se2_coeffs` awaits `PHASE3.md` §6. |
| Conformance harness and result schema (§5) | **Done** for `cargo xtask conformance` (`helicoid`, `seeded:*`, `--oracle`, `--precision f32`, `--deep`) and `cargo xtask compare` ([`0038`](./decisions/0038-a-program-comparison-is-not-a-bar.md), [`0078`](./decisions/0078-a-comparison-drops-ties-and-prints-both-maxima.md)). Backward error (`Log` near $\pi$) and the `Dual` check of the planted `Q` defect remain unimplemented (`xtask/src/conformance`). |
| Threshold sweep and generated-file format (§6) | **Done**: two-stage threshold sweep over full domain generating `crates/helicoid/src/coeffs/generated.rs`, `generated_sim3.rs`, and `xtask/src/seeded/generated.rs` ([`0039`](./decisions/0039-the-sweeps-grid-stops-below-its-own-optimum.md), [`0047`](./decisions/0047-the-second-arm-is-admitted-by-agreement-not-by-the-objective.md), [`0070`](./decisions/0070-sim3-a-structured-jacobian-and-a-series-on-delta.md)). |
| Oracle runners: sophus-rs, nalgebra (excluded crates); Sophus, manif, GTSAM, basalt-headers (containers) (§7) | **Done**: excluded crate runners for `sophus_rs` and `nalgebra` ([`0056`](./decisions/0056-the-routines-d7-does-not-reach.md)); pinned containers for Sophus ([`0072`](./decisions/0072-a-container-oracle-is-an-image-on-the-same-protocol.md)), GTSAM ([`0074`](./decisions/0074-the-gtsam-oracle-is-built-from-source-under-our-flags.md)), manif ([`0075`](./decisions/0075-the-manif-oracle-reads-se23-as-position-then-velocity.md)), and basalt-headers ([`0116`](./decisions/0116-the-spline-is-measured-before-it-ships.md)); `tf_tree_math` removed ([`0107`](./decisions/0107-the-consumer-is-not-an-oracle.md)); `@f32` strata supported where applicable ([`0077`](./decisions/0077-an-oracle-answers-at-the-precision-it-is-asked.md), [`0083`](./decisions/0083-eig3-is-also-judged-against-eigen.md)). |
| Envelope and bars (§8) | **Partial**: domination (paired swap test at $p \le 0.001$ and `--deep` tier, [`0088`](./decisions/0088-the-domination-bar-must-tell-worse-from-equal.md)), exact no-regress bar, `exceptions.toml` ([`0046`](./decisions/0046-explained-by-record-needs-a-record-to-point-at.md)), and `coverage` implemented. Baseline blessing and `docs/evidence/ENVELOPE.md` generation await `PHASE3.md` §10. |
| Bench harness and gate (§9) | **Partial**: criterion benchmarks and replicate-outermost gate (`just bench`, `baseline/HOST.md`, [`0033`](./decisions/0033-a-latency-floor-is-measured-beside-the-comparison.md) draft, [`0035`](./decisions/0035-validation-has-three-layers-and-one-needs-a-quiet-machine.md) draft). `bench-check` CI job is owed. |
| Seeded-defect validation (§10) | **Done**: `just conformance --self-test` verifies all §10 planted defects. |

## 0. Non-goals and guardrails — read first

**NORMATIVE.** The instrument must exist, and must be shown to *detect*, before any numeric code
ships under it ([`0006`](./decisions/0006-the-instrument-comes-first.md)).

**Harness independence.** The generator shares no code with any Rust subject and never evaluates a
closed form from `NUMERICS.md` (§4.3). **Dependency isolation.** `xtask` and the runners may
depend on anything; no library crate depends on either, and the runners are excluded from the
workspace so their dependency graphs never enter `Cargo.lock`.

**If a design question is not answered by this document, stop and ask.**

## 1. Workspace layout

```
helicoid/
├── Cargo.toml              # workspace; [workspace.package], [workspace.lints]
├── justfile  deny.toml  rust-toolchain.toml  CONTRIBUTING.md  LICENSE-MIT  LICENSE-APACHE
├── crates/
│   ├── helicoid-linalg/    # scalar model, Dual, fixed-size linalg, decompositions (PHASE2)
│   ├── helicoid/           # Lie groups, Jacobians, charts, geodesics, Gaussian (PHASE3–6)
│   └── helicoid-spline/    # uniform cumulative B-splines (PHASE7)
├── xtask/                  # corpus, conformance, thresholds, envelope, bench-gate, lint, determinism
│   └── src/seeded/         # planted defects (§10)
├── runners/                # [workspace] exclude — own Cargo.lock each
│   ├── sophus_rs/          # pinned crates.io version
│   └── nalgebra/           # pinned crates.io version (0056)
├── conformance/
│   ├── generate/           # pyproject.toml + uv.lock (pinned Python, mpmath); gen/ package
│   ├── corpus/             # committed *.jsonl + MANIFEST.json
│   ├── sweeps/             # committed sweep CSVs
│   ├── baseline/           # committed per-stratum maxima and exceptions.toml
│   └── results/            # gitignored
├── docker/oracles/{sophus,manif,gtsam,basalt}/   # Dockerfile + runner, file protocol (§7)
├── baseline/               # HOST.md (§9); bench baselines gitignored
└── docs/                   # this book; docs/evidence/ENVELOPE.md is generated (§8)
```

## 2. Load-bearing invariants

**NORMATIVE.** Encode each as a check in the named recipe.

1. **Exact inputs.** Every corpus input is a binary64 value serialized with Python's `float.hex()`;
   the reference is computed at that exact value (`corpus-check`).
2. **Definitions, not formulas** (§4.3). The generator computes `Exp` as a matrix exponential or a
   quaternion power series, `Log` as the inverse of that definition (Newton's method on it;
   `mp.logm` returns complex results near $\pi$, so it only cross-checks), Jacobians as their
   defining series, inverses by high-precision linear algebra, coefficients from their definitions.
3. **Precision budget.** `mp.dps = 120`. The worst catalogued cancellation (`e`, `NUMERICS.md` §4)
   loses about $4\log_{10}(1/\theta) + 3$ digits: 51 at $\theta = 10^{-12}$, leaving 69 against the
   17 a binary64 reference needs. Below $10^{-12}$ the budget is exceeded (`theta:subnormal`: every
   raw definition of $a, \dots, e$ evaluates to 0 at 120 digits), so 120 is the precision of the
   *output*: a cancelling definition is evaluated at guard digits, doubled until two evaluations
   agree (`coeff.stable`). A 1% sample is recomputed at `dps = 150` and must agree to 40 digits, or
   generation fails.
4. **Byte-identical regeneration.** Pinned Python and mpmath (`uv.lock`), a seeded splitmix64
   implemented in the generator (not `random`, whose algorithm is a CPython detail), sorted keys,
   fixed float formatting. `just corpus-check` regenerates into a temporary directory and `cmp`s;
   a task whose code, imports, spec and interpreter are unchanged replays from a memo, a sample of
   replays runs again, and `main` and a nightly job run every task
   ([`0108`](./decisions/0108-the-corpus-check-proves-each-thing-once.md)).
5. **Per-stratum max and p99, never a mean.** Units of $u$ (`NUMERICS.md` §2.1, §11).

## 3. Toolchain, lints and CI

**NORMATIVE.**

- `[workspace.package]`: `version = "0.0.x"` (in `Cargo.toml`), `edition = "2021"`, `rust-version = "1.85"`,
  `license = "MIT OR Apache-2.0"`, `repository`/`homepage` `https://github.com/NoeFontana/helicoid`.
- `[workspace.lints.clippy]`: `unwrap_used`, `expect_used`, `panic`, `todo`, `unimplemented`,
  `dbg_macro`, `float_cmp` = `deny`; `print_stdout`, `print_stderr`, `redundant_clone`,
  `needless_pass_by_value` = `warn`; `upper_case_acronyms` = `allow` (type names `SO3`, `SE3`,
  [`0008`](./decisions/0008-the-name-helicoid.md)). `[workspace.lints.rust]`: `missing_docs` =
  `warn`, `unreachable_pub` = `warn`, `unused_must_use` = `deny`. `xtask` and tests may `allow`
  `print_stdout`, `float_cmp` and `panic` locally.
- Library roots: `#![no_std]`, `#![forbid(unsafe_code)]`, `#![deny(missing_docs)]`. No `alloc`
  crate import.
- CI jobs are `just` recipes 1:1: `build`/`test` (x86_64-linux, aarch64-linux), `no-std`
  (`thumbv7em-none-eabihf`), `wasm` (`wasm32-wasip1`), `msrv`, `lint`/`audit`, `docs`,
  `corpus-shard`/`corpus-check`/`corpus-test`, `atan-fit-check`, `conformance --self-test`,
  `thresholds-check`, `determinism` (`determinism (compare)` required per
  [`0109`](./decisions/0109-determinism-is-required-before-phase-6.md)), and `envelope` (`just oracle-sophus-rs`,
  `just oracle-nalgebra`, `just envelope --check`; gated via `if: false` on noisy CI runners); `bench-check` is owed.
  The container oracle runners (`just oracles`) run locally: hosted runners fit neither their containers
  (a source-built GTSAM) nor `envelope`'s noise bars.
- `cargo xtask lint` checks: no new `path.rs:NNN` citation in docs or comments; every
  `@generated` file matches its generator; the `NUMERICS.md` §14 twin table against
  `helicoid::reference` and proptest names (Phase 3 onward); **the normal-dependency closure of
  each library crate equals the allowed set** of [`0007`](./decisions/0007-the-budget-a-foundation-can-afford.md);
  no crate other than `xtask` enables `__sweep`; the committed corpus within its budget (§4.4,
  [`0110`](./decisions/0110-the-corpus-budget-is-80-mib-and-checked.md)).
- Root files: `CONTRIBUTING.md`, `LICENSE-MIT`, `LICENSE-APACHE`, `deny.toml` (licenses; bans on
  `nalgebra`, `faer`, `num-traits`, `bytemuck`, `serde` for library crates).

## 4. The reference generator

**NORMATIVE.**

### 4.1 Layout and invocation

`conformance/generate/` is a `uv` project: `pyproject.toml`, `uv.lock` pinning the interpreter and
`mpmath` (no numpy). `just corpus` runs `uv run --frozen python -m gen all`, replaying from the
git-ignored memo every task whose code, imports, spec and interpreter are unchanged, 2% of them run
again; `just corpus fresh` runs every task. `just corpus-check`
runs it into a temporary directory and compares every file byte for byte with `conformance/corpus/`,
then runs the generator's tests (`just corpus-test`, a test class per core). `just corpus-verify`
checks in seconds that the manifest names this generator and every file's hash; CI skips the
regeneration on a pull request whose generator, interpreter and manifest a full check already
passed (`0108`), and otherwise runs it in shards whose memo entries one join replays (`0121`).

### 4.2 Record schema

One JSONL file per function id; one record per line (values below are illustrative, not a test vector):

```json
{"id":17,"stratum":"theta:1e-8","in":{"phi":["0x1.4f8b588e368f1p-27","-0x1.0c6f7a0b5ed8dp-28","0x1.b7cdfd9d7bdbbp-29"]},"out":{"q":["9.99999999999999982500000000000e-1","7.00000000000000009125814376540e-9","-2.49999999999999994652465432315e-9","1.62499999999999996822012103312e-9"]}}
```

Inputs are hex floats; outputs are decimal strings with 30 significant digits. Matrices are
column-major flat arrays with a sibling `"shape"`. `MANIFEST.json` records the generator identity (a
SHA-256 over its sources: a git revision changes with every commit and cannot appear in the commit
it names), Python and mpmath versions, `dps`, seed, and per file SHA-256, record count and `kind`:
`corpus` (the records above; `rechecked` counts those recomputed at 150 digits), `series`
(`coeff_series`, §4.3; `verified` counts its series equal to exact algebra) or `switch-ref`
(`coeff_switch_ref`, §6: the true value and `d/dz` of every coefficient at every grid point,
keyed by the point's binary64 bit pattern; `rechecked` counts those recomputed at 150 digits).
Neither of the last two is a function id, so neither is a row of §4.3 and neither is read by a
bar: `coeff_series` supplies the generated files' literals and `coeff_switch_ref` the right-hand
side of `docs/maths/coefficients.md` CO.12.

### 4.3 Definitions (v1 function ids)

| Function id | Input | Reference computed as |
|---|---|---|
| `coeff_k`, `coeff_a`, `coeff_b`, `coeff_c`, `coeff_d`, `coeff_e` | $\theta$ | the definition at 120 digits; derivative by `mp.diff` |
| `coeff_cos_half` | $\theta$ | $\cos(\theta/2)$, the other half of `Exp`'s quaternion (`NUMERICS.md` §3.1), at 120 digits; derivative by `mp.diff` |
| `coeff_r` | $(n, w)$ | $2\,\mathrm{atan2}(n, w)/n$ at 120 digits |
| `coeff_alpha` | $\theta$ | $\sin\theta/\theta$ at 120 digits; derivative by `mp.diff`; no series and no switch of its own ([`0062`](./decisions/0062-sin-theta-over-theta-is-public-and-differentiates-its-branch.md)) |
| `coeff_series` | — | the exact series of [`0004`](./decisions/0004-switch-points-are-generated-not-typed.md): `mp.taylor` of each definition at 120 digits, rationalized, equal term by term to an independent exact derivation |
| `so3_exp` | $\varphi$ | quaternion power series $\sum p^n/n!$, $p = (0, \varphi/2)$ |
| `so3_log` | $q$ | the $\varphi$ with $\|\varphi\| \le \pi$ and $\mathrm{Exp}(\varphi) = q/\|q\|$ ($w \ge 0$ after the flip), by Newton's method on the `so3_exp` series; `mp.logm` of $R(q/\|q\|)$ is a test cross-check only, since it returns complex results near $\pi$; stratum `q:w0` uses the sign rule of `NUMERICS.md` §3.2 |
| `so3_act` | $(q, p)$ | $R(q/\|q\|)\,p$ |
| `so3_inv_act` | $(q, p)$ | $x = R(q/\|q\|)^\top p$; the right and left Jacobians as the derivatives at $0$ of $(R\,\mathrm{Exp}\,\varphi)^{-1}p$ and $(\mathrm{Exp}(\varphi)\,R)^{-1}p$, column $j$ from the generator: $-e_j^\wedge x$, $R^\top(-e_j^\wedge p)$; $\partial/\partial p = R^\top$. Cross-checks: $Rx = p$ by the sandwich, and `NUMERICS.md` §2.4's rows. `so3_act`'s strata ([`0103`](./decisions/0103-the-inverse-action-has-its-own-jacobians.md)) |
| `se3_inv_act` | $(q, x, p)$ | the same over $\mathrm{SE}(3)$ with $x$ the translation: $R^\top(p - x)$, the generators of $\mathfrak{se}(3)$ on homogeneous points. Strata `tx:<r>`, `tp:<r>`, `generic` (§4.4), with `@f32` twins (`0103`) |
| `so3_from_matrix` | $R$ | the quaternion of the rotation nearest to $R$ in Frobenius norm (the polar factor): a rounded or scaled $R$ is not a rotation, so its `mp.logm` is not skew. The quaternion strata, then `matrix:exact`, then the `@f32` twin of each; scored by §11's sign-free direction metric ([`0085`](./decisions/0085-from-matrix-is-measured-on-exact-rotations.md)) |
| `so3_jr`, `so3_jl` | $\varphi$ | $\sum (\mp W)^n/(n+1)!$ |
| `so3_jr_inv`, `so3_jl_inv` | $\varphi$ | `mp.inverse` of the above |
| `so3_gamma2` | $\varphi$ | $\sum W^n/(n+2)!$ (`NUMERICS.md` §7); every stratum of `so3_jl` and its `@f32` twin ([`0064`](./decisions/0064-the-integrated-exponentials-reuse-the-swept-switches.md)) |
| `so3_geodesic` | $(q_0, q_1, t)$ | $\hat q_0\,\mathrm{Exp}(t\,\mathrm{Log}\,\Delta)$ with $\hat q = q/\lVert q\rVert$ and $\Delta = \hat q_0^*\hat q_1$: the **geometric** $\mathrm{Log}$ (`so3_log`'s quaternion route) and the `so3_exp` series. **Not `mp.logm`**, which returns a complex, non-principal logarithm from $\theta = 3.03$ and so is wrong by $O(1)$ on `geo:near-pi` ([`0045`](./decisions/0045-two-phase-4-checks-cannot-be-taken-as-written.md)); it is the generation-time cross-check for $\theta \le 3$, where the two agree to $8.2\times10^{-113}$ over the committed corpus, and above it the group identities are the check — the endpoints, $\gamma(X_0,X_1,t) = \gamma(X_1,X_0,1-t)$, and $\mathrm{Log}(X(t)^{-1}X(t+h)) = h\,d$ at a fixed $h$, which is constant body velocity without a difference quotient. $X_1 = X_0\,\mathrm{Exp}(d)$ is **formed and rounded, never drawn**, so a stratum's relative motion is the $d$ it names |
| `se3_geodesic` | $(q_0, x_0, q_1, x_1, t)$ | the same over $\mathrm{SE}(3)$: $\Delta = (\hat q_0^*\hat q_1,\ R(\hat q_0)^\top(x_1 - x_0))$, $d$ its `sen3_log_n1` (the $\mathsf V$ solve), the answer $X_0\,\mathrm{Exp}(t\,d)$ with the translation block from `mp.expm` of the $4\times4$ hat matrix as `sen3_exp_n1`'s is. The same cross-checks, on the $4\times4$ |
| `se3_screw_retract`, `se3_decoupled_retract`, `se3_world_retract` | $(q_0, x_0, \tau)$, $\tau = [\varphi; \rho]$ | the chart's `retract` at $X = (\hat q_0, x_0)$ ([`0060`](./decisions/0060-the-charts-go-first-and-name-their-frame.md) decision 8, `docs/maths/charts.md` §3): $X\,\mathrm{Exp}(\tau)$ through `sen3_exp_n1`; $(\hat q_0\,\mathrm{Exp}\,\varphi,\ x_0 + R\rho)$; $(\hat q_0\,\mathrm{Exp}\,\varphi,\ x_0 + \rho)$. $\tau$ from the `SEN3_STRATA` twist, the base Haar-random with $\lVert x_0\rVert = 1$ from the stratum's own stream. Cross-checks: the chart's own `local` returns $\tau$; `screw`'s translation against `mp.expm` |
| `se3_screw_local`, `se3_decoupled_local`, `se3_world_local` | $(q_0, x_0, q_1, x_1)$ | the chart's `local` of $Y = (\hat q_1, x_1)$: $\mathrm{Log}(X^{-1}Y)$ through `sen3_log_n1`; $(\mathrm{Log}(\hat q_0^*\hat q_1),\ R^\top(x_1 - x_0))$; $(\mathrm{Log}(\hat q_0^*\hat q_1),\ x_1 - x_0)$, the geometric `Log`, never `mp.logm`. $Y$ is the chart's own `retract` of the same record's twist, rounded. Held as `phi` and `rho`, scored with floors 1 and $\lVert x_0\rVert$ (two absolute poses cancel). Cross-check: the chart's `retract` of the answer returns $Y$ |
| `s2_retract` | $(n, \delta)$, $\delta \in \mathbb R^2$ | $\mathrm{Exp}(B\delta)\,\hat n$ by Rodrigues, $\hat n = n/\lVert n\rVert$, $B$ the Householder frame of `NUMERICS.md` §8 at $\hat n$ with $\varsigma = -1$ iff the stored $n_z < 0$ ([`0063`](./decisions/0063-the-sphere-reads-its-sign-by-comparison-and-is-held-unit.md) decision 1). Strata `s2:nz0` ($n_z = \pm0$ alternately), `s2:near-antipode` ($\theta = \pi - 10^{-k}$), `s2:generic`, and their `@f32` twins; scored by §11's direction metric. Cross-checks: `docs/maths/charts.md` CH.9(a)'s closed form, $\lVert m\rVert = 1$, the `local` round trip |
| `s2_local` | $(n, m)$ | $B^\top(\alpha\,v/s)$, $v = \hat n \times \hat m$, $s = \lVert v\rVert$, $\alpha = \mathrm{atan2}(s, \hat n\cdot\hat m)$: the geometric $\mathrm{Log}$ of the minimal rotation, **never `mp.logm`**, complex and non-principal from $\alpha \approx 3.03$ (`0063` decision 4). $m$ is the reference `retract` of the same record's $(n, \delta)$, rounded. The strata of `s2_retract`. Cross-checks: the `retract` round trip; the quaternion $(\cos\frac\alpha2, \sin\frac\alpha2\,v/s)$ through `so3_log`'s geometric route |
| `sim3_exp` | $\tau = [\varphi; \rho; \sigma]$ | $(\mathrm{Exp}\,\varphi,\ \mathsf V\rho,\ \sigma)$ ([`0070`](./decisions/0070-sim3-a-structured-jacobian-and-a-series-on-delta.md)): the quaternion series, $\mathsf V$'s scalars by the total-degree series to convergence for $\lvert\sigma\rvert \le 3$ and the closed forms beyond. Cross-checks: `mp.expm` of the $4\times4$ hat to $\lvert\sigma\rvert = 30$, SM.5(a)'s identities beyond |
| `sim3_log` | $(q, x, \sigma)$ | the geometric SO(3) logarithm of $q/\lVert q\rVert$ and $\rho = \mathsf V^{-1}x$ by `mp.lu_solve`, **never `mp.logm`**, non-principal from $\theta \approx 3.03$ at $\sigma = 0$ and earlier as $\lvert\sigma\rvert$ grows. Cross-check: $\mathrm{Exp}$ of the answer |
| `sim3_jr`, `sim3_jl` | $\tau$ | $\sum(\mp\mathrm{ad}_\tau)^k/(k+1)!$, dense $7\times7$, for $\lvert\sigma\rvert \le 3$; beyond, SM.10's blocks at $\lvert\sigma\rvert$ more digits. Cross-checks: the other route, `mp.expm` of $[\mathrm{ad}\ I; 0\ 0]$ to $\lvert\sigma\rvert = 30$, $J_l = \mathrm{Ad}\,J_r$ beyond |
| `sim3_jr_inv`, `sim3_jl_inv` | $\tau$ | `mp.inverse` of the above, the zeros of $[A\ 0\ 0; B\ C\ f; 0\ 0\ e]$ exact |
| `sim3_ad` | $(q, x, \sigma)$ | images of the basis under $\psi \mapsto (X\psi^\wedge X^{-1})^\vee$; cross-check SM.9's closed form |
| `sim3_act` | $(q, x, \sigma, p)$ | $sRp + t$; cross-check the quaternion sandwich. The eight ids see the $\sigma\times\theta$ grid `sigma:<σ>/theta:<θ>`, the rays `ray:<r>` and the large-$\sigma$ strata, four records each (a cell's $\sigma$ and $\theta$ drawn in its band as the `rho:*` cells' $\theta$, §4.4) (eight per ray), with `@f32` twins ([`0070`](./decisions/0070-sim3-a-structured-jacobian-and-a-series-on-delta.md), [`0071`](./decisions/0071-the-corpus-budget-is-64-mib.md)) |
| `sen3_exp_n{1,2,3}` | $\tau$ | `mp.expm` of the $(3+N)$-square hat matrix; the rotation as `so3_exp`'s quaternion series, asserted equal to the matrix's block |
| `sen3_log_n{1,2,3}` | $X$ | the $\tau$ with $\|\varphi\| \le \pi$ and $\mathrm{Exp}(\tau) = X$: `so3_log`'s $\varphi$, then $\rho_i$ solving $J_l(\varphi)\rho_i = x_i$ with $J_l$ the series of the same exponential's translation block; `mp.logm` of the $(3+N)$-square matrix is a test cross-check only, since it is wrong near $\pi$ |
| `sen3_ad_n{1,2,3}` | $X$ | images of the basis under $\sigma \mapsto (X\sigma^\wedge X^{-1})^\vee$ |
| `sen3_jr_n{1,2,3}`, `sen3_jl_n{1,2,3}` | $\tau$ | $\sum (\mp\,\mathrm{ad}_\tau)^n/(n+1)!$, as dense $(3+3N)$-square matrices |
| `sen3_jr_inv_n{1,2,3}`, `sen3_jl_inv_n{1,2,3}` | $\tau$ | `mp.inverse` of the above, the blocks off the diagonal and the first block column set to exactly 0 (the LU leaves rounding residue there; a dual matrix has no entry in them, `NUMERICS.md` §2.2), every other entry the LU's |
| `so2_exp` | $\theta$ | `mp.expm` of $\begin{bmatrix}0 & -\theta\\ \theta & 0\end{bmatrix}$, as the unit complex $(c, s)$ |
| `so2_log` | $z$ | the $\theta$ with $\lvert\theta\rvert \le \pi$ and $\mathrm{Exp}(\theta) = z/\lVert z\rVert$, by Newton's method on the complex exponential series ($z = (-1, \pm 0)$ is not sampled) |
| `se2_exp` | $\tau = [\theta; \rho]$ | `mp.expm` of the $3\times3$ hat matrix |
| `se2_log` | $X = (z, t)$ | `so2_log`'s $\theta$, then $\rho$ solving $V\rho = t$, $V$ the series of the same exponential's translation block |
| `se2_ad` | $X$ | images of the basis under $\sigma \mapsto (X\sigma^\wedge X^{-1})^\vee$ |
| `se2_jr`, `se2_jl` | $\tau$ | $\sum (\mp\,\mathrm{ad}_\tau)^n/(n+1)!$, as dense $3\times3$ matrices |
| `se2_jr_inv`, `se2_jl_inv` | $\tau$ | `mp.inverse` of the above |
| `solve_cubic` | $(a, b, c, d)$ | the three roots of the stored coefficients as `re`, `im`, ordered by $(\mathrm{Re}, \mathrm{Im})$: planted where the coefficients are exact, else `mp.polyroots` with `extraprec=300` ([`0056`](./decisions/0056-the-routines-d7-does-not-reach.md)) |
| `eig3` | $A$, symmetric | `mp.eigsy`: `lambda` ascending, `V` its eigenvectors as columns |
| `eig_sym_n{4,9,16,24,40,64}` | $A$, symmetric | `eig3`'s, at $n$; and `kappa`, $\kappa_2(D^{-1}AD^{-1})$ with $D = \mathrm{diag}(\sqrt{a_{ii}})$ where $A$ is positive definite (an exact $LDL^\top$), else 0, the scale of `NUMERICS.md` §11's relative reading ([`0111`](./decisions/0111-eig-sym-is-eig3-s-jacobi-at-general-n.md)) |
| `svd3` | $A$ | `mp.svd_r` in the signed convention: $U, V \in \mathrm{SO}(3)$, `sigma` with $\sigma_1 \ge \sigma_2 \ge \lvert\sigma_3\rvert$, $\operatorname{sign}\sigma_3 = \operatorname{sign}\det A$; zero singular values exact by the rank in rationals ([`0101`](./decisions/0101-svd3-is-one-sided-jacobi-on-eig3-s-rotation.md)) |
| `nearest_rotation` | $M$ | $U\,\mathrm{diag}(1, 1, d)V^\top$ from `mp.svd_r`, $d$ the exact sign of $\det M$ ([`0102`](./decisions/0102-the-nearest-rotation-takes-newton-where-it-is-well-posed.md)) |
| `so3_chordal_mean` | $(q_1 \dots q_n, w_1 \dots w_n)$, `q` the $4n$ stacked | ([`0122`](./decisions/0122-the-chordal-mean-returns-the-polar-eigenvalues.md) decision 6) `mp.svd_r` of $M = \sum_i w_iR(q_i/\lVert q_i\rVert)$, the exact sum of the stored samples in rationals ($R(q/\lVert q\rVert) = R_h(q)/\lVert q\rVert^2$, $R_h$ homogeneous): `q` the quaternion of $U\,\mathrm{diag}(1, 1, d)V^\top$, $d = \operatorname{sign}\det M$ exactly, and `lambda` $= (d\sigma_3, \sigma_2, \sigma_1)/W$, $W = \sum_iw_i$, ascending; a singular value zero by $M$'s rank is 0. Where the mean is not unique ($\sigma_2 + d\sigma_3 = 0$, decided in rationals as `nearest_rotation`'s) `q` is 0, no rotation being the reference, and $\lambda_1 = -\lambda_2$ exactly. Cross-checks: $\lambda^2$ the eigenvalues of $M^\top M/W^2$, $\operatorname{sign}\lambda_1 = \operatorname{sign}\det M$, $R(q)^\top M$ symmetric with the eigenvalues $W\lambda$, and `q` the top eigenvector of $\sum_iw_iq_iq_i^\top/\lVert q_i\rVert^2$ (`maths/svd3.md` PO.4(c)) |
| `so3_from_x_z` | $(x, z)$ | ([`0123`](./decisions/0123-a-rotation-from-an-axis-and-a-hint-reports-its-sine.md) decision 6) the definition on the stored inputs at 120 digits, $\hat x = x/\lVert x\rVert$, $\hat z$ the normalized $z - (z\cdot\hat x)\hat x$, $\hat y = \hat z\times\hat x$: `q` of $[\hat x\ \hat y\ \hat z]$, `sin` $= \lVert z\times x\rVert/(\lVert z\rVert\lVert x\rVert)$, `valid` in rationals (every input finite, $x \ne 0$, $z\times x \ne 0$); every output 0 where `valid` is 0. Cross-checks: $R(q)e_x \parallel x$, $R(q)e_z \perp x$ in the plane of $x, z$ on $z$'s side, $\sin^2\psi$ in rationals |
| `so3_from_x_z_jac` | $(x, z)$ | `Jx_r`, `Jz_r`, `Jx_l`, `Jz_l`: SO.17's calculus formula, the left blocks $R$ times the right; `sin`, `valid` as `so3_from_x_z`'s, the blocks 0 where `valid` is 0. Cross-check: `mp.diff` of the definition's rotation in each input coordinate, $\mathrm{vee}(R^\top\dot R)$ and $\mathrm{vee}(\dot RR^\top)$, to $10^{-60}$ of the block's size |
| `rq3` | $M$ | RQ.1's construction (`maths/rq3.md`) at 120 digits: `U` (zeros below), `R`, $u_{11}$'s sign checked against $\det M$ and the rank of $(m_2, m_3)$ decided in rationals, a dependent pair completed by `NUMERICS.md` §22's axis rule; `kappa_U`, `kappa_R` the 2-norms of RQ.6's linear map, 0 where it is not unique ([`0117`](./decisions/0117-rq-and-lq-are-gram-schmidt-twice-on-scaled-rows.md)) |
| `chol_n{3,6}` | $A$, symmetric | `valid` decided exactly by an $LDL^\top$ in rationals; `L` = `mp.cholesky`, zeros where `valid` is 0 |
| `chol_solve_n{3,6}` | $(A, b)$ | `mp.lu_solve` of the equilibrated system $DAD$, $D = \mathrm{diag}(A)^{-1/2}$ |
| `quat_renormalize` | $q$ | $q/\lVert q\rVert$, the projection `NUMERICS.md` §3.6 claims inside its band |
| `mat2_inverse_adj` | $A$, $2\times2$ | `det` and `inv` $= \mathrm{adj}(A)/\det$ of the stored entries in rationals, exactly; `inv` zeros where $\det = 0$ ([`0061`](./decisions/0061-mat2-keeps-its-adjugate.md)) |
| `gaussian_mahalanobis_se3`, `gaussian_mahalanobis_se23` | $(\mu, x, \text{side}, \Sigma)$ | `valid` as `chol`'s, exactly; $d^2 = \delta^\top\Sigma^{-1}\delta$ by `mp.lu_solve`, $\delta = x \ominus_{\text{side}} \mu$ by the geometric $\mathrm{Log}$ ([`0065`](./decisions/0065-a-gaussian-names-its-side-and-is-stored-symmetric.md)) |
| `real_sqrt`, `real_cbrt`, `real_acos`, `real_sin_cos`, `real_atan2`, `real_div`, `real_exp`, `real_expm1` | $x$; $(y, x)$; $(n, d)$ | the value and its calculus derivative(s), what `Dual` carries; `mp.diff` at a relative step is the cross-check. `real_exp` and `real_expm1` ([`0068`](./decisions/0068-real-owes-exp-and-exp-m1.md)) also hold $ve^{-x} = 1$, $d = v$ and $d - v = 1$, over strata reaching the overflow onset, the subnormal outputs of `exp` and the saturation of `expm1` |
| `real_round_from_f64` | $x$, binary64 in every stratum | $x$ rounded to nearest-even at the stratum's precision: $x$ itself, or `to_f32(x)` in an `@f32` stratum; `d` is 0, a `Dual` constant ([`0087`](./decisions/0087-real-rounds-a-runtime-f64.md)) |
| `so3_spline_{value,vel,acc,jerk}` | $(q_0 \dots q_{K-1}, u, h^{-1})$, `q` the $4K$ stacked, $K \in \{4, 5, 6\}$ | ([`0116`](./decisions/0116-the-spline-is-measured-before-it-ships.md)) $X = \hat q_0\prod_{j\ge1}\mathrm{Exp}(\lambda_j d_j)$ with $\lambda_j = \sum_{s\ge j}b_s$, $b_s$ the B-spline basis by Cox–de Boor's recursion in exact rationals (`NUMERICS.md` §21's integers are the cross-check), $d_j$ the **geometric** $\mathrm{Log}(\hat q_{j-1}^*\hat q_j)$ (`so3_log`'s route, never `mp.logm`), $\mathrm{Exp}$ mpmath's cosine and sine of the half angle; `omega` $= \omega h = 2\,\mathrm{vec}(q^*\,dq/du)$ and `alpha` $= \dot\omega h^2 = 2\,\mathrm{vec}(q^*\,d^2q/du^2)$, and ([`0120`](./decisions/0120-the-spline-owes-a-third-derivative.md)) `jerk` $= \ddot\omega h^3 = 2\,\mathrm{vec}(q^*\,d^3q/du^3 + (dq/du)^*\,d^2q/du^2)$, the derivatives by `mp.diff` in $u$, so no output reads $h$. A factor whose weight vanishes at $u$ to the output's order is left out, so a control no output reaches reads an exact 0. Cross-checks: §21's recursions at the working precision, with the quaternion series and `atan2`'s `Log`, and continuity across a knot to order $\min(K-2, 3)$ |
| `so3_spline_value_jac`, `so3_spline_vel_jac`, `so3_spline_acc_jac` | as `so3_spline_*` | `jac`, $3 \times 3K$: $[J_0 \cdots J_{K-1}]$, column $3m + k$ the `mp.diff` in $\epsilon$ of the output at $X_m\mathrm{Exp}(\epsilon e_k)$, the value right-trivialized ($2\,\mathrm{vec}(X^*X(\epsilon))$), the derivatives scaled as `so3_spline_*`'s. Cross-check: §21's forward and backward passes, $J_r^{-1}$ and $J_l^{-1}$ by `mp.inverse` of the series |
| `rn_spline_{value,vel,acc,jerk}` | $(p_0 \dots p_{K-1}, u, h^{-1})$, `p` the $3K$ stacked, $K \in \{2, \dots, 6\}$ | $p_0 + \sum_j\lambda_j(p_j - p_{j-1})$ and its $u$-derivatives `v` $= \dot ph$, `a` $= \ddot ph^2$, `j` $= \dddot ph^3$, exactly in rationals and rounded once. Cross-checks: $\sum_s b_s p_s$ on §21's integers, exactly; continuity across a knot |
| `rn_spline_value_jac`, `rn_spline_vel_jac`, `rn_spline_acc_jac` | as `rn_spline_*` | `k`, the scalar of each control's $k I$: $b_m$, $\dot b_m h$, $\ddot b_m h^2$, Cox–de Boor's. Cross-checks: $\lambda_m - \lambda_{m+1}$ on §21's integers, and the exact difference of the value at $p_m = e_1$ and $p_m = 0$ |
| `se3_spline_{value,vel,acc,jerk}` | $(q, x, u, h^{-1})$, `x` the $3K$ stacked | as `so3_spline_*` with `sen3_exp_n1` and `se3_geodesic`'s $\mathrm{Log}$: `q`, `x`; `twist` $= [\omega; R^\top\dot x]h$, the body twist rotation-first, and its derivative $[\dot\omega; R^\top\ddot x - \omega\times R^\top\dot x]h^2$, and its second derivative $[\ddot\omega; R^\top\dddot x - 2\,\omega\times R^\top\ddot x - \dot\omega\times v + \omega\times(\omega\times v)]h^3$, $v = R^\top\dot x$ |
| `rn_spline_gram` | $(K, r, h^{-1})$ | `g`, $K \times K$: $h^{1-2r}\int_0^1 b_s^{(r)}b_t^{(r)}\,du$ in exact rationals, rounded once. Cross-checks: §21's sum over $n_{s,p}n_{t,q}$, exactly; symmetric rows summing to 0; the 30-digit reference rounding as the exact value at both precisions. Scored by its distance in ulps from that rounding, a 0-ulp bar ([`0115`](./decisions/0115-the-spline-tables-are-exact-integers.md)) |

A `coeff_k`…`coeff_e`, `coeff_cos_half` or `coeff_r` record's outputs are `value` and `d_branch`:
the derivative with respect to the branch variable of `NUMERICS.md` §4 (θ² for `cos_half`), by
`mp.diff` at the exact real branch value of the exact input (θ², not `fl(θ·θ)`), binary64, or
binary32 in an `@f32` stratum (§4.4).

`coeff_series` is the one file that does not follow §4.2: one record per coefficient (the seven of
`NUMERICS.md` §4 and `cos_half`), `{"id","coeff","branch","prefactor","series"}` with sixteen
`"num/den"` terms in the branch variable, and no `stratum`, `in` or `out`. Its manifest `kind` is `series`; the conformance
harness, the envelope and the oracle runners read `kind: "corpus"` files only.

Series are summed until the term's norm is below $10^{-110}$ relative. Phase 2's `svd3`
(`mp.svd_r`) is owed; Phases 4–5 add their ids by the spec that needs them.

### 4.4 Strata (v1)

- `theta:1e-k`, $k = 12, \dots, 1$, and `theta:1e0` ($[1, \pi - 0.1)$): 64 samples each, $\theta$
  log-uniform in the decade, axis uniform on S².
- `theta:exact0` ($\varphi = 0$) and `theta:subnormal` (components $\sim 10^{-310}$).
- `theta:pi-1e-k`, $k = 1, \dots, 12$: 64 axes each. (`fl(π)` is below $\pi$ by
  $\approx 1.2\times10^{-16}$: there is no binary64 input with $\theta = \pi$ from $\varphi$.)
- `q:w0`: quaternions with $w = +0$ exactly.
- `theta:dense`: 200 points per decade over $[10^{-4}, 1]$ — switch-point continuity.
- `rho:1e-6`, `rho:1e-3`, `rho:1e0`, `rho:1e3`, `rho:1e4` (translation scale) crossed with
  $\theta \in \{10^{-8}, 10^{-4}, 10^{-1}, 1, \pi - 10^{-6}\}$ for SE_N(3), $N \in \{1, 2, 3\}$.
  Each cell is a stratum, `rho:1e4/theta=pi-1e-6`, and each record draws its $\theta$ in the
  cell's band: the offset from $0$, or from $\pi$, times $1 + 2^{-10}(2u - 1)$
  ([`0094`](./decisions/0094-a-grid-cell-is-a-band.md)). The SE_N(3) ids also see the
  `theta:*` strata at unit translation scale, all but `theta:dense`; `sen3_log` and `sen3_ad`, which take a quaternion,
  also see `q:w0` and `q:nonunit`. Each SE_N(3) stratum is 6 records, not 64: five dense matrices
  per record at 64 would be 190 MB. 6 is a budget trade-off (the family is 18 of the 50 MB; the
  rest is left for the later phases' ids), not the largest count that fits.
- `so2_*` see the $\theta$ strata above, each $\theta$ in both signs. `se2_*` see the SE_N(3) strata
  (`theta:dense` excluded), 8 records each, the sign of $\theta$ alternating, $\rho$ a random
  direction on $S^1$ at the scale. They have no `q:w0` or `q:nonunit` analogue (a non-unit $z$, or
  $c = 0$): a new stratum family starts as a decision record, so `so2_log`, `se2_log` and
  `se2_ad` see $z$ only as the rounded $(\cos\theta, \sin\theta)$, $\lvert\lVert z\rVert^2 - 1\rvert \le
  1.4\cdot10^{-16}$, and their renormalisation $z/\lVert z\rVert$ is exercised at that level only.
- `geo:consecutive`, `geo:generic`, `geo:near-pi`
  ([`0045`](./decisions/0045-two-phase-4-checks-cannot-be-taken-as-written.md) item 3): the
  geodesic ids' strata, 6 pose pairs each crossed with
  $t \in \{0, 10^{-9}, \tfrac14, \tfrac12, 1 - 10^{-9}, 1\}$ and 4 uniform on $(0,1)$, so
  60 records per stratum. A stratum fixes the **relative** rotation $\theta(d)$, not a pose's:
  `geo:consecutive` log-uniform in $[10^{-9}, 10^{-3}]$ with the relative translation at
  $\theta$'s own scale, so $\lVert d\rVert$ is that band times $\sqrt2$ — `tf_tree`'s
  kilohertz edge, where the relative motion is **below the ulp of the poses it is between**: at
  $\lVert x_0\rVert = 10^4$ and $\theta = 10^{-9}$ the stored $x_1 - x_0$ keeps about three
  digits, which is the regime and not a defect, the records being the geodesic between the two
  poses they hold. `geo:generic` is log-uniform in $[10^{-3}, \pi - 0.1]$ at unit relative
  translation, `geo:near-pi` is $\theta = \pi - 10^{-k}$, $k \in \{1,2,3,6,9,12\}$, one per
  sample: it **stops strictly below $\pi$ and that $k$ is its margin**, because at $\pi$ the two
  preimages give geodesics $O(1)$ apart, so the stratum measures conditioning and not agreement.
  $\lVert x_0\rVert$ cycles $1, 10^2, 10^4$ within **every** `geo:*` stratum (§4 asks
  `geo:consecutive` for $10^4$; giving the other two the same span costs nothing and is what
  `PHASE4.md` §5.2's left-invariance bound is measured against). $t = 0$ and $t = 1$ are kept and
  are the cheapest rows in the corpus: they catch an endpoint error no interior $t$ sees.
- `tx:<r>`, `tp:<r>`, $r \in \{1, 10^2, 10^4, 10^6\}$, and `generic` (`se3_inv_act`,
  [`0103`](./decisions/0103-the-inverse-action-has-its-own-jacobians.md)): $q$ uniform on $S^3$;
  `tx:<r>` draws the body-frame point, $\lVert x\rVert$ uniform in $[1, 10]$, the translation at
  $r\lVert x\rVert$ and $p = Rx + t$ rounded; `tp:<r>` draws $\lVert p\rVert$ uniform in
  $[1, 10]$ and the translation at $r\lVert p\rVert$, each in a uniform direction; `generic`
  draws $t$ and $p$ uniform in $[-10, 10]^3$. The two families are where `X.inverse() * p`
  cancels (value and right Jacobian; left Jacobian). 6 records each, as SE_N(3)'s, and the
  `@f32` twin of each: the same draws rounded once to binary32. Rounding $p$ moves $x$ by up to
  $2\sqrt3\,u r\lVert x\rVert$, so `tx:1e6@f32` holds its ratio to about 4% (measured 3.3%).
- `q:nonunit`: quaternions at $\|q\|^2 - 1 = \pm 2^{-45}$ (`Log`'s scale invariance, `from_*` normalization); its `@f32` twin at $\pm 2^{-19}$, which binary32 resolves (`0085`).
- `matrix:exact` (`so3_from_matrix`, [`0085`](./decisions/0085-from-matrix-is-measured-on-exact-rotations.md)):
  the 24 rotations that are signed permutation matrices, built from integers, so exact in both
  precisions. `so3_from_matrix` also has the `@f32` twin of every stratum, after all of them: the
  binary64 matrix rounded to binary32 (`theta:subnormal@f32` its own decade, as below).
- `<S>@f32` ([`0016`](./decisions/0016-f32-exact-strata-for-the-scalar-coefficient-ids.md)), for
  every stratum $S$ of `coeff_k`, `coeff_a`…`coeff_e`, `coeff_cos_half` and `coeff_r`, after all of
  them: $S$'s inputs rounded to nearest-even binary32 (`coeff_r`: $n$ and $w$ each), the reference
  recomputed at those inputs. `theta:subnormal@f32` is its own decade $[10^{-40}, 10^{-39})$
  (rounding $[10^{-310}, 10^{-309})$ gives 64 zeros); `theta:pi-1e-8`…`theta:pi-1e-12` round to one
  binary32, kept five times.
- `real_round_from_f64`'s ([`0087`](./decisions/0087-real-rounds-a-runtime-f64.md)): `x:generic` and `x:subnormal` in binary64;
  `x:generic@f32`, `x:tie@f32` (binary32 midpoints), `x:near-tie@f32` (a midpoint's binary64
  neighbour), `x:overflow@f32` (up to the edge $(2 - 2^{-24})2^{127}$, excluded) and
  `x:underflow@f32` (around and below the binary32 subnormals). **The one id whose `@f32` inputs
  are not binary32**: it converts a binary64, so its input is one at every precision, and its
  reference is the input at the stratum's precision rather than the function at a rounded input.
- The `cubic:*`, `eig:*`, `chol:*`, `renorm:*`, `x:*`, `yx:*` and `nd:*` strata of `0056`'s ids
  ([`0056`](./decisions/0056-the-routines-d7-does-not-reach.md) decision 2, which lists each):
  planted roots, spectra and conditioning, the drift band of `NUMERICS.md` §3.6, and `Dual`'s
  singular neighbourhoods, each with its `@f32` counterpart after every binary64 stratum, drawn
  from its own stream wherever binary32's range differs.
- `eig_sym_n{4,9,16,24,40,64}`'s ([`0111`](./decisions/0111-eig-sym-is-eig3-s-jacobi-at-general-n.md), [`0118`](./decisions/0118-eig-sym-reaches-n-64.md)):
  `eig:random`; `eig:gap-1e-k/{bottom,top}`, k = 1, 4, 8, 12 (1, 3, 5); `eig:cluster-{2,3}`, an
  exact m-fold eigenvalue; `eig:rank-def-{1,3}`, $BB^\top$ with integer $B$, exactly singular at
  both precisions; `eig:graded-1e-k`, $D\hat AD$ with a unit-diagonal $\hat A$ and a diagonal
  spanning $10^{-k}$, k = 4, 8, 16, 200 (4, 8, 30), the steepest below
  $\sqrt{\mathrm{tiny}}$, where `NUMERICS.md` §20 scales a pair; `eig:unit-diag-cond-1e-k`, a correlation matrix of
  condition number $10^k$ (Davies and Higham), k = 3, 6, 9, 12 (2, 4); `eig:diagonal`, with two
  exact ties; `eig:identity-multiple`; `eig:scale-{up,down}`, `eig3`'s. **32, 16, 4, 2, 1 and 1 records
  per stratum** at $n$ = 4, 9, 16, 24, 40, 64, and 64, 64, 64, 64, 32 and 16 in the deep tier: the
  code is one at every $n$, so the small $n$ carry the count and the large $n$ their size: 8.6 MB
  (`0111` decision 4) and 18.8 MB (`0118` decision 4).

- `rq3`'s ([`0117`](./decisions/0117-rq-and-lq-are-gram-schmidt-twice-on-scaled-rows.md) decision 9): `rq:random`; `rq:diagonal` and `rq:triangular`, bit-exact, reading
  only the 30-digit reference's rounding; `rq:near-triangular-1e-k`, k = 4, 8, 12 (2, 4, 6); `rq:near-identity-1e-3`;
  `rq:parallel-1e-k`, k = 2, 4, 8, 12, 16 (2, 4, 6, 7), the last at rounding, where Kahan's test
  decides; `rq:row-graded`, `rq:row-spread` ($10^{\pm150}$; $10^{\pm18}$), `rq:col-graded`;
  `rq:near-singular-1e-k`, k = 4, 8, 12 (2, 4, 6); `rq:negative-det`; `rq:rank-bottom`;
  `rq:zero` (4); `rq:rotation`; `rq:scale-{up,down}`. 16 records per stratum, 32 for `rq:random`,
  64 in the deep tier.

- `so3_chordal_mean`'s ([`0122`](./decisions/0122-the-chordal-mean-returns-the-polar-eigenvalues.md)
  decision 6), each named value its own stratum, the others fixed: every weight 1 but
  `w:graded`'s. `spread:<t>`, $t \in \{0, 10^{-8}, 10^{-4}, 10^{-1}, 1\}$: $n = 16$ rotations
  $C\,\mathrm{Exp}(a_ie_i)$ about a Haar centre $C$, $e_i$ uniform on S², $a_i$ uniform in $[0, t]$
  (`spread:0` is $n$ copies of $C$). `n:<n>`, $n \in \{1, 2, 8, 64\}$: that cluster at
  $t = 10^{-2}$. `gap:1e-6`: $n = 4$ rotations $Q\,R_z(t_i)\,Q'$, $Q, Q'$ Haar, $t_i = t_0 + 2\pi i/4$
  with $t_0$ moved by $2\arcsin g$: $\sigma = (4, 2g, 2g)$, $d = 1$, so $\lambda_1 + \lambda_2 = g = 10^{-6}$
  to the rounding ($10^{-16}$ relative; $3\%$ at binary32). `gap:0`: exactly non-unique sums of
  Hurwitz units (components $0, \pm\frac12, \pm1$, exact at both precisions), $\{1, k\}$ and
  $\{1, \omega, \omega^2\}$ (rank 1, $\omega$ the turn by $2\pi/3$ about the diagonal),
  $\{1, i, j\}$ ($\sigma = (1, 1, 1)$, $d = -1$) and $\{1, i, j, k\}$ ($M = 0$), each left and right
  multiplied by a Hurwitz unit, each sample's sign drawn. `det:neg`: four records of the three
  half turns $\{i, j, k\}$ so multiplied ($M = -QQ'$, not unique), then three Haar rotations
  drawn until $\det M < 0$ in rationals. `w:graded`: the $t = 10^{-1}$ cluster, the first weight
  1 and the others log-uniform in $[10^{-12}, 1]$. `qsign`: the `n:16` cluster at $t = 10^{-2}$
  with every odd sample's quaternion negated. **12 records per stratum**, 64 in the deep tier,
  then the `@f32` twin of each, the same draws rounded once to binary32: 336 records, 0.66 MB.

- `so3_from_x_z`'s and `so3_from_x_z_jac`'s ([`0123`](./decisions/0123-a-rotation-from-an-axis-and-a-hint-reports-its-sine.md)
  decision 6), one shared catalogue: `psi:<p>`, $p \in \{10^{-12}, 10^{-8}, 10^{-4}, 10^{-1}, \pi/2,
  \pi - 10^{-4}, \pi - 10^{-8}\}$ ($x$ uniform on S² at a norm uniform in $[\frac12, 2]$, $z$ at the
  angle $p$ from it before rounding, its norm likewise); `scale:{x,z}:1e{-150,150}` and
  `scale:both:1e150` (the pair at $\psi = 0.7$, the named input scaled); `exact:parallel`
  ($z = rx$ exactly, $x$ of integers below $2^{10}$ times a power of two, $r$ a power of two on even
  records and an odd integer over one on odd records, its sign drawn); `exact:zero-x`,
  `exact:zero-z` (signed zeros drawn); `nonfinite` (one input entry `nan`, `inf` or `-inf`,
  cycling over the six slots: the corpus's only non-finite inputs, spelled as `float.hex` spells
  them, the answer expected non-finite, `NUMERICS.md` §11). **12 records per stratum**, 64 in the
  deep tier; the binary32 strata are `psi:{1e-6, 1e-4, 1e-1, pi/2, pi-1e-4}`,
  `scale:{x,z}:1e{-30,30}`, `scale:both:1e30` and the twins of the four exact ones: 360 records
  per id, 0.59 MB for both.

- The spline ids' ([`0116`](./decisions/0116-the-spline-is-measured-before-it-ships.md)
  decision 2), one axis at a time off one default cell, `inc:generic`: every increment
  $\lVert d_j\rVert$ (the rotation angle for SE(3)) log-uniform in $[10^{-3}, 1)$, $u$ uniform on
  $[0, 1)$, $h = 1$. `inc:tiny` (log-uniform in $[10^{-10}, 10^{-8})$, the series arms),
  `inc:large` ($[2.5, \pi - 10^{-3})$), `inc:near-pi` ($\pi - 10^{-6}(1 - 2^{-10}v)$, `pi-1e-6`'s
  band below $\pi$) and `inc:mixed` (one tiny and one large increment on slots that move with the
  record, the rest generic; at $K = 2$ tiny then large) move the increments; `u:0`, `u:half` and
  `u:1-ulp` ($1 - 2^{-53}$, and $1 - 2^{-24}$ in the `@f32` twin, drawn there) move $u$; `h:1e-3`
  and `h:1e3` move $h^{-1}$ to $10^3$ and $10^{-3}$ rounded. `rn_spline_*` take `inc:generic`,
  `inc:large`, `inc:mixed` and the $u$ and $h$ strata. **6 records per stratum** ($K$ cycling
  through the id's orders), 64 in the deep tier, then the `@f32` twin of every stratum on the
  same streams. The controls are **formed, never drawn**: outward from an anchor (Haar on $S^3$,
  a unit translation or point), $X_j = X_{j-1}\mathrm{Exp}(d_j)$ forward and
  $X_{j-1} = X_j\mathrm{Exp}(-d_j)$ backward, each rounded before the next, so a record holds the
  increments its stratum names up to its roundings. The anchor is the left end of the tiny
  increment where there is one, and in an `@f32` twin with a tiny increment it is one of
  $\pm1, \pm i, \pm j, \pm k$ (the origin for a point or a translation): a Haar-random binary32
  neighbour of $X\mathrm{Exp}(d)$ would move $d$ by about $u = 6\times10^{-8}$, more than the
  $10^{-8}$ the stratum names, where a product with one of those permutes and signs the
  components of $\mathrm{Exp}(d)$, which round alone. `inc:near-pi@f32`'s rounded increments are
  $\pi - 9.8\times10^{-7}$ to $\pi - 1.03\times10^{-6}$. `rn_spline_gram`'s strata are
  `h:2^-10`, `h:1` and `h:2^10`, each one record per $(K, r)$, $r \in \{1, 2\}$, $r \le K - 1$,
  and their `@f32` twins: exact at both precisions.

Corpus v1 stays under 100 MiB uncompressed, every tracked file under `conformance/corpus/`, and
`cargo xtask lint` checks it ([`0071`](./decisions/0071-the-corpus-budget-is-64-mib.md),
[`0110`](./decisions/0110-the-corpus-budget-is-80-mib-and-checked.md), [`0118`](./decisions/0118-eig-sym-reaches-n-64.md)); a family that would exceed it reduces its
sample count by an edit to this list, never silently.

## 5. The conformance harness

**NORMATIVE.**

- **Subjects.** `xtask::conformance::Subject` has `name()`, `supports(fn_id)`, and
  `eval(fn_id, &Record, Precision) -> Output`. In-process subjects: `helicoid` (Phase 3 onward),
  `seeded:<defect>` (§10). Oracles are out of process (§7).
- **Metrics:** `NUMERICS.md` §11, per record; aggregated per `(fn, stratum, precision, subject)`.
- **Result CSV:** `fn,stratum,precision,subject,subject_version,n,max_u,p99_u,argmax_id,nonfinite,git_rev`.
- `just conformance` prints the table sorted by `max_u` descending and fails on any `nonfinite > 0`.
- `cargo xtask compare --a X --b Y` pairs two in-process subjects record by record and prints a
  direction, a sign test and the per-record ratio per stratum, per id and pooled
  ([`0038`](./decisions/0038-a-program-comparison-is-not-a-bar.md) decision 4,
  [`0078`](./decisions/0078-a-comparison-drops-ties-and-prints-both-maxima.md)); it is not a bar,
  writes no result CSV and touches no baseline, so the schema above is unchanged.

## 6. The threshold sweep

**NORMATIVE** ([`0004`](./decisions/0004-switch-points-are-generated-not-typed.md)).

- **Scope.** Every coefficient in `NUMERICS.md` §4, plus SE(2)'s $\alpha, \beta$; each for `f64`
  and `f32`.
- **Grid.** Series terms $m \in \{1, \dots, 16\}$ — the corpus's own series length (§4.3) — and the
  switch point in the branch variable on a log grid of 64 points per decade spanning
  $z \in [10^{-16}, 10]$, from the integer 64th root of a power of ten so that a point is exact at
  both precisions ([`0016`](./decisions/0016-f32-exact-strata-for-the-scalar-coefficient-ids.md)
  item 3). **The grid spans the domain and the selection rule stops below it**
  ([`0039`](./decisions/0039-the-sweeps-grid-stops-below-its-own-optimum.md) item 7): a switch at
  or above $\pi^2$, the top of `NUMERICS.md` §12's range, is refused. A grid is a geometric object
  and a domain is a semantic constraint; keeping the bound in the rule means a later domain change
  does not reshape the grid.
- **Objective (stage 1).** For each candidate, the max over `theta:dense` and all `theta:*` strata
  of max(value error, derivative error), where the derivative is `Dual<S, 1>` through the candidate
  and the reference is `mp.diff`. Minimize it; ties go to fewer terms, then to the larger switch
  point (the series arm is the cheaper one).
- **The second arm (stage 2).** A series arm's term count is set by the largest branch variable it
  serves and paid by the smallest, so **one arm makes every input pay the hardest one's price**
  ([`0039`](./decisions/0039-the-sweeps-grid-stops-below-its-own-optimum.md) item 5) — measured at
  1.87x the catalogue's corpus-weighted term count at binary64 and 1.99x at binary32 under the rule
  below, and at **1.14x to 4.25x** of its latency at near-identity `theta`
  ([`0047`](./decisions/0047-the-second-arm-is-admitted-by-agreement-not-by-the-objective.md)).
  Each `Switch`
  therefore carries a **second**, shorter arm: the first $m_0$ terms of the same series, taken below
  a second switch $z_0$.

  It is searched **after** the objective and never with it, because it cannot change the objective —
  a maximum the long arm already attains wherever it is selected, which a shorter arm underneath can
  only raise (item 6). A joint minimization returns a degenerate answer that reads as "a second arm
  buys nothing". So:

  1. stage 1 is the search above, unchanged;
  2. stage 2 takes stage 1's $(m, z)$ and finds the **cheapest prefix that agrees with the whole arm
     to the bit** — the largest grid point $z_0$ such that at every grid point and every corpus
     record below it the two arms give the same bits, in the value and in $\mathrm{d}/\mathrm{d}z$
     alike ([`0047`](./decisions/0047-the-second-arm-is-admitted-by-agreement-not-by-the-objective.md)
     item 1). "Holds the objective" is implied and is **not** the rule: the objective is one maximum
     and a bar is per stratum, and a prefix admitted by the objective alone was measured raising an
     individual record by up to **50224x** for 6-9% less cost.

  Minimize the corpus-weighted term count at **one term, one unit** over $m_0$, `O(m · n)` over a
  prefix maximum — there is no `grid²` (item 10). A timed cost model would make the generated file a
  function of the host and break D16. A second arm is a switch **and** a shorter prefix or neither;
  "neither" is a second switch of `0`, which no branch variable is below.

  The second arm is `helicoid::coeffs`' alone: `xtask/src/seeded`'s generated file keeps one arm,
  because a seeded twin of a prefix that is bit-identical by construction validates nothing
  (`0047` item 6).
- **Feasibility is reported with the objective, and a boundary optimum is not a result.** The two
  limits above are jointly binding — neither alone gets the worst swept row below 1846 $u$, both
  together reach 94.5 — so an objective quoted without the box it was found in reads as an optimum
  when it may be the edge ([`0039`](./decisions/0039-the-sweeps-grid-stops-below-its-own-optimum.md)
  items 2, 8, 9). Therefore: a choice on the grid's **first** point **fails the run**, because the
  search space is too small and nothing in the result would say so; a choice on the last point
  below $\pi^2$ is the **domain** binding and is printed; a choice at $m = 16$ is the **term cap**
  binding and is printed; and every generated switch carries its grid span, its term cap and which
  limit it sits against.
- **Prior.** `tf_tree` D12 (θ < 0.1, four terms, one switch for $a$, $b$, $c$) is evaluated as a
  named candidate and reported beside the generated choice.
- **Generated file.** `crates/helicoid/src/coeffs/generated.rs`:

  ```rust
  // @generated by `cargo xtask thresholds` from conformance/sweeps/thresholds.csv — do not edit.
  // Source sweep rev: sha256 <of the CSV>.
  // Source series: conformance/corpus/coeff_series.jsonl, sha256 <of the file>.

  // Objective (max u): value 1.9, derivative 3.4.
  // Feasibility: grid [1e-16, 1e1] of 64 per decade searched below π², terms <= 16; binding: none.
  // Second arm: 3 terms, 11735 term-units of corpus against 22087.
  pub(crate) const B_F64: Switch<f64, 5> = Switch::first(
      f64::from_bits(0x3f8d_...), // θ² < 1.44e-2
      f64::from_bits(0x3f67_...), // θ² < 2.84e-3
      3,
      &SWEPT_B_F64,
  );

  pub(crate) const SWEPT_B_F64: [f64; 16] = [1.6666666666666666e-1, /* correctly rounded rationals */ ];
  ```

  Each switch is preceded by its objective **and** its feasibility and second-arm lines, as above.
- **The reference at each switch.** `conformance/corpus/coeff_switch_ref.jsonl` holds the true
  value and $\mathrm{d}/\mathrm{d}z$ of every coefficient at **every grid point**, at 30 digits,
  recomputed at 150. `docs/maths/coefficients.md` CO.12 bounds the jump between a coefficient's two
  arms at its switch by the sum of the arms' errors there, and sampling that right-hand side at the
  two corpus records bracketing the switch understates it by up to 3.5x — the exact arm's error is
  a sawtooth, swinging 195x over 0.8% of $\theta$, so no density of records makes a point sample a
  bound. A reference at every grid point is a reference at every switch the sweep can return and is
  a function of the grid alone, never of the sweep, which keeps `just corpus-check` independent of
  `just thresholds`.

  Switch points are emitted as bit patterns with a decimal comment; series coefficients as
  correctly-rounded literals of the exact rationals, separately per precision (no `f64 → f32`
  double rounding). The eight swept terms sit beside the `Switch`es, not inside them: the sweep
  reads only those, a function of the corpus, so the file is a fixed point of the tool (a second
  run writes the same bytes) and a corpus whose series changed is found stale before sweeping. The
  revision is a SHA-256, not a git revision, which cannot name its own commit.
- **Drift gate.** `just thresholds-check` reruns the sweep and fails on any difference.
- **Phase 1 wiring.** The tool is built and validated against `xtask::seeded` kernels (a correct
  one and the §10 defects). Phase 3 points it at `helicoid::coeffs` through the private `__sweep`
  feature, so **the code measured is the code shipped**.

## 7. Oracle runners

**NORMATIVE.**

- **File protocol.** A runner reads corpus JSONL for the function ids it supports and writes
  `{"id":…,"out":{…}}` with hex-float outputs; the harness computes metrics. In binary64 it
  answers every record; asked `--precision f32`, it answers the `@f32` records alone, computing in
  binary32, or it is a runner that answers binary64 only and is never asked
  ([`0077`](./decisions/0077-an-oracle-answers-at-the-precision-it-is-asked.md)). Convention conversion
  happens inside the runner, in functions named after the foreign convention
  (`sophus_to_helicoid_tangent`, `gtsam_pose3_to_helicoid`), each with a hand-computed unit test.
- **Runners.** A runner answers every id its oracle exports and the corpus holds, on every stratum
  of the file: selecting strata would make a paired comparison the runner's choice. `runners/sophus_rs` (pinned version):
  SO(3)/SE(3) `exp`/`log`, any exposed Jacobians. `docker/oracles/sophus` (Sophus C++, and
  `eig3` by the image's Eigen `SelfAdjointEigenSolver`,
  [`0083`](./decisions/0083-eig3-is-also-judged-against-eigen.md)),
  `manif` (header-only, small C++ runner), `gtsam` (`Rot3`/`Pose3` `Expmap`/`Logmap` and their
  derivatives), `basalt` (basalt-headers' splines,
  [`0116`](./decisions/0116-the-spline-is-measured-before-it-ships.md) decision 4).
- **Independence.** An oracle is independent of `helicoid`: a consumer migrating onto it is not
  one ([`0107`](./decisions/0107-the-consumer-is-not-an-oracle.md)).
- **Pinning.** Every runner pins its oracle; the envelope records oracle versions.
- **Oracles may be wrong.** Their errors are recorded; a stratum where every oracle is bad does not
  lower the bar — the baseline governs.

## 8. The envelope and the bars

**NORMATIVE.**

- **Domination.** For every `(fn, stratum, precision)` with at least one oracle row:
  `helicoid.max_u ≤ min(oracle.max_u)`, ties passing, or the excess is not resolved: the paired
  swap test on `T = max c − max o` over the records both scored does not reject exchangeability at
  `p ≤ 0.001` (enumerated to 16 records, `2^16` seeded `splitmix64` draws above). An unresolved
  excess is listed with its `p`, never dropped. A stratum under 10 records cannot resolve one and
  is judged on the deep tier (`just corpus-deep`, `just conformance-deep`, `just envelope
  --deep`). `conformance` writes each result CSV's per-record errors beside it,
  `<name>.records.csv`; nothing else reads them
  ([`0088`](./decisions/0088-the-domination-bar-must-tell-worse-from-equal.md)).
- **No-regress.** `helicoid.max_u ≤ baseline.max_u`, compared **exactly** (D16 makes outputs
  deterministic). A PR that improves a max updates `conformance/baseline/` in the same PR with
  `just envelope --bless`; the diff is reviewed.
- **Coverage.** Every function id named in `NUMERICS.md` or `API.md` §3 has a corpus file once its
  phase lands; `xtask envelope` fails otherwise.
- **Evidence.** `--bless` regenerates `docs/evidence/ENVELOPE.md` (`@generated`): per function and
  stratum, helicoid's max and p99, the best oracle and its version.

## 9. Bench harness and gate

- `criterion` (pinned) in `crates/helicoid/benches` from Phase 3, fixtures by stratum
  (near-identity, generic, near-π).
- `cargo xtask bench-gate`: interleaved baseline/candidate runs, paired bootstrap 95% CI of the
  ratio; **fail when the whole CI lies above $1 + \delta$**, with $\delta$ the host's A/A noise
  floor measured by `bench-gate --aa` and recorded in `baseline/HOST.md`. A measured floor, not an
  asserted percentage.
- Oracle rows (sophus-rs) are **reported, never gated**.

## 10. Seeded-defect validation

**NORMATIVE.** `just conformance --self-test` runs every planted defect as a subject and **fails if
any is not detected** by its named mechanism.

| Planted defect (`xtask/src/seeded/`) | Must be detected by |
|---|---|
| `b` by its definition, no series | error curve in `theta:1e-8`…`1e-2` fits $\theta^{-p}$ with $p \in [1.8, 2.2]$ |
| `c` with switch $10^{-8}$ and two terms | sweep ranks it dominated; envelope fails against the correct seeded kernel |
| `Log` via `acos` of the trace | `theta:1e-k` and `theta:pi-1e-k` max ≥ $10^7\,u$ |
| SE(3) `Exp` reading the tangent translation-first | every `rho:*` stratum fails |
| `Q` with $-\tfrac12\rho^\wedge$ | `sen3_jr*` fails; `Dual` comparison fails |
| one `sqrt` of $\theta^2$ above the branch, no safe argument, the series arm at the rebuilt $\theta\cdot\theta$, under `Dual` ([`0020`](./decisions/0020-dual-sqrt-at-zero-keeps-its-derivative.md)) | `nonfinite > 0` in `theta:exact0` |
| `Log` without the $w < 0$ flip | the negated-quaternion half of every `so3_log` stratum fails |
| $\Gamma_2$ built from $\Gamma_1$'s coefficients, $\tfrac12 I + aW + bW^2$ ([`0064`](./decisions/0064-the-integrated-exponentials-reuse-the-swept-switches.md)) | every `so3_gamma2` stratum whose smallest $\theta$ is at least $12\,288\,u$ reads more than $1024\times$ the clean max, at `f64` and `f32` (`xtask/src/conformance/selftest_gamma.rs`) |
| S²'s $\varsigma$ by the sign bit, `copysign(1, n_z)` ([`0063`](./decisions/0063-the-sphere-reads-its-sign-by-comparison-and-is-held-unit.md) decision 1) | both `s2:nz0` strata of `s2_retract` and `s2_local` read more than $1024\times$ the clean max, at `f64` and `f32`, and every other S² stratum reads the clean max to the bit (`xtask/src/conformance/selftest_s2.rs`) |
| `NUMERICS.md` §8's ratio as first worded, $r(s^2, w)$ for $\tfrac12 r(s^2, w)$ (`0063` decision 3) | every `s2_local` stratum where $1024\times$ the clean max is below $1/u$ reads more than that ([`0067`](./decisions/0067-the-sphere-takes-plane-coordinates-and-both-precisions.md)) |
| Sim(3)'s scale ignored in $\mathsf V$, $\mathrm{Exp}$'s translation as SE(3)'s $J_l(\varphi)\rho$ ([`0070`](./decisions/0070-sim3-a-structured-jacobian-and-a-series-on-delta.md)) | every `sim3_exp` stratum whose smallest $\lvert\sigma\rvert$ puts $\lvert\sigma\rvert/4$ above $1024\times$ the clean max reads more than that, at `f64` and `f32` (`xtask/src/conformance/selftest_sim3.rs`) |
| $J_r$'s scale column with its sign flipped ([`0070`](./decisions/0070-sim3-a-structured-jacobian-and-a-series-on-delta.md)) | every `sim3_jr` stratum where $1024\times$ the clean max is below $1/u$ reads more than that |
| The spline's $\lambda_j$ from the non-cumulative basis $b_j$ ([`0116`](./decisions/0116-the-spline-is-measured-before-it-ships.md) decision 5) | every `so3_spline_value` and `rn_spline_value` stratum but `inc:tiny@f32` reads more than $1024\times$ the clean max (at least 1), the clean max the seeded spline's (`xtask/src/seeded/spline.rs`) on the same stratum (`xtask/src/conformance/selftest_spline.rs`) |
| $-J_r^{-1}(d_j)$ for $-J_l^{-1}(d_j)$ in $\partial d_j/\partial\delta_{j-1}$ (`0116`) | every `so3_spline_value_jac` stratum but `inc:tiny@f32` reads more than $1024\times$ the clean max |
| the `ad` term of the $\dot\omega$ recursion with its sign flipped (`0116`) | every `so3_spline_acc` stratum but `inc:tiny` and `inc:mixed` (and their twins) reads more than $1024\times$ the clean max |
| $\mathrm{Ad}_{A_j}$ for $\mathrm{Ad}_{A_j^{-1}}$ (`0116`) | every `so3_spline_vel` stratum but `inc:tiny` and `inc:mixed` reads more than $1024\times$ the clean max |
| $\ddot\lambda$ without its $h^{-2}$ (`0116`) | `h:1e-3` and `h:1e3` of `so3_spline_acc` and `rn_spline_acc`, and their twins, read more than $1024\times$ the clean max; every other stratum, all at $h = 1$, reads the clean max to the bit |
| $\dot\omega^{(j)}$ without its 2 in the jerk's $\mathrm{ad}(d_j)$ argument ([`0120`](./decisions/0120-the-spline-owes-a-third-derivative.md)) | every `so3_spline_jerk` stratum but `inc:tiny` (and its twin) reads more than $1024\times$ the clean max |
| $\dddot\lambda$ without its $h^{-3}$ (`0120`) | `h:1e-3` and `h:1e3` of `so3_spline_jerk` and `rn_spline_jerk`, and their twins, read more than $1024\times$ the clean max; every other stratum reads the clean max to the bit |
| the chordal mean's conditioning read from `svd3`'s $(\lvert\sigma_3\rvert, \sigma_2, \sigma_1)/W$, without $d$ ([`0122`](./decisions/0122-the-chordal-mean-returns-the-polar-eigenvalues.md) decision 6) | `det:neg` of `so3_chordal_mean` reads more than $1024\times$ the clean max (at least 1), at `f64` and `f32`, the clean max the seeded composition's (`xtask/src/seeded/chordal.rs`, `xtask/src/conformance/selftest_chordal.rs`) |
| the chordal mean as the normalized weighted sum of the quaternions (`0122`) | `qsign` of `so3_chordal_mean` reads more than $1024\times$ the clean max, at `f64` and `f32` |
| the frame's $\hat y = \hat x\times\hat z$, left-handed ([`0123`](./decisions/0123-a-rotation-from-an-axis-and-a-hint-reports-its-sine.md) decision 6) | every `psi:*` and `scale:*` stratum of `so3_from_x_z` reads more than $1024\times$ the clean max (at least 1), at `f64` and `f32`, the clean max the seeded §23's (`xtask/src/seeded/frame.rs`, `xtask/src/conformance/selftest_frame.rs`) |
| the frame by the definition as written, one projection (`0123`) | `psi:1e-8` (`psi:1e-6@f32`) of `so3_from_x_z` reads more than $1024\times$ the clean max, by the exact axis $R(\hat q)e_x$ |
| $c = z\times\hat x$ for $z'\times x'$ (`0123`) | `exact:parallel` of `so3_from_x_z` reads more than $1024\times$ the clean max, at `f64` and `f32`, by the mask |
| a Gram matrix without its $h^{1-2r}$ (`0116`) | `rn_spline_gram` misses its 0-ulp bar at $h \ne 1$ and meets it at $h = 1$, at both precisions; the clean Gram meets it everywhere |
