# helicoid — Phase 7 Implementation Specification: Continuous Time (`helicoid-spline`)

> **Opened by [`0113`](./decisions/0113-phase-7-opens-for-a-calibration-consumer.md)**, which answers
> [`0011`](./decisions/0011-continuous-time-waits-for-a-consumer.md)'s gate for a calibration
> consumer. The formulas are `NUMERICS.md` §21; the records are `0112`–`0116`.

## 0.0 Implementation status

| Area | Status |
|---|---|
| Gate: a consumer record names the problem | Met ([`0113`](./decisions/0113-phase-7-opens-for-a-calibration-consumer.md)) |
| Gate: groups, knots, order, derivatives, precision, problem size, latency budget | Met (`0113` decision 1) |
| Gate: §3.2, baseline parity | Met (`0113` decision 2: no parity spline) |
| Gate: the core owes nothing new | Met, but `Jac::add`, `Jac::scale` ([`0112`](./decisions/0112-a-jacobian-sums-by-name.md)) and `ProductJac::{from_blocks, blocks}` ([`0125`](./decisions/0125-a-spline-s-kernel-is-chosen-per-group.md)), none spline-shaped |
| `Jac::add`, `Jac::scale` on every impl (`0112`) | Done (#227) |
| Corpus ids, references, seeded defects ([`0116`](./decisions/0116-the-spline-is-measured-before-it-ships.md)) | Done (#230): 16 ids, 1.75 MiB; all six defects detected as decision 5 states, at both precisions |
| Crate, `Order`, `Weights`, tables, `derivative_gram`, twins ([`0114`](./decisions/0114-a-spline-evaluates-the-window-it-is-handed.md) step 1, [`0115`](./decisions/0115-the-spline-tables-are-exact-integers.md)) | Done (#226) |
| `Segment`: value and kinematics (`0114` step 2) | Done (#226) |
| `JacSegment`: control Jacobians, both sides (`0114` step 3) | Done (#228) |
| Shipped subject answers the spline ids (`0114` step 4) | Done (#231): every id at both precisions; at most 9.69 `u` (binary64) and 8.50 `u` (binary32) on the committed tier |
| `basalt-headers` oracle (`0116` step 3) | Done (#233): answers the 16 `0116` spline ids at binary64; Jacobians and Gram on the integer-nanosecond records. No resolved domination failure on the committed tier; 28 strata where `helicoid`'s max is above basalt's (at most 2.63×) wait for `--deep` |
| Kernel per group: `SplineGroup`, `Cumulative`, `Pair` ([`0125`](./decisions/0125-a-spline-s-kernel-is-chosen-per-group.md) step 1) | In review: every digest unchanged; `Product<SO3, R3>` is its factors bit for bit |
| `Linear` on Rⁿ (`0125` step 2) | In review: `rn_spline_value` and `rn_spline_*_jac` digests move; Rⁿ Jacobians 2.3–3.2× fewer instructions |
| Bench rows and baseline (`0116` step 4) | Partial: criterion bench rows in `crates/helicoid-spline/benches/spline.rs` (#229); initial baseline awaits a quiet host A/A run |
| Third derivative as a primal ([`0120`](./decisions/0120-the-spline-owes-a-third-derivative.md)) | Partial: `helicoid-spline` jerk kernel, `reference::spline_kinematics`, `API.md` §3.1, `NUMERICS.md` §21, `docs/maths/splines.md` BS.9, 3 corpus ids (`{so3,rn,se3}_spline_jerk`), both seeded defects, shipped subject, and `kin3` bench rows are **Done** (#247: at most 7.95 `u` at binary64 and 6.29 `u` at binary32 on the committed tier, and all existing determinism digests unchanged). Remaining: `basalt-headers` oracle support (`0120` step 4) |

## 1. What the core already owes

`Ad`, `ad`, `Jr`, `Jr⁻¹`, `Jl`, `Jl⁻¹` on every group (Phase 3); geodesics and Jacobians (Phase 4);
`Dual` through all operations (Phase 2). The additions are `0112`'s named Jacobian sum and scale and
`0125`'s `ProductJac::{from_blocks, blocks}`. No spline-shaped hook is added to the core: which
evaluation a group takes is `helicoid-spline`'s `SplineGroup` (`0125`).

## 2. Scope

**NORMATIVE.** As `0114`:
- the crate `helicoid-spline`, under `0007`'s budget: `helicoid` and `helicoid-linalg` only;
- uniform cumulative B-splines of order `K = 2..6`, with exact basis tables computed at compile time
  (`0115`);
- generic over `LieGroup`, so that SE(3) and `Product<SO3, R3>` share one implementation;
- value, body velocity and body acceleration by Sommer et al.'s recursions, with `O(K)` control
  Jacobians on either side;
- the third derivative (`ω̈`, `p⃛`) as a primal value, with no control Jacobian
  ([`0120`](./decisions/0120-the-spline-owes-a-third-derivative.md)).

Verification is `0116`'s: the corpus ids, mpmath references, basalt-headers, seeded defects and bench
rows.

## 3. Design questions

All six are answered in `0113` decision 2. Third derivatives are answered by `0120`.
Non-uniform knots and Gaussian-process priors stay gated by `0011`, each until a consumer asks.
