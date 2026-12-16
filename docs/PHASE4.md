# helicoid — Phase 4 Implementation Specification: Geodesics and the `tf_tree` Migration

> **Companions:** `docs/NUMERICS.md` §10, [`0010`](./decisions/0010-seeded-from-tf-tree-math.md),
> and — in the `tf_tree` repository — `docs/PROJECT.md` D5, D12, D13, D14 and `docs/PHASE1.md` §3.

**Deliverable:** geodesics on every group, their Jacobians and velocity, the dual-quaternion fast
twin for SE(3), the invariance tests; and everything a `tf_tree` decision record needs to move
`tf_tree_math` onto `helicoid`: the parity table, the envelope, the bench evidence. Sections marked
**NORMATIVE** are requirements.

## 0.0 Implementation status

| Area | Status |
|---|---|
| `LieGroup::geodesic`, reference twin (§1) | **Done** (§1.1, §1.3). `SO3::geodesic` overridden with GE.14's two-arm switch ([`0050`](./decisions/0050-the-geodesic-s-denominator-is-the-whole-domination-gap.md), [`0051`](./decisions/0051-two-arms-on-the-switch-the-sweep-already-chose.md)), short arm written out ([`0059`](./decisions/0059-the-short-arm-is-written-out.md)). `Product` delegates per factor. Verified via `laws::geodesic`. |
| SE(3) dual-quaternion fast twin (§1.2) | **Done** ([`0054`](./decisions/0054-the-screw-twin-takes-two-arms-in-the-world-frame.md)). `SE3::geodesic` overridden with `SO3::geodesic` + two-arm world-frame translation (GE.15); verified via `se3_geodesic_matches_reference`, `laws::geodesic`, and `bench-gate`; `N ≥ 2` keeps the provided body. |
| `geodesic_jacobians`, `geodesic_velocity` (§2) | Partial: `LieGroup::geodesic_velocity` ships (`x₁ ⊖_R x₀`); `laws::geodesic_legs` passes. **Owed:** `geodesic_jacobians` and dual twin ([`0043`](./decisions/0043-the-geodesic-jacobian-ships-the-cancellation-free-form.md)). |
| Invariance tests (§3) | **Done**: left/right invariance tested on all groups via `laws::geodesic`, including `Product<SO3, Rn<3>>` exact right-invariance under its own law and expected positive failure under SE(3) ([`0045`](./decisions/0045-two-phase-4-checks-cannot-be-taken-as-written.md)). |
| Corpus id `se3_geodesic`, `so3_geodesic`; strata (§4) | **Done.** 180 records each in `conformance/corpus/{so3,se3}_geodesic.jsonl` across `geo:consecutive`, `geo:generic`, and `geo:near-pi` (`0045`). |
| Parity table and evidence for `tf_tree` (§5) | Not started (external `tf_tree` migration record and consumer bench/accuracy verification). |

## 0. Non-goals and guardrails — read first

**NORMATIVE.** `helicoid` does not change `tf_tree`. The migration is a **`tf_tree` decision
record**, drafted in `tf_tree`, citing this spec; `helicoid`'s side is API parity, the envelope and
the bench evidence. `tf_tree`'s `LerpSlerp` is a `tf2`-compatibility emulation owned by `tf_tree`
([`0009`](./decisions/0009-what-helicoid-does-not-own.md)); `helicoid` does not reproduce its
small-angle LERP fallback.

## 1. Geodesic

**NORMATIVE.** `LieGroup::geodesic` (`X_0 Exp(t Log(X_0^{-1} X_1))`, `reference::geodesic`),
`SO3::geodesic` (`0050`, `0051`, `0059`), `SE3::geodesic` (`0054`), and `Product::geodesic`
(componentwise slerp + lerp for `Product<SO3, R3>`) are specified in `docs/NUMERICS.md` §10,
`docs/API.md` §3, and `helicoid` rustdoc.

## 2. Jacobians and velocity

**NORMATIVE.** `geodesic_velocity(x0, x1) -> Tangent` is shipped on `LieGroup`.
**Open deliverable:** `geodesic_jacobians::<Sd>(x0, x1, t) -> (J0, J1)` per `docs/NUMERICS.md` §10
and [`0043`](./decisions/0043-the-geodesic-jacobian-ships-the-cancellation-free-form.md) (the
cancellation-free `GE.7` forms for both `Right` and `Left` sides). The reference twin is `Dual`
through `reference::geodesic` (`geodesic_jacobians_match_reference`); `jacobians_match_dual_geodesic`
covers the fast twin.

## 3. Invariance tests

**NORMATIVE.** Left invariance (measured up to `‖t_G‖ = 1e4`), right invariance for `SE3` under
both implementations, exact right invariance for `Product<SO3, R3>` under its own law, and the
expected positive failure (`max_err > 1e-6`) of `Product<SO3, R3>` under SE(3) coupling (`0045`)
are verified in `crates/helicoid/src/laws.rs` (`laws::geodesic`).

## 4. Corpus additions

Corpus ids `so3_geodesic` and `se3_geodesic` across `geo:consecutive`, `geo:generic`, and
`geo:near-pi` (`docs/PHASE1.md` §4.3–§4.4, `0045`) are checked against Sophus, GTSAM, and manif
(`tf_tree_math` retired as an oracle by [`0107`](./decisions/0107-the-consumer-is-not-an-oracle.md)).

## 5. What `helicoid` delivers to the `tf_tree` record

### 5.1 Parity table

| `tf_tree_math` | `helicoid` | Note |
|---|---|---|
| `Quat` `{w, x, y, z}` | `Quat<f64>` | Same field order ([`0002`](./decisions/0002-one-convention-for-a-stack-that-already-disagrees.md)) |
| `Iso3 { q, t }` | `SE3<f64>` | Same composition semantics; layout not a contract (D2) |
| `Vec3` | `Vec3<f64>` (`helicoid-linalg`) | |
| `exp_se3([f64; 6])` / `log_se3` | `SE3::exp(&Twist)` / `log` + `write_dense` | Both `[ω, v]` |
| `exp_so3` / `log_so3` | `SO3::exp` / `log` | Quaternion `atan2` form in both |
| `Twist { omega, v }` | `Twist<f64>` | `omega()`, `v()` |
| `Ad` in `twist.rs` | `SE3::adjoint()` (`SEn3Jac`) | |
| `ScLerp`, `reference::sclerp` | `SE3::geodesic`, `reference::geodesic` | |
| `dualquat::screw_pow` | fast twin of `SE3::geodesic` | §1 |
| `slerp` | `SO3::geodesic` | |
| `LerpSlerp` | stays in `tf_tree` | §0 |
| `quat_from_rot3` | `SO3::from_matrix` | Shepperd, closed form. `SO3::from_matrix` normalizes ([`0049`](./decisions/0049-the-boundary-is-what-removes-a-way-to-be-wrong.md)). |
| `Interp` trait | stays in `tf_tree` | `tf_tree`'s API, implemented over `helicoid` |

### 5.2 Envelope precondition

Withdrawn by [`0107`](./decisions/0107-the-consumer-is-not-an-oracle.md): `tf_tree_math` is the
code migrating, not an oracle. The ids behind §5.1 stay under `PHASE1.md` §8's domination bar
against the independent oracles, with exceptions in `conformance/baseline/exceptions.toml`
([`0046`](./decisions/0046-explained-by-record-needs-a-record-to-point-at.md)); `0107` records the
last run against `tf_tree_math`.

### 5.3 Bench precondition

`helicoid`'s `exp`, `log`, `compose`, `geodesic` at `f64` are not slower than `tf_tree_math`'s by
`bench-gate`. Binding gate is `tf_tree`'s own `cargo xtask bench-gate` and `just interp-accuracy`.

### 5.4 What the `tf_tree` record must amend

- **D12** — thresholds become `helicoid`'s generated ones.
- **D13** — reference twins move with the code.
- **D14** — `helicoid` and `helicoid-linalg` add no new third-party crate.
- **`tf_tree_math`** — re-export shim for one `0.0.x` release, then removal.
- **Arena boundary** — `Iso3` conversion to `SE3<f64>` is a field move.
