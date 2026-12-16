# helicoid — Phase 5 Implementation Specification: Extended Geometry and Retraction Migrations

> **Companions:** `docs/NUMERICS.md` §7–§9, [`0012`](./decisions/0012-a-retraction-is-a-chart.md),
> [`0005`](./decisions/0005-the-jacobian-is-a-dual-matrix.md).

**Deliverable:** charts as types; S²; Sim(3); Γ₁/Γ₂ with directional Jacobians; `Gaussian` with a
stated side; and consumer migrations onto `helicoid` without unrecorded regressions. Sections marked
**NORMATIVE** are requirements.

## 0.0 Implementation status

> **Status: Completed in-repo (historical spec).** All Phase 5 geometry, charts, Sim(3), Γ₁/Γ₂,
> and `Gaussian` deliverables (§1–§5) have shipped; only external consumer migrations (§6) remain
> outside this repository.

| Area | Status |
|---|---|
| `Chart`, `Manifold`, `WithChart`; group charts (§1) | Done ([`0060`](./decisions/0060-the-charts-go-first-and-name-their-frame.md), #119): `RightChart`, `LeftChart` on every group, one `Manifold` impl per group, `Lifted`; the chart laws, `Dual` Jacobians and CH.6 on SO(3), SE(3), SE₂(3), SE₃(3), ℝ³, SO(3)×ℝ³ |
| SE(3) charts `Screw`, `Decoupled`, `WorldTranslation` (§1.3) | Done (`0060`, #120, #123): `TwistBlockJac`, `Se3Chart`, `SE3::chart_transition` (all nine pairs against `Dual`); corpus ids `se3_{screw,decoupled,world}_{retract,local}` |
| S² and its chart (§2) | Done ([`0063`](./decisions/0063-the-sphere-reads-its-sign-by-comparison-and-is-held-unit.md), [`0067`](./decisions/0067-the-sphere-takes-plane-coordinates-and-both-precisions.md), #133): `S2`, `S2Chart` (`Chart<S, S2<S>>` on `RnTangent<S, 2>`, `Jac = Mat2<S>`), `Manifold for S2`; the chart laws, `Dual` Jacobians and the twin `reference::s2_local`; corpus ids `s2_retract`, `s2_local` at both precisions, scored by §11's direction metric |
| Sim(3) (§3) | Done ([`0070`](./decisions/0070-sim3-a-structured-jacobian-and-a-series-on-delta.md), [`0071`](./decisions/0071-the-corpus-budget-is-64-mib.md)): `NUMERICS.md` §9 stated; the coefficient group and its ray sweep (#137); `Sim3`, `Sim3Tangent`, `Sim3Jac` with the group laws, `Dual` and the dense twins (#138); corpus ids `sim3_{exp, log, jr, jl, jr_inv, jl_inv, ad, act}` at both precisions, two plantings (#139); `sim3/*` benchmarks (#140). No in-process oracle (`sophus_lie` has no Sim(3)); the Sophus (`0072`) and GTSAM (`0074`) containers answer `exp`, `log`, `ad`, `act` at binary64, not dominated (`sim3_exp` at `f32` carries one `0098` exception in `exceptions.toml`). |
| Γ₁, Γ₂, directional Jacobians (§4) | Done ([`0064`](./decisions/0064-the-integrated-exponentials-reuse-the-swept-switches.md), #127, #128): `so3::{gamma1, gamma2, gamma_apply_jacobians::<M>}`, `M` 1 or 2 (one coefficient evaluation, [`0066`](./decisions/0066-gamma-shares-its-coefficients-and-a-gaussian-factors-once.md)); the twin `reference::gamma_apply`; corpus id `so3_gamma2` at both precisions; the seeded defect Γ₂ from Γ₁'s coefficients |
| `Exp`, Γ₁ and Γ₂ from one evaluation (§4) | Done ([`0119`](./decisions/0119-exp-and-gamma-share-one-evaluation.md)): `so3::{exp_gamma_apply, exp_gamma_apply_jacobians}` and the alias `GammaJacobians`, each output the separate calls' to the bit; no corpus id of its own, read on the `so3_gamma2` and `so3_exp` records |
| `Gaussian<S, G, Sd, D>` (§5) | Done ([`0065`](./decisions/0065-a-gaussian-names-its-side-and-is-stored-symmetric.md), #129, #130): `to_left`, `to_right`, `propagate`, `mahalanobis_sq`, and `whitener` for many-point gating ([`0066`](./decisions/0066-gamma-shares-its-coefficients-and-a-gaussian-factors-once.md)); the round-trip bound and the twins on SE(3), SE₂(3), SO(3), SO(3)×ℝ³; corpus ids `gaussian_mahalanobis_{se3,se23}` |
| Joint-law operations `Gaussian::{between, compose, inverse}`, `LieGroup::{inv_mul, inv_mul_jacobians}` (§5) | Done ([`0124`](./decisions/0124-a-joint-law-s-operations-form-their-own-jacobians.md)): `NUMERICS.md` §2.3's `X⁻¹Y` row and the kernels K1, K2; the twins `reference::gaussian_{between, compose}` within `γ_24 \|J\|\|Σ\|\|J\|ᵀ` on SO(3), SE(3), SE₂(3), Sim(3), ℝ³ at both sides and precisions; the side diagram, `between` after `inverse`, GG.9(c), and three negative controls; bench rows `gaussian/{between,compose}_se3/{right,left}`. No corpus id (D7) |
| Consumer migrations (§6) | Not started (tracked in downstream consumer repositories). |

## 0. Non-goals and guardrails — read first

**NORMATIVE.** No preintegration (Γ is the primitive; integrators live downstream), no
sampling or RNG in `Gaussian`, no solver-facing ambient Jacobians (Phase 6).

## 1. Charts

**NORMATIVE** ([`0012`](./decisions/0012-a-retraction-is-a-chart.md),
[`0060`](./decisions/0060-the-charts-go-first-and-name-their-frame.md)).
`Chart`, `Manifold`, `WithChart`, `Lifted`, `RightChart`, `LeftChart`, the SE(3) charts (`Screw`,
`Decoupled`, `WorldTranslation`, `Se3Chart`, `SE3::chart_transition`), and `TwistBlockJac` are
specified in `docs/API.md` §3, `docs/maths/charts.md`, `docs/PHASE1.md` §4.3 (`se3_{screw,decoupled,world}_{retract,local}`),
and `helicoid` rustdoc.

## 2. S²

**NORMATIVE.** `S2<S>` and `S2Chart<S>` (oriented Householder basis via `rotation_basis` and
`displacement_basis`, `RnTangent<S, 2>`, `Mat2<S>` Jacobians, `reference::s2_local`, and corpus ids
`s2_retract`/`s2_local` at both precisions) are specified in `docs/API.md` §3, `docs/NUMERICS.md` §8
and §11–§12, [`0063`](./decisions/0063-the-sphere-reads-its-sign-by-comparison-and-is-held-unit.md),
[`0067`](./decisions/0067-the-sphere-takes-plane-coordinates-and-both-precisions.md),
[`0082`](./decisions/0082-the-sphere-chart-is-oriented-and-shows-its-frames.md), and `helicoid`
rustdoc.

## 3. Sim(3)

**NORMATIVE** ([`0070`](./decisions/0070-sim3-a-structured-jacobian-and-a-series-on-delta.md)).
`Sim3<S>`, `Sim3Tangent<S>`, `Sim3Jac<S>`, its reference twins, and its eight corpus ids
(`sim3_{exp,log,jr,jl,jr_inv,jl_inv,ad,act}` at both precisions) are specified in `docs/NUMERICS.md`
§9 and §14, `docs/API.md` §3, `docs/PHASE1.md` §4.3–§4.4, and `helicoid` rustdoc.

## 4. Integrated exponentials

**NORMATIVE.** `so3::gamma1`, `so3::gamma2`, `so3::gamma_apply_jacobians`, `so3::exp_gamma_apply`,
`so3::exp_gamma_apply_jacobians`, and `so3::GammaJacobians` are specified in `docs/NUMERICS.md` §7
and §14, `docs/API.md` §3, [`0064`](./decisions/0064-the-integrated-exponentials-reuse-the-swept-switches.md),
[`0066`](./decisions/0066-gamma-shares-its-coefficients-and-a-gaussian-factors-once.md),
[`0119`](./decisions/0119-exp-and-gamma-share-one-evaluation.md), and `helicoid::so3` rustdoc;
verified on `so3_gamma2` (`docs/PHASE1.md` §4.3, §10).

## 5. `Gaussian`

**NORMATIVE.** `Gaussian<S, G, Sd, D>` (symmetric lower-triangle storage, `to_left`/`to_right`,
`propagate`, `mahalanobis_sq`, `whitener`/`Whitener`, `inverse`, and joint-law `between`/`compose`
via `NUMERICS.md` §2.3 kernels K1/K2) is specified in `docs/API.md` §3, `docs/NUMERICS.md` §2.3
and §14, [`0065`](./decisions/0065-a-gaussian-names-its-side-and-is-stored-symmetric.md),
[`0066`](./decisions/0066-gamma-shares-its-coefficients-and-a-gaussian-factors-once.md),
[`0124`](./decisions/0124-a-joint-law-s-operations-form-their-own-jacobians.md), and `helicoid`
rustdoc; verified on `gaussian_mahalanobis_{se3,se23}` (`docs/PHASE1.md` §4.3).

## 6. Consumer migrations

**NORMATIVE gates.** Tracked in downstream consumer repositories.
- **Vision/PnP pipelines:** Retractions become charts. Gate: discrete outputs and residual evaluations identical.
- **Tag/Pose estimators:** `Pose::retract` adopts `WithChart<SE3<f64>, Decoupled<f64>>`. Matrix representations convert cleanly.
- **Fusion estimators:** Direct consumption of `SE23`, $\Gamma$, both sides, and `Gaussian`.
