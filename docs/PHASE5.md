# helicoid — Phase 5 Implementation Specification: Extended Geometry and Retraction Migrations

> **Companions:** `docs/NUMERICS.md` §7–§9, [`0012`](./decisions/0012-a-retraction-is-a-chart.md),
> [`0005`](./decisions/0005-the-jacobian-is-a-dual-matrix.md).

**Deliverable:** charts as types; S²; Sim(3); Γ₁/Γ₂ with directional Jacobians; `Gaussian` with a
stated side; and consumer migrations onto `helicoid` without unrecorded regressions. Sections marked
**NORMATIVE** are requirements.

## 0.0 Implementation status

| Area | Status |
|---|---|
| `Chart`, `Manifold`, `WithChart`; group charts (§1) | Done ([`0060`](./decisions/0060-the-charts-go-first-and-name-their-frame.md), #119): `RightChart`, `LeftChart` on every group, one `Manifold` impl per group, `Lifted`; the chart laws, `Dual` Jacobians and CH.6 on SO(3), SE(3), SE₂(3), SE₃(3), ℝ³, SO(3)×ℝ³ |
| SE(3) charts `Screw`, `Decoupled`, `WorldTranslation` (§1.3) | Done (`0060`, #120, #123): `TwistBlockJac`, `Se3Chart`, `SE3::chart_transition` (all nine pairs against `Dual`); corpus ids `se3_{screw,decoupled,world}_{retract,local}` |
| S² and its chart (§2) | Done ([`0063`](./decisions/0063-the-sphere-reads-its-sign-by-comparison-and-is-held-unit.md), [`0067`](./decisions/0067-the-sphere-takes-plane-coordinates-and-both-precisions.md), #133): `S2`, `S2Chart` (`Chart<S, S2<S>>` on `RnTangent<S, 2>`, `Jac = Mat2<S>`), `Manifold for S2`; the chart laws, `Dual` Jacobians and the twin `reference::s2_local`; corpus ids `s2_retract`, `s2_local` at both precisions, scored by §11's direction metric |
| Sim(3) (§3) | Done ([`0070`](./decisions/0070-sim3-a-structured-jacobian-and-a-series-on-delta.md), [`0071`](./decisions/0071-the-corpus-budget-is-64-mib.md)): `NUMERICS.md` §9 stated; the coefficient group and its ray sweep (#137); `Sim3`, `Sim3Tangent`, `Sim3Jac` with the group laws, `Dual` and the dense twins (#138); corpus ids `sim3_{exp, log, jr, jl, jr_inv, jl_inv, ad, act}` at both precisions, two plantings (#139); `sim3/*` benchmarks (#140). No in-process oracle (`sophus_lie` has no Sim(3)); the Sophus (`0072`) and GTSAM (`0074`) containers answer `exp`, `log`, `ad`, `act` at binary64, not dominated (§7) |
| Γ₁, Γ₂, directional Jacobians (§4) | Done ([`0064`](./decisions/0064-the-integrated-exponentials-reuse-the-swept-switches.md), #127, #128): `so3::{gamma1, gamma2, gamma_apply_jacobians::<M>}`, `M` 1 or 2 (one coefficient evaluation, [`0066`](./decisions/0066-gamma-shares-its-coefficients-and-a-gaussian-factors-once.md)); the twin `reference::gamma_apply`; corpus id `so3_gamma2` at both precisions; the seeded defect Γ₂ from Γ₁'s coefficients |
| `Exp`, Γ₁ and Γ₂ from one evaluation (§4) | Done ([`0119`](./decisions/0119-exp-and-gamma-share-one-evaluation.md)): `so3::{exp_gamma_apply, exp_gamma_apply_jacobians}` and the alias `GammaJacobians`, each output the separate calls' to the bit; no corpus id of its own, read on the `so3_gamma2` and `so3_exp` records |
| `Gaussian<S, G, Sd, D>` (§5) | Done ([`0065`](./decisions/0065-a-gaussian-names-its-side-and-is-stored-symmetric.md), #129, #130): `to_left`, `to_right`, `propagate`, `mahalanobis_sq`, and `whitener` for many-point gating ([`0066`](./decisions/0066-gamma-shares-its-coefficients-and-a-gaussian-factors-once.md)); the round-trip bound and the twins on SE(3), SE₂(3), SO(3), SO(3)×ℝ³; corpus ids `gaussian_mahalanobis_{se3,se23}` |
| Joint-law operations `Gaussian::{between, compose, inverse}`, `LieGroup::{inv_mul, inv_mul_jacobians}` (§5) | Done ([`0124`](./decisions/0124-a-joint-law-s-operations-form-their-own-jacobians.md)): `NUMERICS.md` §2.3's `X⁻¹Y` row and the kernels K1, K2; the twins `reference::gaussian_{between, compose}` within `γ_24 \|J\|\|Σ\|\|J\|ᵀ` on SO(3), SE(3), SE₂(3), Sim(3), ℝ³ at both sides and precisions; the side diagram, `between` after `inverse`, GG.9(c), and three negative controls; bench rows `gaussian/{between,compose}_se3/{right,left}`. No corpus id (D7) |
| Consumer migrations (§6) | Not started |

## 0. Non-goals and guardrails — read first

**NORMATIVE.** No preintegration (Γ is the primitive; integrators live downstream), no
sampling or RNG in `Gaussian`, no solver-facing ambient Jacobians (Phase 6). Sim(3) implementation
awaits completion of `NUMERICS.md` §9. §1, §2, §4 and §5 do not wait for Phase 4 or for
`PHASE3.md` §6, and §1 comes first ([`0060`](./decisions/0060-the-charts-go-first-and-name-their-frame.md)).

## 1. Charts

**NORMATIVE** ([`0012`](./decisions/0012-a-retraction-is-a-chart.md)).

### 1.1 Traits

```rust
pub trait Chart<S: Real, M>: Copy {
    type Tangent: Tangent<S>;
    type Jac: Jac<S, Self::Tangent>;
    fn at(base: &M) -> Self;
    fn base(&self) -> M;
    fn retract(&self, delta: &Self::Tangent) -> M;
    fn local(&self, other: &M) -> Self::Tangent;
    fn retract_jacobian(&self, delta: &Self::Tangent) -> Self::Jac;
    fn local_jacobian(&self, other: &M) -> Self::Jac;
    /// Provided: `(local(other), local_jacobian(other))`, overridden to share the `Log` (`0060`).
    fn local_with_jacobian(&self, other: &M) -> (Self::Tangent, Self::Jac);
}

pub trait Manifold<S: Real>: Copy + Blend<S> {
    type Tangent: Tangent<S>;
    type Chart: Chart<S, Self, Tangent = Self::Tangent>;
    const DOF: usize;
}

#[repr(transparent)]
pub struct WithChart<M, C>(pub M, core::marker::PhantomData<C>);
```

Every `LieGroup` is a `Manifold` with `Chart = RightChart<G>` (retract $= X\,\mathrm{Exp}(\delta)$,
local $= Y \ominus_R X$). `LeftChart<G>` is the left twin. Each group has its own `Manifold` impl: a
blanket over `LieGroup` beside `WithChart`'s is E0119. A chart holds its frozen base, so it carries
`S`. `WithChart<M, C>`'s chart is `Lifted<C>`, which delegates to `C`
([`0060`](./decisions/0060-the-charts-go-first-and-name-their-frame.md)).

### 1.2 Rationale

Linearization uses `M::Chart` by default. Alternative retractions are explicit in types:
`WithChart<SE3<f64>, Decoupled<f64>>`.

### 1.3 SE(3) charts

| Chart | `retract(δ = [φ; ρ])` | `local(Y)` | Target |
|---|---|---|---|
| `Screw` (`RightChart<SE3>`) | $X\,\mathrm{Exp}(\delta)$ | $\mathrm{Log}(X^{-1}Y)$ | Default Lie exponential |
| `Decoupled` | $(R\,\mathrm{Exp}(\varphi),\ t + R\rho)$ | $(\mathrm{Log}(R^\top R_Y),\ R^\top(t_Y - t))$ | Decoupled rotation/translation |
| `WorldTranslation` | $(R\,\mathrm{Exp}(\varphi),\ t + \rho)$ | $(\mathrm{Log}(R^\top R_Y),\ t_Y - t)$ | `Product<SO3, R3>` chart |

`Screw` and `Decoupled` agree to first order at $\delta = 0$. `WorldTranslation` equals `Decoupled`
after $\mathrm{diag}(I, R)$ on the translation tangent, exactly, and agrees with the other two to
first order only if $R = I$ (`docs/maths/charts.md` CH.4(b), CH.5(c); `0060`).
`SE3::chart_transition::<From, To>()` returns that first-order transition. All three take the tangent
`Twist<S>`. Corpus ids: `se3_{screw,decoupled,world}_{retract,local}` over the `theta:*` and
`rho:*` strata, with a generic base (`0060` decision 8).

### 1.4 Jacobian types

`Screw` uses `SEn3Jac<S, 1>`. `Decoupled` and `WorldTranslation` use `TwistBlockJac<S>`, a newtype
over `ProductJac<Mat3<S>, Mat3<S>>` that implements `Jac<S, Twist<S>>` only, since their diagonal
blocks differ (a second `Jac` impl on `ProductJac` itself is E0283 at every concrete call; `0060`). Charts without group structure use dense matrices implementing
`Jac` (S²: `Mat2<S>`). Validated against `Dual` dual numbers.

## 2. S²

**NORMATIVE.** `S2<S>(Vec3<S>)`, `S2Chart<S> { base, b1, b2 }`, formulas `NUMERICS.md` §8.
Householder basis computed once in `Chart::at`, with $\varsigma = +1$ unless $n_z < 0$, oriented by $b_2 = \varsigma He_y$ and exposed as `rotation_basis` and `displacement_basis` ([`0082`](./decisions/0082-the-sphere-chart-is-oriented-and-shows-its-frames.md)). `S2` is held
unit: `from_vec_unchecked`, `from_vec_normalized` and `renormalize` with the quaternion's bounds
(`NUMERICS.md` §12). Domain: `local(m)` requires $m \ne -n$.
Coordinates `RnTangent<S, 2>`, Jacobians `Mat2<S>` (§1.4, [`0067`](./decisions/0067-the-sphere-takes-plane-coordinates-and-both-precisions.md)).
Corpus ids: `s2_retract`, `s2_local`. Strata: `s2:nz0` (records at $n_z = +0$ and $-0$),
`s2:near-antipode`, `s2:generic`, each with its `@f32` twin ([`0067`](./decisions/0067-the-sphere-takes-plane-coordinates-and-both-precisions.md)). `s2_local`'s reference is the geometric logarithm (Rodrigues, then
the quaternion `atan2`), never `mp.logm`. `s2_retract` is scored by `NUMERICS.md` §11's direction
metric ([`0063`](./decisions/0063-the-sphere-reads-its-sign-by-comparison-and-is-held-unit.md)).

## 3. Sim(3)

**NORMATIVE** ([`0070`](./decisions/0070-sim3-a-structured-jacobian-and-a-series-on-delta.md)). `NUMERICS.md` §9. `Sim3<S> { q, t, sigma }` (private), tangent
`Sim3Tangent { phi, rho, sigma }`, Jacobians `Sim3Jac<S>`, the structured `[A 0 0; B C f; 0 0 e]`
with dense twins (amending `0005`'s dense `7 × 7`).
Corpus ids, both precisions: `sim3_exp`, `sim3_log`, `sim3_jr`, `sim3_jl`, `sim3_jr_inv`,
`sim3_jl_inv`, `sim3_ad`, `sim3_act`, over the `sigma:<σ>/theta:<θ>` grid, the joint-limit rays
`ray:<r_Δ>` and the large-`σ` strata. `sim3_log`'s reference is the geometric SO(3) logarithm and a
`V` solve, never `mp.logm`.

## 4. Integrated exponentials

**NORMATIVE.** `so3::gamma1(φ) = jl(φ)`, `so3::gamma2(φ)` via `gamma2_coeffs` → $(b, d)$
(`NUMERICS.md` §7); corpus id `so3_gamma2`. Directional Jacobian computes
$\partial(\Gamma_m(\varphi)v)/\partial\varphi$ from `gamma_m`'s coefficients on `Dual<S, 1>` and the
chain rule ([`0066`](./decisions/0066-gamma-shares-its-coefficients-and-a-gaussian-factors-once.md)).

[`0064`](./decisions/0064-the-integrated-exponentials-reuse-the-swept-switches.md) fixes the shape:
- `gamma_apply_jacobians::<M, S>(&φ, v) -> (Γ_M v, ∂/∂φ, ∂/∂v = Γ_M)` for `M` 1 or 2, asserted
  at monomorphization ([`0066`](./decisions/0066-gamma-shares-its-coefficients-and-a-gaussian-factors-once.md) adds `Γ_M` and renames it).
- `gamma2_coeffs` takes no switch of its own.
- `exp_gamma_apply` and `exp_gamma_apply_jacobians` return `SO3::exp`, `gamma{1,2}(φ) * v` and
  `gamma_apply_jacobians::<1 | 2>` to the bit, from one evaluation of `(k, cos θ/2, a, b, d)`
  ([`0119`](./decisions/0119-exp-and-gamma-share-one-evaluation.md)).
- `so3_gamma2` has `so3_jl`'s strata and their `@f32` twins.
- The seeded defect "Γ₂ from Γ₁'s coefficients" is in `PHASE1.md` §10.

## 5. `Gaussian`

**NORMATIVE.**

```rust
pub struct Gaussian<S: Real, G: LieGroup<S>, Sd: Side, const D: usize> {
    pub mean: G,
    cov: Matrix<S, D, D>, // read through `cov()`; exactly symmetric (`0066`)
    _side: core::marker::PhantomData<Sd>,
}
```

- Enforces `const { assert!(D == G::DOF) }`.
- `to_left()` / `to_right()`: $\Sigma_L = \mathrm{Ad}_\mu\,\Sigma_R\,\mathrm{Ad}_\mu^\top$ via `Jac::sandwich`.
- `propagate(&self, j: &G::Jac, mean: G)`: $J\Sigma J^\top$.
- `mahalanobis_sq(&self, x: &G) -> (S, S::Mask)`: $\|L^{-1}(x \ominus_{Sd} \mu)\|^2$ with `chol` mask.
- `whitener(&self) -> (Whitener, S::Mask)`: $L$ once, then `Whitener::mahalanobis_sq(x) -> S` per
  point, `mahalanobis_sq`'s value to the bit ([`0066`](./decisions/0066-gamma-shares-its-coefficients-and-a-gaussian-factors-once.md)).
- Side is encoded in the type for invariant safety.
- `inverse(&self)`: the law of $X^{-1}$ on the other side, exact: `Right` → `Left` and back, the
  covariance copied bit for bit (GG.15(a)).
- On a joint law `Gaussian<S, Product<G, G>, Sd, D2>`, $\Sigma_{ab} = \mathbb E[\xi_a\xi_b^\top]$ above
  the diagonal: `between::<D>()`, the law of $a^{-1}b$ (mean `b.inv_mul(&a)`), and `compose::<D>()`,
  that of $ab$, first order on the joint's side, through `NUMERICS.md` §2.3's kernels K1 and K2;
  no Jacobian from the caller, `D2 == 2D` asserted at monomorphization ([`0124`](./decisions/0124-a-joint-law-s-operations-form-their-own-jacobians.md)).

[`0065`](./decisions/0065-a-gaussian-names-its-side-and-is-stored-symmetric.md) fixes what this leaves open:
- `new` is the only constructor. Only `cov`'s lower triangle is read, and every value a method
  returns has its upper triangle copied from its lower one.
- `to_right` uses the adjoint of the computed inverse.
- `propagate`'s `j` is documented as the `Sd`-side Jacobian, which the type cannot check.
- The round trip `to_right ∘ to_left` stays within `γ_{4D+42}(|B||A|)|Σ|(|B||A|)ᵀ` componentwise.
- Corpus ids `gaussian_mahalanobis_se3` and `_se23`, at both precisions.

## 6. Consumer migrations

**NORMATIVE gates.** Tracked in downstream consumer repositories.
- **Vision/PnP pipelines:** Retractions become charts. Gate: discrete outputs and residual evaluations identical.
- **Tag/Pose estimators:** `Pose::retract` adopts `WithChart<SE3<f64>, Decoupled<f64>>`. Matrix representations convert cleanly.
- **Fusion estimators:** Direct consumption of `SE23`, $\Gamma$, both sides, and `Gaussian`.

## 7. Definition of done

- [x] §1, §2, §4, §5 implemented with corpus, envelope, and dual-number twins.
- [ ] `NUMERICS.md` §9 completed by record; §3 implemented and dominated against oracles. (Record and implementation done, `0070`. The Sophus container (`0072`) pairs 434 binary64 Sim(3) strata, and `helicoid` fails domination on 87 of them: `sim3_exp` 15, `sim3_log` 17, `sim3_ad` 33, `sim3_act` 22, by at most 3.17×. With GTSAM (`0074`) 485 strata are paired and 151 fail: `sim3_exp` 30, `sim3_log` 27, `sim3_ad` 48, `sim3_act` 46, three past 3× of which the two at `σ = 1` are half D16. At `f32` (`0077`, Sophus) 428 are paired and 74 fail, by at most 2.53×. No oracle answers the Sim(3) Jacobians.)
- [ ] Downstream migrations validated against regression gates.

## Appendix: suggested implementation order

1. `Chart`, `Manifold`, `WithChart`, group charts.
2. SE(3) charts and Jacobians.
3. Γ₂ and `Dual` directional Jacobian.
4. `Gaussian`.
5. S².
6. `NUMERICS.md` §9 record, then Sim(3).
7. Downstream migrations.
