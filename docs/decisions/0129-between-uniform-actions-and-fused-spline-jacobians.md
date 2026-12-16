# 0129: `LieGroup::between`, uniform `SO3` action, and fused side-aware spline Jacobians

**Status:** ready
**Owner:** @NoeFontana
**Implementation:** pending

> Amends [`0048`](./0048-the-relative-transform-pair-earns-the-surface-dot-and-norm-do-not.md) (decision 3), [`0114`](./0114-a-spline-evaluates-the-window-it-is-handed.md) (decisions 2, 3, and 5), and [`0124`](./0124-a-joint-law-s-operations-form-their-own-jacobians.md) (decisions 1 and 3).

## Context

Three pre-`1.0` asymmetries remained after [`0128`](./0128-associated-trait-types-and-manifold-supertrait.md):

1. **`inv_mul` vs `mul_inv`.** `a.mul_inv(&b)` computes $a\,b^{-1}$ left to right, whereas `a.inv_mul(&b)` computed $b^{-1}a$ (opposite to left-to-right reading and `nalgebra`, forcing `Gaussian::between` to write `b.inv_mul(a)` for $a^{-1}b$). Meanwhile `mul_inv` was inherent-only on `SEn3` and `Sim3` (unreachable from generic `G: LieGroup`), while `inv_mul` was duplicated inherently and on the trait.
2. **Action spelling on `SO3`.** `API.md` R1 states "`Mul` is composition and action (`x * p`)", which `SE3` and `Sim3` follow (`Mul<Point3<S>>`, private `act`), whereas `SO3` exposed `pub fn act` and lacked `Mul<Vec3<S>>`.
3. **Spline Jacobian setup and `Right` stack footprint.** `JacSegment::new` called `G::jr_inv` and `G::jl_inv` separately (doubling coefficient and `HatSq` evaluations even though `SO3`, `SEn3`, and `Sim3` already fuse `(J_r⁻¹, J_l⁻¹)`), and unconditionally computed and stored `ad_inv: [G::Jac; K]` for every control even when used only on `Right`.

## Decision

1. **Replace `LieGroup::inv_mul` and inherent relative pairs with `LieGroup::between`, `between_jacobians`, and `mul_inv`.**
   - `LieGroup::between(a: &Self, b: &Self) -> Self` computes $a^{-1}b$ (default `a.inverse() * *b`; overridden by `SEn3`, `Sim3`, and `Product` with the subtraction-before-rotation form of `0048`).
   - `LieGroup::between_jacobians<Sd: Side>(a: &Self, b: &Self) -> (Self::Jac, Self::Jac)` returns $(\partial(a^{-1}b)/\partial a,\ \partial(a^{-1}b)/\partial b)$: right $(-\mathrm{Ad}_{b^{-1}a}, I)$, left $(-\mathrm{Ad}_{a^{-1}}, \mathrm{Ad}_{a^{-1}})$ (`Product` delegates componentwise).
   - `LieGroup::mul_inv(&self, rhs: &Self) -> Self` computes `self · rhs⁻¹` (default `*self * rhs.inverse()`; overridden by `SEn3`, `Sim3`, and `Product`).
   - The redundant inherent `SEn3::{inv_mul, mul_inv}` and `Sim3::{inv_mul, mul_inv}` methods are removed. `SEn3::{rminus, lminus}`, `Sim3::{rminus, lminus}`, `Decoupled::local`, and `Gaussian::between` call `LieGroup::{between, mul_inv}`.

2. **Unify `SO3` action with `Mul<Vec3<S>>`.**
   - `SO3<S>` implements `Mul<Vec3<S>, Output = Vec3<S>>` (`r * v`).
   - `SO3::act` becomes `pub(crate)`, matching `SE3` and `Sim3` (`API.md` R1 and R3).

3. **Fused `LieGroup::jr_jl_inv` and side-specialized `JacSegment`.**
   - `LieGroup::jr_jl_inv(tau: &Self::Tangent) -> (Self::Jac, Self::Jac)` returns `(J_r⁻¹(τ), J_l⁻¹(τ))` (default `(Self::jr_inv(tau), Self::jl_inv(tau))`; overridden by `SO3`, `SEn3`, `Sim3`, `Rn`, and `Product` to share coefficient and symmetric-part work, bit-identical to separate calls).
   - `helicoid_spline::SplineSide` (sealed, implemented for `Right` and `Left`) selects `ad_inv` storage in `JacSegment<G, const K: usize, Sd: SplineSide = Right>`: `()` on `Right` (zero adjoint calls, zero extra stack), `[G::Jac; K]` on `Left`. `JacSegment::new` calls `G::jr_jl_inv`, and `JacSegment::kinematics_jacobians::<D>(&self, w)` reads `Sd` from the segment.

## Rationale

- **`G::between(a, b)` removes argument-order ambiguity.** An associated function computing $a^{-1}b$ matches `Gaussian::between` and GTSAM, avoiding the left-to-right misreading of `a.inv_mul(b)` while keeping `a.mul_inv(&b)` ($a\,b^{-1}$) on `LieGroup`.
- **`Mul<Vec3<S>> for SO3<S>` restores one spelling across all acting groups** before `SO2` and `SE2` land.
- **Moving `Sd` onto `JacSegment<G, K, Sd = Right>`** preserves `Copy`, `Debug`, and `Blend` while eliminating 4 unused `inverse().adjoint()` evaluations and `[G::Jac; K]` stack bytes on the `Right` default path, and `jr_jl_inv` cuts `JacSegment::new` inverse-Jacobian work in half without changing a single emitted bit.

## Consequences

- `API.md` §3 and §3.1 and `NUMERICS.md` §2.3 and §14 record the renamed `LieGroup` methods, `SO3: Mul<Vec3>`, `jr_jl_inv`, and `JacSegment<G, K, Sd = Right>`.
- `just conformance` and `just determinism` bits are invariant across all groups and all 19 spline corpus ids.

## Implementation plan

1. Add this record and amend `0048`, `0114`, and `0124`; update `decisions/README.md` and `SUMMARY.md`.
2. Implement `LieGroup::{between, between_jacobians, mul_inv, jr_jl_inv}`, `SO3: Mul<Vec3>`, and `JacSegment<G, K, Sd = Right>` across `helicoid`, `helicoid-spline`, `xtask`, benches, and docs — verified by `just lint`, `just test`, `just doc`, `cargo check --workspace --benches`, `just conformance`, `just conformance --self-test`, `just determinism`, `just no-std`, `just wasm`, and `just msrv`.

## Open questions

None.
