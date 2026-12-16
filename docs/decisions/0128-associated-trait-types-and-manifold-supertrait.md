# 0128: associated trait types, `LieGroup: Manifold`, and `ProductChart`

**Status:** ready
**Owner:** @NoeFontana
**Implementation:** pending

> Amends [`0060`](./0060-the-charts-go-first-and-name-their-frame.md) (decisions 3, 4, and 7; notes [`0025`](./0025-a-structured-jacobian-and-a-sealed-side.md)).

## Context

`Tangent<S>`, `Jac<S, T>`, `Chart<S, M>`, `Manifold<S>`, `LieGroup<S>`, and `Se3Chart<S>` were parameterized by the scalar `S` (and `Chart` by `M`, `Jac` by `T`), even though every implementing type already determines its scalar, point, and tangent (`0060` made `TwistBlockJac` a distinct newtype over `ProductJac<Mat3<S>, Mat3<S>>` precisely so each `Jac` type corresponds to one `Tangent`). That forced redundant parameters onto consumers and wrappers (`Gaussian<S, G, Sd, D>`, `Whitener<S, G, Sd, D>`, `Segment<S, G, K>`, `JacSegment<S, G, K>`, `Kinematics<S, G>`, `ControlJacobians<S, G, K>`), required `<G as LieGroup<S>>::DOF` / `<G as Manifold<S>>::DOF` disambiguation where `LieGroup` and `Manifold` duplicated `Tangent` and `DOF` (`0060` decision 4), and prevented `Product<A, B>` from implementing `Manifold` for arbitrary manifolds such as `Product<SE3<f64>, S2<f64>>`.

`Blend<S>` keeps its parameter `S`: `Dual<S, N>` implements both `Blend<S>` and `Blend<Dual<S, N>>`, so `Blend` is genuinely many-to-one in `S`.

## Decision

1. **Associated types on the five core traits (`traits.rs`, `chart.rs`).**
   - `Tangent: Copy + Blend<Self::Scalar>` defines `type Scalar: Real; const DOF: usize;`.
   - `Jac: Copy + Blend<Self::Scalar>` defines `type Scalar: Real; type Tangent: Tangent<Scalar = Self::Scalar>;`.
   - `Chart: Copy` defines `type Point; type Scalar: Real; type Tangent: Tangent<Scalar = Self::Scalar>; type Jac: Jac<Scalar = Self::Scalar, Tangent = Self::Tangent>;`.
   - `Manifold: Copy + Blend<Self::Scalar>` defines `type Scalar: Real; type Tangent: Tangent<Scalar = Self::Scalar>; type Chart: Chart<Point = Self, Scalar = Self::Scalar, Tangent = Self::Tangent>; const DOF: usize;`.
   - `LieGroup: Manifold + Mul<Output = Self>` inherits `Scalar`, `Tangent`, `Chart`, and `DOF` from `Manifold`, removing the duplicate `Tangent` and `DOF` declarations (`0060` decision 4), and defines `type Jac: Jac<Scalar = Self::Scalar, Tangent = Self::Tangent>;`. Each group keeps its own `Manifold` impl (`WithChart<M, C>` still forbids a blanket `impl<G: LieGroup> Manifold for G` by E0119), so `LieGroup: Manifold` is a supertrait with zero coherence overlap.
   - `Se3Chart: sealed::Sealed + Chart` drops `<S>`, and `SE3::chart_transition` takes `From: Se3Chart<Scalar = S>, To: Se3Chart<Scalar = S>`.

2. **Wrapper generics collapse redundant `S` (`gaussian.rs`, `helicoid-spline`).**
   - `Gaussian<G, Sd, const D: usize>` and `Whitener<G, Sd, const D: usize>` drop `S` and drop `Sd: Side` from the struct declarations (keeping `G: LieGroup` for `G::Scalar` and all bounds on `impl` blocks).
   - `Segment<G, const K: usize>` (dropping `_s: PhantomData<S>`), `JacSegment<G, const K: usize>` (gaining `#[derive(Debug)]`), `Kinematics<G>`, and `ControlJacobians<G, const K: usize>` drop `S`.
   - `Decoupled<S>` and `WorldTranslation<S>` drop `: Real` from their struct declarations.

3. **`ProductChart<CA, CB>` and generalized `Product` `Manifold` (`chart.rs`).**
   - `ProductChart<CA, CB>` implements `Chart` for `Product<CA::Point, CB::Point>` with `Scalar = CA::Scalar`, `Tangent = (CA::Tangent, CB::Tangent)`, `Jac = ProductJac<CA::Jac, CB::Jac>` (requiring `CB: Chart<Scalar = CA::Scalar>`), delegating `local_with_jacobian` to both factor charts.
   - `impl<A: Manifold, B: Manifold<Scalar = A::Scalar>> Manifold for Product<A, B>` uses `Chart = ProductChart<A::Chart, B::Chart>`, replacing the narrower `A: LieGroup, B: LieGroup` impl (`RightChart<Product<A, B>>` remains a `Chart` whenever `A, B: LieGroup`).

4. **Value-type `Blend` and internal cleanup.**
   - `Blend` is implemented per `API.md` §2 for `Gaussian`, `Whitener`, `RightChart`, `LeftChart`, `Lifted`, `Decoupled`, `WorldTranslation`, `S2Chart`, `ProductChart`, and `helicoid-spline`'s `Weights`, `Kinematics`, `Segment`, `ControlJacobians`, and `JacSegment`.
   - Finite and nonzero determinant assertions are unified across `Mat2::inverse`, `Mat3::inverse`, `SEn3Jac::inverse`, and `Sim3Jac::inverse` (on `e`), and `SEn3Jac::inverse` rustdoc no longer names the private `diag` field.
   - Dekker/Knuth error-free transformations (`halves`, `product_error`, `square_error`, `sum_error`) move from `coeffs::kernel` into private `eft`, shared by `coeffs::kernel` and `so3::frame`.
   - Test helpers `Rng` (SplitMix64) and `close` are deduplicated into `laws`.

## Rationale

- **Associated scalar and `LieGroup: Manifold` supertrait.** Every concrete group, tangent, Jacobian, and chart already fixes its scalar. Moving `Scalar`, `Point`, and `Tangent` to associated types removes redundant type parameters at every generic bound and wrapper type (`Gaussian<SE3<f64>, Right, 6>`, `Segment<SO3<f64>, 4>`), and making `Manifold` a supertrait of `LieGroup` eliminates the `G::DOF` / `G::Tangent` E0034/E0221 ambiguity without triggering E0119 against `WithChart<M, C>`.
- **Retaining `Blend<S>`.** `Dual<S, N>` legitimately implements `Blend<S>` and `Blend<Dual<S, N>>`, so `Blend` stays parameterized.
- **`ProductChart` as the `Manifold::Chart` of `Product`.** Using `ProductChart<A::Chart, B::Chart>` unifies `Product<SE3<f64>, S2<f64>>` and `Product<WithChart<SE3<f64>, Decoupled<f64>>, Rn<f64, 3>>` with `Product` of Lie groups under a single `Manifold` impl, while `ProductChart<RightChart<A>, RightChart<B>>` computes the exact same operations componentwise as `RightChart<Product<A, B>>`.

## Consequences

- `API.md` §3 and §3.1 record the updated trait and wrapper signatures and `ProductChart`.
- Downstream callers replace `LieGroup<S>`, `Manifold<S>`, `Chart<S, M>`, `Tangent<S>`, `Jac<S, T>`, `Se3Chart<S>`, and drop the leading `S` on `Gaussian`, `Whitener`, `Segment`, `JacSegment`, `Kinematics`, and `ControlJacobians`.
- No numeric formula, switch point, or emitted bit changes (`just determinism` and `just conformance --self-test` remain invariant).

## Implementation plan

1. Add this record, amend `0060`, and update `decisions/README.md` and `SUMMARY.md`.
2. Refactor `Tangent`, `Jac`, `Chart`, `Manifold`, `LieGroup`, `Se3Chart`, `ProductChart`, wrappers, `Blend` impls, and internal cleanups across `helicoid`, `helicoid-spline`, `xtask`, benches, and `API.md` — verified by `just lint`, `just test`, `just doc`, `cargo check --workspace --benches`, `just conformance --self-test`, `just determinism`, `just no-std`, `just wasm`, and `just msrv`.

## Open questions

None.
