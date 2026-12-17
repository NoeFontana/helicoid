# helicoid — the API contract

> **Companions:** [`PROJECT.md`](./PROJECT.md) (decision log D1–D18),
> [`NUMERICS.md`](./NUMERICS.md) (formulas), [`PHASE1.md`](./PHASE1.md)–[`PHASE7.md`](./PHASE7.md)
> (per-phase specs).

The rules that generate every public item. Sections marked **NORMATIVE** are requirements; item
lists are the target surface, delivered by the phase named in each row. **Status:** ready; this
document schedules nothing.

## 1. The six rules

A question none of these answers is a decision record, not an API choice.

### R1 — Spell the side

**NORMATIVE.** Every perturbation operation names its side: `rplus`, `lplus`, `rminus`, `lminus`,
and their `*_jacobians`. Generic code takes `Sd: Side` (`Left`, `Right`). **No group, tangent or
manifold type implements `Add`, `Sub`, `AddAssign` or `SubAssign`.** A group type exposes a field
whose type does (`Rn`'s `Vector`) only where the group is **abelian**, so that `⊕_R = ⊕_L` and the
reach-through can name no side; a tangent is a vector space and is exempt
([`0025`](./decisions/0025-a-structured-jacobian-and-a-sealed-side.md)). `Mul` is composition
(`a * b` is `T_a_x · T_x_b`) and action (`x * p`). Each side's Jacobians are expressed in that
side's perturbation convention (`NUMERICS.md` §2.3).

### R2 — Values in, values out

**NORMATIVE.** Groups, tangents, Jacobians, charts and `Gaussian` are `Copy`. No method allocates,
locks, reads global state or mutates hidden state; the only `&mut self` numeric method is
`renormalize`. Batch operations write into caller memory (`act_many(&self, &mut [Point3<S>])`, in place);
there is no `Vec` anywhere.

### R3 — Order is stated, never inferred

**NORMATIVE.** Tangents have named fields (`phi`, `rho`, `theta`, `sigma`). A flat array appears
only through `write_dense`/`read_dense`, whose order is `NUMERICS.md` §1's (rotation first), and a
foreign order only through a converter named after that order: `from_translation_first`,
`to_translation_first`, `Quat::from_xyzw`, `Quat::to_xyzw`, `Quat::from_jpl`. There is no
`From<[S; N]>`, no `Into<[S; N]>`, and no `Index` on a tangent.

### R4 — No boolean from a float

**NORMATIVE.** `Real` has no `PartialOrd`/`PartialEq`. Comparisons return `S::Mask`; control flow
goes through `S::branch`/`S::select`. A public function whose answer depends on a float comparison
returns `S::Mask` (e.g. `chol` returns `(L, S::Mask)` for positive-definiteness). `value_f64` exists
for tests and `debug_assert!` only.

### R5 — Jacobians are typed; dense is a write

**NORMATIVE.** A group's Jacobian is `G::Jac`, a structured type closed under `mul`, `inverse`,
`add` and `scale` ([`0005`](./decisions/0005-the-jacobian-is-a-dual-matrix.md),
[`0112`](./decisions/0112-a-jacobian-sums-by-name.md)); the sum is a named method, never an `Add`
impl (R1). A dense matrix is produced only by writing into caller memory
(`write_dense(&mut StridedMut)`) or by `sandwich` into a fixed-size covariance. Ambient Jacobians
(Phase 6) follow the same rule.

### R6 — The domain is part of the contract

**NORMATIVE.** Every function with a restricted domain carries a `# Domain` rustdoc section naming
it (`NUMERICS.md` §12) and a `debug_assert!` enforcing it. Release builds never check; out-of-domain
release behaviour is an unspecified value, never a panic (bar out-of-bounds strided access, D11),
never UB. The functions that assert nothing are `chol`, `solve_cubic`, `rq3`, `lq3`, `eig3`,
`eig3_values`, `eig_sym`, `svd3`, `nearest_rotation`, `SO3::from_x_axis_z_hint` and
`SO3::from_x_axis_z_hint_jacobians`: each accepts
every input; the first four report through a mask (R4), the `eig3` pair and `eig_sym` read one triangle and report a non-finite entry by `NaN`
eigenvalues ([`0081`](./decisions/0081-eig3-is-four-jacobi-sweeps.md),
[`0111`](./decisions/0111-eig-sym-is-eig3-s-jacobi-at-general-n.md)), `svd3` by `NaN` singular values,
`nearest_rotation` by a matrix of `NaN`, and the `from_x_axis_z_hint` pair through a mask and its
conditioning $\sin\psi$, a non-finite input giving a `NaN` rotation and Jacobians ([`0123`](./decisions/0123-a-rotation-from-an-axis-and-a-hint-reports-its-sine.md)).
Unit-norm inputs are checked by `*_unchecked` constructors in debug only; `*_normalized`
constructors normalize.

## 2. `helicoid-linalg` — the leaf (Phase 2)

| Item | Kind | Notes |
|---|---|---|
| `Mask` | trait | `and`, `or`, `not`, `all`, `any`, `decide`. `impl Mask for bool`. |
| `Real` | trait | `PRECISION`, `lit`, `round_from_f64` ([`0087`](./decisions/0087-real-rounds-a-runtime-f64.md)), `zero`, `one`, `lt`, `le`, `select`, `branch` (provided), `sqrt`, `cbrt`, `sin_cos`, `sin`, `cos`, `acos`, `exp`, `exp_m1` ([`0068`](./decisions/0068-real-owes-exp-and-exp-m1.md)), `atan2`, `abs`, `copysign`, `value_f64`. `impl` for `f64`, `f32`, `Dual<S, N>`. |
| `Blend<S>` | trait | Lane-wise select for tuples, arrays, `Vector`, `Matrix` and every `helicoid` value type. |
| `Precision` | enum | `F32`, `F64`; selects generated constants. |
| `Dual<S, const N: usize>` | struct | `{ v: S, d: [S; N] }`; `variable(v, i)`, `constant(v)`; nests. |
| `Vector<S, N>`, `Matrix<S, R, C>`, `Point<S, N>` | structs | `repr(C)`; `Matrix` column-major `[[S; R]; C]`; aliases `Vec2`, `Vec3`, `Mat2`, `Mat3`, `Point2`, `Point3`. |
| `math::atan2`, `math::atan2f` | fns | `libm`'s names and argument order; what `Real::atan2` computes at `f64` and `f32`. Within 0.504 ulp at `f64` and correctly rounded at `f32` on every draw read, IEEE 754's limits at zeros and infinities, the same bits on every target ([`0105`](./decisions/0105-a-portable-atan2-owes-the-trigger-and-a-generator.md)). |
| `hat`, `vee` | fns | `Vec3 ↔ Mat3` skew. |
| `Mat2::inverse_adj`, `Mat3::inverse_adj` | fns | `(adjugate/det, det)`; the caller decides what `det` means. `Mat2`'s adjugate is exact, so `det` is its only rounding ([`0061`](./decisions/0061-mat2-keeps-its-adjugate.md)). |
| `chol<S, N>`, `solve_lower`, `solve_upper`, `chol_solve` | fns | Fixed-size Cholesky; `(L, S::Mask)`. Triangular solves reading one triangle each; `chol_solve(&L, b)` solves `A x = b` from the factor without a transpose ([`0019`](./decisions/0019-a-cholesky-solve-without-the-transpose.md)); `NUMERICS.md` §15. |
| `rq3`, `lq3`, `UpperTri3`, `LowerTri3` | fns, structs | `(triangle, rotation, mask)`: $M = UR$ and $M = LQ$ with a rotation, the triangle's two free diagonal entries nonnegative and the third of the sign of $\det M$; `lq3` is `rq3` reversed, bit for bit; a positive triangle returns itself and $I$ bit for bit (`NUMERICS.md` §22, [`0117`](./decisions/0117-rq-and-lq-are-gram-schmidt-twice-on-scaled-rows.md)). The triangles hold six entries in a named row-major order (R3). |
| `Strided<'a, S>`, `StridedMut<'a, S>` | structs | `col_major`, `row_major`, `block`; bounds-checked (`# Panics`). |
| `eig3`, `eig3_values`, `eig_sym`, `svd3`, `nearest_rotation`, `solve_cubic` | fns | `NUMERICS.md` §13 references; signatures in `PHASE2.md` §6. `eig3_values` is `eig3(a).0` bit for bit, without the frame; that composition is its §14 twin ([`0104`](./decisions/0104-the-eigenvalues-come-without-the-frame.md)). `eig_sym` is `eig3`'s Jacobi at $4 \le N \le 64$, accurate relative to each eigenvalue on a positive definite input (`NUMERICS.md` §20, [`0111`](./decisions/0111-eig-sym-is-eig3-s-jacobi-at-general-n.md), [`0118`](./decisions/0118-eig-sym-reaches-n-64.md)). |
| `mint` | feature | `From`/`Into` for `Vector`, `Matrix` at sizes 2–4 and `Point` at 2–3 (`mint` has no 4-D point). |

## 3. `helicoid` — groups and geometry

| Item | Kind | Phase | Notes |
|---|---|---|---|
| `Tangent`, `Jac`, `LieGroup`, `Side`, `Left`, `Right` | traits/ZSTs | 3 | Signatures `PHASE3.md` §2; associated `Scalar`, `Tangent`, `Jac`, `Chart` and `LieGroup: Manifold` ([`0128`](./decisions/0128-associated-trait-types-and-manifold-supertrait.md)). `Side` is sealed: `Left` and `Right` are the only impls. `Tangent::dot_acc` is required, `dot` provided (`0025`). `Jac::add` and `Jac::scale` are required, entry by entry, on every impl (`0112`). `LieGroup::between` (`a⁻¹ · b`), `LieGroup::mul_inv` (`self · rhs⁻¹`), `LieGroup::between_jacobians::<Sd>` (`NUMERICS.md` §2.3's `X⁻¹Y` row), and `LieGroup::jr_jl_inv` are provided; `SEn3`, `Sim3`, and `Product` override them ([`0124`](./decisions/0124-a-joint-law-s-operations-form-their-own-jacobians.md), [`0129`](./decisions/0129-between-uniform-actions-and-fused-spline-jacobians.md)). |
| `Quat<S>` | struct | 3 | `{ w, x, y, z }`; `from_wxyz_unchecked`, `from_wxyz_normalized`, `from_xyzw`, `to_xyzw`, `from_jpl`, `conjugate`, `norm_sq`, `to_matrix`, `renormalize` ([`0027`](./decisions/0027-a-normalizing-constructor-normalizes.md); second-order, twin `reference::renormalize`, [`0127`](./decisions/0127-renormalize-forms-eta-exactly-and-steps-to-second-order.md)). No `inverse`: `conjugate` is it on the unit sphere and nothing covers the rest. No `norm` or `dot` ([`0048`](./decisions/0048-the-relative-transform-pair-earns-the-surface-dot-and-norm-do-not.md)): the fields are `pub` and `norm_sq` is public, so each is one line in a consumer, and the angle between two rotations is `rminus`'s tangent norm through D5's `atan2`, not a cosine. |
| `SO2<S>`, `SO3<S>`, `SE2<S>` | structs | 3 | |
| `SEn3<S, const N: usize>`; `SE3<S> = SEn3<S, 1>`, `SE23<S> = SEn3<S, 2>` | struct, aliases | 3 | `{ q: Quat<S>, x: [Vec3<S>; N] }` (private); `from_parts`, `parts`, `rotation`, `renormalize` ([`0044`](./decisions/0044-four-primitives-the-first-consumer-names-and-no-spec-does.md)), `LieGroup::{between, mul_inv}` (Phase 4, [`0048`](./decisions/0048-the-relative-transform-pair-earns-the-surface-dot-and-norm-do-not.md), [`0129`](./decisions/0129-between-uniform-actions-and-fused-spline-jacobians.md)), and at `N = 1` `translation`, `from_rt`, `from_quat_translation`, `act_many`, `act_jacobians`, `inv_act`, `inv_act_jacobians` ([`0103`](./decisions/0103-the-inverse-action-has-its-own-jacobians.md)) and `Mul<Point3>` (the single-point action has no named method: the operator *is* it, R1; the inverse action has no operator, and `X.inverse() * p` is its §14 twin, not a second spelling of it); at `N = 2` `velocity`, `position`. No `normalized(self) -> Self`: R3 keeps one spelling per operation and R2 makes `&mut self` the shape for the in-place one. The composition `a * b.inverse()` stays available by writing it — it is `mul_inv`'s §14 reference twin — and gets no named spelling of its own. |
| `SEn3Tangent<S, N>`; `Twist<S> = SEn3Tangent<S, 1>` | struct, alias | 3 | `{ phi, rho: [Vec3; N] }`; `Twist::omega()`, `Twist::v()`. |
| `SEn3Jac<S, N>` | struct | 3 | `{ diag: Mat3, col: [Mat3; N] }` ([`0005`](./decisions/0005-the-jacobian-is-a-dual-matrix.md)). |
| `Rn<S, N>`, `RnTangent<S, N>`, `RnJac<S, N>`, `Product<A, B>`, `ProductJac<A, B>` | structs | 3 | Block-diagonal Jacobians; `RnJac` is `k I`. `Product::{from_parts, parts}` (`0029`) and `ProductJac::{from_blocks, blocks}` ([`0125`](./decisions/0125-a-spline-s-kernel-is-chosen-per-group.md)): each block is the factor's own `Jac`; the fields stay private. |
| `act_many`, `act_jacobians` | methods | 3 | SO(2), SO(3), SE(2), SE(3), Sim(3) only; single-point action is `Mul` (`x * p`, R1, [`0129`](./decisions/0129-between-uniform-actions-and-fused-spline-jacobians.md)). |
| `inv_act`, `inv_act_jacobians` | methods | 5 | SO(3), SE(3) only: `R⁻¹ v` and `X⁻¹ p = Rᵀ(p − t)`, the subtraction first, with `NUMERICS.md` §2.4's rows ([`0103`](./decisions/0103-the-inverse-action-has-its-own-jacobians.md)). |
| `from_matrix` | method | 3 | SO(3): Shepperd, closed form, never iterative. |
| `from_x_axis_z_hint`, `from_x_axis_z_hint_jacobians` | methods | 6 | SO(3): `(R, sin ψ, valid)` from an exact axis `x` and a hint `z`: `R = [x̂ ŷ ẑ]`, `x̂` along `x`, `ẑ` the hint made orthogonal to it, `ŷ = ẑ × x̂`; orthonormal at every `ψ` by three cross products, its quaternion Shepperd's column in two words (unit to `2u`). `sin ψ` (Lagrange's `‖c‖/hypot(‖c‖, d)`) is the conditioning and the caller owns its bound; the mask is clear on a non-finite input (`NaN` rotation), `x = 0` (the identity) and `z` parallel to `x` (`x̂` and `S2Chart`'s basis). `from_x_axis_z_hint_jacobians::<Sd>` adds `∂δ/∂x` and `∂δ/∂z` on side `Sd` (SO.17), zero under a clear mask on finite input, and is the value's to the bit on the rest (`NUMERICS.md` §23, [`0123`](./decisions/0123-a-rotation-from-an-axis-and-a-hint-reports-its-sine.md)). |
| `LieGroup::geodesic`, `geodesic_jacobians`, `geodesic_velocity` | provided methods | 4 | Reference twin = definition. |
| `Chart`, `Manifold`, `ProductChart<CA, CB>`, `WithChart<M, C>`, `Lifted<C>` | traits/structs | 5 | [`0012`](./decisions/0012-a-retraction-is-a-chart.md), [`0128`](./decisions/0128-associated-trait-types-and-manifold-supertrait.md). One `Manifold` impl per group, no blanket; `Product<A, B>` implements `Manifold` for any same-scalar pair with `Chart = ProductChart<A::Chart, B::Chart>`, `Tangent = (A::Tangent, B::Tangent)`, `Jac = ProductJac<A::Jac, B::Jac>`; `WithChart`'s chart is `Lifted<C>` ([`0060`](./decisions/0060-the-charts-go-first-and-name-their-frame.md)). Charts implement `Blend<Self::Scalar>`. |
| `RightChart<G>`, `LeftChart<G>`; `Screw<S> = RightChart<SE3<S>>`, `Decoupled<S>`, `WorldTranslation<S>` | charts | 5 | Each holds its frozen base and implements `Blend<S>`. The three SE(3) charts share the tangent `Twist<S>` (`0060`). |
| `TwistBlockJac<S>` | struct | 5 | `Decoupled`'s and `WorldTranslation`'s `Jac`: a newtype over `ProductJac<Mat3, Mat3>` implementing `Jac<Scalar = S, Tangent = Twist<S>>` only; `rotation_block`, `translation_block` (`0060`). |
| `Se3Chart`, `SE3::chart_transition::<From, To>` | sealed trait, method | 5 | `DΦ(0)` between two SE(3) charts at a base: `I`, `diag(I, R)` or `diag(I, Rᵀ)` (`0060`, `0128`). |
| `S2<S>`, `S2Chart<S>` | structs | 5 | Frozen Householder basis, oriented (`b₁ × b₂ = n`); `S2Chart::rotation_basis() -> Matrix<S, 3, 2>` (`B`, `δ`'s rotation vector `Bδ`) and `S2Chart::displacement_basis() -> Matrix<S, 3, 2>` (`T = [-b₂ b₁]`, `∂retract/∂δ` at `0`) ([`0082`](./decisions/0082-the-sphere-chart-is-oriented-and-shows-its-frames.md)). `S2::{from_vec_unchecked, from_vec_normalized, renormalize, vec}` ([`0063`](./decisions/0063-the-sphere-reads-its-sign-by-comparison-and-is-held-unit.md)); `renormalize` is `&mut self`, as the quaternion's (R2). `S2Chart<S>: Chart<Point = S2<S>, Scalar = S, Tangent = RnTangent<S, 2>, Jac = Mat2<S>>`, `Mat2<S>: Jac<Scalar = S, Tangent = RnTangent<S, 2>>`, `S2<S>: Manifold`, `S2Chart<S>: Blend<S>`, and the twin `reference::s2_local` ([`0067`](./decisions/0067-the-sphere-takes-plane-coordinates-and-both-precisions.md)). |
| `sinc`, `sinc_value` | fns | 5 | `(sin θ/θ, its derivative in θ²)` at `θ²`, and the value alone on plain `S`, evaluated in `coeffs` ([`0062`](./decisions/0062-sin-theta-over-theta-is-public-and-differentiates-its-branch.md)). |
| `Sim3<S>`, `Sim3Tangent<S>`, `Sim3Jac<S>` | structs | 5 | `NUMERICS.md` §9 ([`0070`](./decisions/0070-sim3-a-structured-jacobian-and-a-series-on-delta.md)). `Sim3 { q, t, sigma }` (private): `from_parts`, `parts`, `rotation`, `translation`, `log_scale`, `scale`, `renormalize`, `LieGroup::{between, mul_inv}`, `act_many`, `act_jacobians` (`3 x 7`) and `Mul<Point3>`, as `SEn3`'s; `LieGroup`, `Manifold`. `Sim3Tangent { phi, rho, sigma }`. `Sim3Jac`, the structured `[A 0 0; B C f; 0 0 e]`, with dense twins `reference::sim3jac_{mul, inverse, apply, apply_transpose, sandwich, add, scale}`. |
| `so3::gamma1`, `so3::gamma2`, `so3::gamma_apply_jacobians` | fns | 5 | `pub mod so3`. `Γ₁ = SO3::jl` to the bit; `Γ₂ = ½I + bW + dW²`; `gamma_apply_jacobians::<M, S>(&φ, v) -> (Γ_M v, ∂/∂φ, ∂/∂v = Γ_M)`, `M ∈ {1, 2}`, from one coefficient evaluation on `Dual<S, 1>` and the chain rule ([`0064`](./decisions/0064-the-integrated-exponentials-reuse-the-swept-switches.md), [`0066`](./decisions/0066-gamma-shares-its-coefficients-and-a-gaussian-factors-once.md)). |
| `so3::exp_gamma_apply`, `so3::exp_gamma_apply_jacobians`, `so3::GammaJacobians` | fns, alias | 5 | `pub mod so3`. `exp_gamma_apply(&φ, v) -> (Exp φ, Γ₁ v, Γ₂ v)` and `exp_gamma_apply_jacobians(&φ, v) -> (Exp φ, GammaJacobians, GammaJacobians)` for `M` 1 then 2, from one coefficient evaluation; each output is the separate calls' to the bit. `GammaJacobians<S> = (Vec3, Mat3, Mat3)`, `gamma_apply_jacobians`' return ([`0119`](./decisions/0119-exp-and-gamma-share-one-evaluation.md)). |
| `so3::chordal_mean` | fn | 6 | `pub mod so3`. `chordal_mean(samples: impl IntoIterator<Item = (SO3<S>, S)>) -> (SO3<S>, Vec3<S>)`: the weighted chordal L2 mean and `λ`, the eigenvalues of the symmetric polar factor of `M/W` ascending, `λ₁ + λ₂` the projection's conditioning with `d`'s sign; summed in the iterator's order, no allocation, no threshold; weights finite and non-negative (`debug_assert!`). Its twin is `reference::chordal_mean`, the composition of `to_matrix`, `nearest_rotation`, `from_matrix` and `eig3_values`, to the bit ([`0122`](./decisions/0122-the-chordal-mean-returns-the-polar-eigenvalues.md)). |
| `Gaussian<G, Sd, const D: usize>` | struct | 5 | `D == G::DOF` asserted at monomorphization in `new`, the only constructor; `pub mean`, `cov()` (private, exactly symmetric: `new` reads the lower triangle and mirrors it); `to_left` (`Right` → `Left`), `to_right`, `propagate`, `mahalanobis_sq -> (d², chol's mask)`, `whitener -> (Whitener, chol's mask)`, `Blend<G::Scalar>` ([`0065`](./decisions/0065-a-gaussian-names-its-side-and-is-stored-symmetric.md), [`0066`](./decisions/0066-gamma-shares-its-coefficients-and-a-gaussian-factors-once.md), [`0128`](./decisions/0128-associated-trait-types-and-manifold-supertrait.md)). `inverse` (`Right` → `Left` and back, exact). On a joint law `Gaussian<Product<G, G>, Sd, D2>`, built by `new(Product::from_parts(a, b), cov)` with `Σ_ab = E[ξ_a ξ_bᵀ]` above the diagonal: `between::<D>()` (`a⁻¹ b`) and `compose::<D>()` (`a b`), first order, on the joint's side, `D2 == 2D` asserted at monomorphization; no Jacobian is taken from the caller, and no `joint` or `marginals`. Twins `reference::gaussian_{between, compose}` ([`0124`](./decisions/0124-a-joint-law-s-operations-form-their-own-jacobians.md)). |
| `Whitener<G, Sd, const D: usize>` | struct | 5 | `Gaussian` with `Σ = L Lᵀ` factored once; `mahalanobis_sq -> d²`, `Gaussian::mahalanobis_sq`'s value to the bit ([`0066`](./decisions/0066-gamma-shares-its-coefficients-and-a-gaussian-factors-once.md)); `Blend<G::Scalar>`. |
| `AmbientChart` | trait | 6 | Ceres-style `PlusJacobian`/`MinusJacobian`. |
| `reference::*` | module | 3–5 | Public and documented: the twins are the definition of *correct* (D6). |

`coeffs` is `pub(crate)`, except `sinc` and `sinc_value` (`0062`). Its `__sweep` feature exposes evaluators to `xtask` only and is not part of
the API ([`0004`](./decisions/0004-switch-points-are-generated-not-typed.md)); `just lint` fails if
any crate other than `xtask` enables it.

### 3.1 `helicoid-spline` — continuous time (Phase 7)

Uniform B-splines on any `SplineGroup` ([`PHASE7.md`](./PHASE7.md), `NUMERICS.md` §21,
[`0114`](./decisions/0114-a-spline-evaluates-the-window-it-is-handed.md),
[`0125`](./decisions/0125-a-spline-s-kernel-is-chosen-per-group.md)). The caller owns the
knots, the time and the storage: it hands over a window of `K` controls, `u` and `h⁻¹`, so nothing
here compares a float or owns a time type.

| Item | Kind | Notes |
|---|---|---|
| `Order<K>`, `ValidOrder` | struct, sealed trait | `K = 2..=6`. Every table is exact integers computed by `const fn` ([`0115`](./decisions/0115-the-spline-tables-are-exact-integers.md)). |
| `Weights<S, K, D>` | struct | `at(u, inv_h)`; `pub lambda`, `dot`, `ddot`, `dddot`, zero above `D ≤ 3` ([`0120`](./decisions/0120-the-spline-owes-a-third-derivative.md)); `pub u`, `inv_h`, the arguments it was formed at, from which `Linear` forms the basis ([`0125`](./decisions/0125-a-spline-s-kernel-is-chosen-per-group.md)); `Blend<S>`. |
| `SplineGroup`, `Kernel<G>`, `Cumulative`, `Linear`, `Pair<KA, KB>` | trait, sealed trait, structs | `SplineGroup: LieGroup { type Kernel: Kernel<Self> }` names a group's evaluation (`0125`): `Cumulative` (§21's recursion) on `SO3`, `SEn3`, `Sim3`; `Linear` on `Rn` only (the anchored weighted sum, and each control Jacobian the mirrored basis with no backward pass); `Pair<A::Kernel, B::Kernel>` on `Product<A, B>`, its factors side by side and bit for bit. Open: a group defined elsewhere writes `type Kernel = Cumulative;`. The kernels are sealed. |
| `Segment<G, const K: usize>`, `Kinematics<G>` | structs | `Segment::new(&[G; K])` forms the kernel's per-segment storage once (the increments, for `Cumulative`; the controls and their differences, for `Linear`); `value`, `kinematics -> Kinematics { value, vel, acc, jerk }`, right-trivialized; `jerk` from `D = 3`; `Blend<G::Scalar>`. |
| `JacSegment<G, const K: usize, Sd: SplineSide = Right>`, `SplineSide`, `ControlJacobians<G, const K: usize>` | structs, sealed trait | `new`, `segment`, `kinematics_jacobians::<D>`: `[G::Jac; K]` per output, `O(K)` by backward accumulation; `Left` derived from `Right` by `Ad` (R1) with `ad_inv` stored only on `Left` (`0129`). At `D = 3` the jerk is a value, with no Jacobian row (`0120`). `Blend<G::Scalar>`; `JacSegment: Debug`. |
| `derivative_gram::<S, K, R>(inv_h)` | fn | `G^(R)`, `R ∈ {1, 2}`, each entry one rounding of an exact rational times `h^{1−2R}`. |
| `reference::{spline_value, spline_kinematics, spline_jacobians}` | fns | The `NUMERICS.md` §14 twins. |

## 4. Interop

- **`mint`** (optional, both crates): `Vector`, `Matrix`, `Point`; `Quat ↔ mint::Quaternion`
  (`{ v, s }` — field names, no order ambiguity). nalgebra, glam and cgmath convert through `mint`;
  there is no `nalgebra` or `faer` feature ([`0007`](./decisions/0007-the-budget-a-foundation-can-afford.md)).
- **Dense order converters** (R3): the only way a translation-first or `xyzw` array enters or
  leaves.
- **Solvers** consume `Manifold`, `Chart`, `Jac::write_dense` and `AmbientChart`; `helicoid` adds
  nothing solver-specific ([`0009`](./decisions/0009-what-helicoid-does-not-own.md)).

## 5. Stability

`0.0.x` until [`PHASE6.md`](./PHASE6.md) §6 holds: every release may break every other. From 1.0:
`cargo-semver-checks` gates every release. **A change to a generated switch point or series length
changes outputs without changing the API**: it ships in a minor release with a changelog line
naming the functions, strata and the old/new max error.

**Bits.** Outputs are bit-identical across targets for a given `helicoid` and a given resolved
`libm` (D16); `atan2`'s are fixed by `helicoid` alone (`0105`). From 1.0, a `helicoid` change that moves any output bit, whether a kernel, a switch
point or a formula, ships in a minor release, never a patch, and the envelope's bars hold. A `libm`
patch release that a consumer's lockfile resolves can move bits with no `helicoid` release. An
application that stores or replays outputs pins `libm`, and `helicoid` if it needs more, in its own
lockfile ([`0034`](./decisions/0034-a-second-transcendental-backend-owes-a-measurement.md)).

## 6. The check a new surface has to pass

A PR adding public API answers each line in its description:

1. Which rule of §1 could it violate, and why does it not?
2. Does it have a corpus stratum, or is it a composite with a reference twin (`NUMERICS.md` §14)?
3. Is its domain stated (`# Domain`) and `debug_assert!`ed?
4. Does it return a `bool` from a float, a dense Jacobian, or an unlabeled array?
5. Does it duplicate an existing path (a second spelling)? Document the one that exists instead.
6. Does it pass the ownership test ([`0009`](./decisions/0009-what-helicoid-does-not-own.md))?
7. Is it `no_std`, allocation-free, dependency-free, and bit-identical across targets?
8. Does it **remove a way to be wrong** that the consumer cannot see — a tangent order, a side, a
   chart, a switch point, a series, a branch cut, a quaternion sign — or does it only relocate code
   the consumer already has right? ([`0049`](./decisions/0049-the-boundary-is-what-removes-a-way-to-be-wrong.md); question 6 asks whether `helicoid` *may* own it, which is
   a different thing, and three items have now shipped past it.)
