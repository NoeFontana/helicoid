# 0124: A joint law's operations form their own Jacobians

**Status:** ready
**Owner:** @NoeFontana
**Implementation:** (filled in as work lands)

> **Amended by [`0129`](./0129-between-uniform-actions-and-fused-spline-jacobians.md), 2026-12-16.** Decision 1's `LieGroup::{inv_mul, inv_mul_jacobians}` are replaced by `LieGroup::{between, between_jacobians, mul_inv}` ($a^{-1}b$ and $a\,b^{-1}$), and `Gaussian::between` calls `G::between(a, b)` and `G::between(b, a)`.

## Context

A sensor-model consumer and a calibration consumer hold two poses under one parent and their
$12\times12$ joint covariance, and need the law of $T_a^{-1}T_b$ on the same side; the sensor-model
consumer also pushes tangent directions through the same map (an unestimated direction $u$ leaves
as $Ju$). A rig imported with a chain of camera poses asks for $T_aT_b$.

`helicoid` 0.0.14 has the domain as a group: `Product<G, G>` is a `LieGroup` with dense order $a$
then $b$, so `Gaussian<S, Product<G, G>, Sd, 12>` is the joint law, its cross-covariance in the
off-diagonal blocks. What it lacks is the way out. `Gaussian::propagate(&G::Jac, G)` maps one group
to itself, and `0065` decision 5 states what it cannot check: `G::Jac` is one type for $J_r$, $J_l$
and $\mathrm{Ad}$. A consumer forming the $6\times12$ Jacobian of $a^{-1}b$ by hand has three ways
to be wrong that its tests cannot see, each giving a positive definite matrix of plausible size.
On GG.14's pose with a second camera rigidly attached (GG.15(d): the first known to $(0.3, 0.3,
1)^\circ$ and $(2, 2, 10)$ cm, the relative pose to $0.005^\circ$ and $0.1$ mm, so the true law of
$a^{-1}b$ is the relative pose's own), with $\mathrm{NEES} = \operatorname{tr}(\Sigma_{\mathrm{used}}^{-1}\Sigma_{\mathrm{true}})/6$
and the inflation $\operatorname{tr}(\Sigma_{\mathrm{true}}^{-1}\Sigma_{\mathrm{used}})/6$, both $1$ when right:

| misreading | NEES | inflation |
|---|---|---|
| the left pair on a right law | 152 | $9.6\times10^4$ |
| $\mathrm{Ad}_F$ for $\mathrm{Ad}_F^{-1}$ | 0.36 | 682 |
| the cross block transposed | 0.93 | 523 |

**The mean has an accuracy to lose too.** For SE(3), `b.inverse() * a` rounds two vectors of size
$\lVert t\rVert$ and cancels them, where `SEn3::inv_mul` subtracts before rotating: `0048` measured
the composition at up to $106u$ of the result where `inv_mul` reads $8.1u$ of the input scale. Two
cameras $0.12$ m apart, $197$ m from their parent's origin, are that case. A generic body cannot
reach `inv_mul`: it is inherent on `SEn3` and `Sim3`, not on `LieGroup`.

## Decision

1. **`LieGroup` gains two provided methods**, beside `rminus_jacobians`:

   ```rust
   /// `base⁻¹ · self`.
   fn inv_mul(&self, base: &Self) -> Self { base.inverse() * *self }
   /// `(∂(base⁻¹ self)/∂self, ∂(base⁻¹ self)/∂base)` in the convention of `Sd`.
   fn inv_mul_jacobians<Sd: Side>(&self, base: &Self) -> (Self::Jac, Self::Jac);
   ```

   - `SEn3` and `Sim3` override `inv_mul` with their inherent bodies (`0048`), which keep their names
     and bits; `Product` overrides both with its factors' methods side by side, as it does every
     provided method.
   - `inv_mul_jacobians`, with $F = \mathrm{base}^{-1}\mathrm{self}$: right
     $(I,\ -\mathrm{Ad}_{F^{-1}})$, $F^{-1}$ = `base.inv_mul(self)`; left
     $(\mathrm{Ad}_{\mathrm{base}^{-1}},\ -\mathrm{Ad}_{\mathrm{base}^{-1}})$, the adjoint of
     `base.inverse()`. Each adjoint is of a computed group element, never `Jac::inverse` (`0065`
     decision 4), and the negation is `Jac::neg`, exact. `match Sd::IS_RIGHT`, as
     `compose_jacobians`.
   - `NUMERICS.md` §2.3 gains the row, in `rminus_jacobians`' argument roles ($Y$ = self, $X$ =
     base): $X^{-1}Y$, right $I$ and $-\mathrm{Ad}_{X^{-1}Y}^{-1}$, left $\mathrm{Ad}_X^{-1}$ and
     $-\mathrm{Ad}_X^{-1}$ (GG.15(a)). It is the $\ominus$ row before $\mathrm{Log}$: $J_r^{-1}(\tau)$
     times it is $(J_r^{-1}, -J_l^{-1})$, through $J_l = \mathrm{Ad}_{\mathrm{Exp}\,\tau}J_r$.

2. **The joint law is `Gaussian::new(Product::from_parts(a, b), cov)`**, `cov` $= \mathbb E[\xi\xi^\top]$
   with $\xi = (\xi_a, \xi_b)$ in dense order: $\Sigma_{ab} = \mathbb E[\xi_a\xi_b^\top]$ is the block above
   the diagonal. The rustdoc of decision 3 shows it. No `joint` or `marginals` (*Rationale*).

3. **Two operations on a joint law of one group**, and the side read from it:

   ```rust
   impl<S: Real, G: LieGroup<S>, Sd: Side, const D2: usize> Gaussian<S, Product<G, G>, Sd, D2> {
       /// The law of `first⁻¹ · second`, first order (GG.15).
       pub fn between<const D: usize>(&self) -> Gaussian<S, G, Sd, D>;
       /// The law of `first · second`, first order (GG.15).
       pub fn compose<const D: usize>(&self) -> Gaussian<S, G, Sd, D>;
   }
   ```

   `D2 == 2D` is asserted at monomorphization and `D == G::DOF` by `Gaussian::new`'s tie; stable
   Rust cannot infer `D` from `D2`, so a binding or a turbofish names it. The means are
   `b.inv_mul(&a)` and `a * b`. No Jacobian is taken from the caller (`0065` decision 5 stands:
   `propagate` keeps its contract for a caller's own $F: G \to G$).

4. **The covariance, in two kernels** (a paragraph after `NUMERICS.md` §2.3's table, with
   the blocks $\Sigma_{aa}$, $\Sigma_{ab}$, $\Sigma_{ba} = \Sigma_{ab}^\top$, $\Sigma_{bb}$ of the stored
   matrix, exactly symmetric by `0066`). Every Jacobian here is $[J_a\ J_b]$ with one block $\pm I$
   or both sharing a factor:

   | | $[J_a\ J_b]$ | kernel |
   |---|---|---|
   | right `between` | $[-A,\ I]$, $A = \mathrm{Ad}_{F^{-1}}$ = `a.inv_mul(&b).adjoint()` | K1, $p = a$, $q = b$, $s = -1$ |
   | right `compose` | $[A,\ I]$, $A$ = `b.inverse().adjoint()` | K1, $p = a$, $q = b$, $s = +1$ |
   | left `compose` | $[I,\ A]$, $A$ = `a.adjoint()` | K1, $p = b$, $q = a$, $s = +1$ |
   | left `between` | $A[-I,\ I]$, $A$ = `a.inverse().adjoint()` | K2 |

   - **K1** $= A\Sigma_{pp}A^\top + s(X + X^\top) + \Sigma_{qq}$, $X = A\Sigma_{pq}$: $A\Sigma_{pp}A^\top$ by the
     shipped `Jac::sandwich::<D>`, $X$ by `Jac::apply` on the $D$ columns of $\Sigma_{pq}$ (through
     `read_dense`/`write_dense`), and the lower triangle as
     $((S_{rc} + sX_{rc}) + sX_{cr}) + (\Sigma_{qq})_{rc}$, $r \ge c$, $s = -1$ a subtraction.
   - **K2** $= A\,T\,A^\top$, $T_{rc} = (((\Sigma_{aa})_{rc} - (\Sigma_{ba})_{rc}) - (\Sigma_{ba})_{cr}) + (\Sigma_{bb})_{rc}$
     on the lower triangle, mirrored, then `Jac::sandwich::<D>`.
   - `Gaussian::new` mirrors the lower triangle, so the output is exactly symmetric. No dense
     Jacobian is formed (R5), no method is added to `Jac`, and the block reads are a private helper.
   - At SE(3), $3D = 18$ structured applies for K1 and $2D = 12$ for K2, against 48 (and 48 dense
     round trips, half of them through an identity block) for `ProductJac::sandwich::<12>` followed
     by a fold of the four blocks.

5. **`inverse` changes the side and is exact** (GG.15(a)): $(\mu\,\mathrm{Exp}\,\xi)^{-1} =
   \mathrm{Exp}(-\xi)\,\mu^{-1}$, and $-\xi$ has the covariance of $\xi$.

   ```rust
   impl<S: Real, G: LieGroup<S>, const D: usize> Gaussian<S, G, Right, D> {
       /// The law of `X⁻¹`: a left law on `mean⁻¹` with the same covariance, exactly.
       pub fn inverse(&self) -> Gaussian<S, G, Left, D>;
   }
   // and Left -> Right, symmetrically
   ```

   The covariance is copied bit for bit; no truncation, no rounding. A caller that wants the same
   side calls `to_right()` (or `to_left()`) after, which is GG.8's exact change of side.

6. **Accuracy, stated in the rustdoc** (GG.15):
   - first order: the covariance right to relative $O(\Sigma)$; the mean to $O(\Sigma)$. With
     correlated factors the second-order term of the mean, $\tfrac12\mathbb E[u, v]$ with
     $u = -\mathrm{Ad}_{F^{-1}}\xi_a$, $v = \xi_b$ for the right `between`, is linear in $\Sigma_{ab}$
     and does not vanish: about $\sigma$ of one standard deviation. It is not applied.
   - rounding: componentwise within $\gamma_k\lvert J\rvert\lvert\Sigma\rvert\lvert J\rvert^\top$
     ($k = 24$, measured at step 2: twice the worst kernel-to-twin gap, $11.6$ on Sim(3), over
     $10^5$ cases per group, both sides and precisions), against the inputs. Where the factors are
     strongly correlated the four terms cancel: on GG.15(d)'s example the result keeps about ten digits at `f64`
     ($9.5\times10^{-11}$ relative on the diagonal) and one at `f32` ($6.8\times10^{-2}$). The loss is
     in the stored $\Sigma$: perturbing its entries by $u$ already moves the answer by
     $u\lvert\Sigma\rvert$, so no algorithm on a stored $\Sigma$ recovers it. `mahalanobis_sq`'s mask
     reports an indefinite result, as it does today.
   - a semidefinite joint is legal: nothing is factored.

7. **Verification.**
   - `inv_mul`: the trait method is the inherent one to the bit on `SEn3` and `Sim3`
     (`inv_mul_is_the_inherent_body`), and the composition elsewhere, by its default body; the §14
     rows of `SEn3::inv_mul` stand.
   - `inv_mul_jacobians`: §14's `*_jacobians` row, the dense chain
     `compose_jacobians(base⁻¹, self)` with `inverse_jacobian(base)` on the base's block
     (`inv_mul_jacobians_match_reference`), and `Dual` through `rplus`/`lplus` of both arguments
     (`inv_mul_jacobians_match_dual`), on every group.
   - `between`, `compose`: dense twins `reference::gaussian_between` and
     `reference::gaussian_compose`, $J = [J_a\ J_b]$ written by `write_dense` into a $D\times 2D$
     matrix and $J\Sigma J^\top$ dense with sums left to right, componentwise within the bound of
     decision 6 (`gaussian_between_matches_reference`, `gaussian_compose_matches_reference`), both
     sides, `SO3`, `SE3`, `SE23`, `Sim3`, `Rn<3>`.
   - `inverse`: the covariance and `mean.inverse()` bit for bit (`gaussian_inverse_is_exact`).
   - Laws (`gaussian_tests`), each a statement that holds whatever the implementation: the side
     diagram commutes (right `between` then `to_left` equals the joint's `to_left` then left
     `between`, within the bound); `between` is `compose` after `inverse` (the first factor's law
     inverted and taken back to its side, its cross block mapped by $-\mathrm{Ad}_a$ on the right);
     independence recovers GG.9(c); `inverse` twice returns the covariance bit for bit.
   - **Negative controls**, which must fail the side diagram or the dense twin by more than its
     bound, so each check is seen to be able to fail: the left pair on a right law,
     $\mathrm{Ad}_F$ for $\mathrm{Ad}_F^{-1}$, the cross block transposed
     (`between_rejects_*`).
   - No corpus id and no oracle: composites with dense twins (D7), as `to_left`/`to_right` are
     (GG.8's *Permanent* line).
   - Bench rows `gaussian/between_se3/{right,left}` and `gaussian/compose_se3/{right,left}` at
     both precisions.

## Rationale

- **The side error is removed by removing the argument.** The operations take no Jacobian; they read
  `Sd` from the law and build the right one. A dense rectangular `propagate` into another group is
  declined: its arithmetic is $J\Sigma J^\top$, and a dense $J$ carries no side for the type to check
  (`0049`, clause two).
- **`inv_mul` on the trait.** `between`'s mean should be as accurate as its covariance, and the
  accurate form exists (`0048`). A trait method with the composition as its default costs nothing
  for groups without a better form, and pairs with `inv_mul_jacobians` in `rminus`'s argument roles.
  The sensor-model consumer's tangent directions need the pair on the trait, not a
  `Gaussian::between_tangent` that serves one caller.
- **Two kernels, not the block-diagonal sandwich.** The composite needs its dense twin either way,
  so reusing `ProductJac::sandwich` buys no verification. The kernels do 18 or 12 structured applies
  where it does 48 and as many dense round trips, half of them multiplying by an identity block,
  which also turns a $0\cdot\infty$ into NaN. K2 forms the left `between`'s difference on the inputs, whose
  first subtraction is exact where the entries agree within a factor of two, before one sandwich.
- **`inverse` flips the side.** Kept on the same side it is a sandwich and a first-order statement;
  flipped, it is exact and free, and `to_right` is GG.8's exact conversion when the caller wants it.
- **No `joint`, no `marginals`.** The consumers hold the $12\times12$ matrix; `Gaussian::new` with
  `Product::from_parts` builds the law, with the block order stated in one rustdoc. `marginals` would
  copy the diagonal blocks, which carry no transpose to get wrong: `0049`'s clause two. Both go to
  *Further work*.
- **No square-root form.** Factoring $\Sigma = LL^\top$ and forming $(JL)(JL)^\top$ is positive
  semidefinite by construction, but `chol` clears its mask on the semidefinite joints above, and
  the cancellation is in the stored $\Sigma$ (decision 6): only a consumer that supplies $L$ itself
  would gain. A ledger row, gated on such a consumer.
- **`compose` ships.** A rig stored as a chain asks for a pose in its root; the kernel is K1 with a
  sign, so the cost is a test row.

## Consequences

- `LieGroup` gains two provided methods; an outside implementor gets the defaults. `SEn3`, `Sim3`
  and `Product` override `inv_mul`, `Product` also `inv_mul_jacobians`; no existing body changes,
  so every digest of `just determinism` stays.
- `NUMERICS.md` §2.3 (the row and the kernels), §14 (the twin rows); `API.md` §3 (`LieGroup`,
  `Gaussian`); `PHASE5.md` §0.0 and §5; `maths/gamma-gaussian.md` GG.15.
- `PROJECT.md` §5.1 gains: a square-root form of the joint operations; the second-order mean of a
  correlated `between`; `Gaussian::marginals` and a block constructor. None authorised.

## Implementation plan

1. `LieGroup::{inv_mul, inv_mul_jacobians}`, the overrides, the §2.3 row, the §14 rows and the
   `API.md` lines. Verified by `inv_mul_is_the_inherent_body`, `inv_mul_jacobians_match_reference`
   and `inv_mul_jacobians_match_dual` on every group; `just test`, `just lint`.
2. `Gaussian::{between, compose, inverse}`, the two kernels, `reference::gaussian_{between,
   compose}`, the laws, the negative controls, the bench rows, `PHASE5.md` §5, and decision 6's
   $k$ as measured. Verified by the twins at both sides and precisions, the laws, the controls,
   `just no-std`, `just wasm`.
3. The release: `0122`, `0123` and `0124` ship together as `0.0.15`, cut under `0100` (changelog,
   baselines blessed where a maximum was set, determinism digests for the new ids, every existing
   digest unchanged). Verified by `just envelope` and `just determinism`; the cut is the owner's.

## Further work

- `Gaussian::marginals` and a block constructor, when a consumer holds the blocks rather than the
  joint matrix.
- The second-order mean of a correlated `between` (GG.15(c)), applied as a mean correction.
- A square-root form, when a consumer supplies a factor.
