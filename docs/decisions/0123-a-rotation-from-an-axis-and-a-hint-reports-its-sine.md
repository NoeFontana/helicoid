# 0123: A rotation from an axis and a hint reports its sine, not a verdict

**Status:** ready
**Owner:** @NoeFontana
**Implementation:** (filled in as work lands)

> **Amended in place, 2026-12-15 (before release).** Decision 2's sine, its last two frame steps and
> its rotation change; nothing else does. The deep tier's envelope had left three excesses over
> nalgebra unresolved: `psi:pi/2` 4.00 against 2.10 `u`, `scale:z:1e±150` 2.97 and 2.43 against
> 2.70 and 2.32, `psi:1e-1@f32` 2.09 against 2.03. Over 2 000 draws per stratum (scratch, 60
> digits) the quaternion was already at nalgebra's level, and the 4.00 was the sine,
> $\mu/(\lVert z'\rVert n_x) = 1 + 4\mathsf u$ at $\psi = \pi/2$, three norms, a product and a quotient
> each carried at full weight. Now:
> - **The sine** is $\mu/\operatorname{hypot}(\mu, d)$, $d = z'\cdot x'$ (Lagrange's identity), as
>   $1/\sqrt{1 + r^2}$ or $r/\sqrt{1 + r^2}$ with $r \le 1$ the smaller over the larger: $\mu$'s and
>   $d$'s errors enter weighted by $\cos^2\psi$, the sine is exactly 1 near $\pi/2$ and never
>   above it. Largest error over 2 000 draws per $\psi$, binary64: $2.05\mathsf u$ (at $\psi = 1$;
>   the quotient read $4.86$ at $1.3$), $0.77$ at $0.1$, $0$ at $\pi/2$; binary32 $1.75$. It is not
>   $\lesssim 1\mathsf u$ everywhere: the exact sine of the scaled pair rounded once reads $0.82$, and
>   with $\mu$ and $d$ correctly rounded and the hypotenuse in two words $1.12$, which would cost
>   Dekker products for $c$ and $d$, about 250 more operations, for a number the caller compares
>   with a tolerance.
> - **The frame** crosses $c' = c/\mathrm m(c)$ with $\hat x$ directly: $\hat y_0 = c'/n_c$ is gone,
>   since $w$ is normalized anyway (three quotients fewer; the frame's orthonormality and forward
>   error read the same).
> - **The rotation** is no longer `SO3::from_matrix` (unchanged, shipped): a private kernel takes
>   its candidates and pivot, forms Shepperd's column $4q_jq$ exactly in two words (two-sums of the
>   entries), scales it by $y = \tfrac12/\sqrt{c_j}$ with each product's error (Dekker's halves, no
>   fused multiply-add) and makes one Newton step on the norm, computed to $\mathsf u^2$: every
>   component is rounded once from a value exact to $O(\mathsf u^2)$, so $\lvert\lVert q\rVert^2 - 1\rvert \le
>   2\mathsf u$ to first order (SO.16(d)). Over 2 000 draws per stratum, binary64 (helicoid before,
>   after; nalgebra): $R(q)e_x$ off $x$ at most $3.81$, $2.62$; $4.46$; $\lvert\lVert q\rVert^2 - 1\rvert$ $3.21$,
>   $1.58$; $4.35$; the direction times $\sin\psi$ at $\psi = \pi/2$ $2.35$, $1.33$; $2.13$, and below
>   nalgebra's on every stratum. Binary32 at $\psi = 0.1$, $\pi/2$: axis $3.81$, $4.05 \to 2.38$,
>   $2.90$ (nalgebra $4.50$, $3.91$), norm $2.91$, $2.83 \to 1.57$, $1.30$ ($4.14$, $3.76$). Cheaper
>   variants each lose a target: no Newton step reads the norm at $4.9\mathsf u$, a rounded
>   $\lVert k\rVert^2$ at $3.1$, no product errors the axis at $3.4$, a rounded column $3.35$.
> - **Cost**, `so3/from_x_axis_z_hint` (`groups`, interleaved A/B on one pinned core of a loaded
>   host, six runs, medians): binary64 57.9 → 71.9 ns (1.24×), binary32 76.6 → 79.2 ns (1.03×); the
>   Jacobian rows 1.00× to 1.06×.
> - **Corpus** (12 records per stratum): `so3_from_x_z` at most $1.94\mathsf u$ at binary64 (the
>   `exact:zero-z` basis frame; every `psi:*` and `scale:*` at most $1.54$), $1.77\mathsf u$ at
>   binary32; no excess over nalgebra. `so3_from_x_z_jac` at most $4.91$ and $6.60\mathsf u$, from
>   the frame's own rounding at $\psi = \pi/2$ ($4.63$ and $4.97$ before; the frame's forward error has
>   the same distribution over 3 000 draws).

## Context

A sensor-model consumer rectifies a stereo pair: the rectified frame has its $x$ axis along the
baseline $b$, exactly, and its $z$ axis as close as possible to the mean forward direction
$m = e_z + Re_z$. It needs $R = [\hat x\ \hat y\ \hat z]$, differentiable in the pose, and a
statement of when the construction is degenerate. A calibration consumer builds the same frame.
The construction is any frame fixed by one trusted direction and one preferred one:

$$
\hat x = \frac{x}{\lVert x\rVert},\qquad
\hat z = \frac{z - (z\cdot\hat x)\hat x}{\lVert z - (z\cdot\hat x)\hat x\rVert},\qquad
\hat y = \hat z\times\hat x,\qquad R = [\hat x\ \hat y\ \hat z] \in \mathrm{SO}(3),
$$

for $x \ne 0$ and a hint $z$ at an angle $\psi \in (0, \pi)$ from it. `helicoid` 0.0.14 has no
constructor from directions, and a consumer writing one gets wrong, invisibly to tests at
$\psi \approx \pi/2$: the handedness ($\hat z \times \hat x$, not $\hat x \times \hat z$); whether $R$
or $R^\top$ is the frame's pose; orthogonality at small $\psi$; and the side and frame of the
Jacobian. That is record `0049`'s test.

**The textbook form loses orthogonality as $1/\sin\psi$.** A scratch harness (binary64, Python
floats, which are IEEE without a fused multiply-add; 400 draws per row, $\lVert x\rVert$ and
$\lVert z\rVert$ uniform in $[0.5, 2]$, directions uniform, $z$ at the angle $\psi$ from $x$ before
rounding; mpmath at 120 digits from the stored inputs for the reference) read, as maxima in $u$:

| $\psi$ | decision 2: $\lVert\hat R^\top\hat R - I\rVert_F$ | its forward error $\times\sin\psi$ | one projection: orthogonality | `face_towards`: orthogonality |
|---|---|---|---|---|
| $10^{-12}$ | 6.84 | 1.07 | $6.0\times10^{12}$ | $8.7\times10^{11}$ |
| $10^{-8}$ | 7.14 | 0.99 | $6.9\times10^{8}$ | $6.3\times10^{7}$ |
| $10^{-4}$ | 6.49 | 1.07 | $5.5\times10^{4}$ | $6.5\times10^{3}$ |
| $10^{-1}$ | 7.33 | 1.02 | 58.7 | 7.36 |
| $\pi/2$ | 6.52 | 3.39 | 6.62 | 7.02 |
| $\pi - 10^{-4}$ | 6.49 | 0.71 | $5.6\times10^{4}$ | $6.8\times10^{3}$ |
| $\pi - 10^{-8}$ | 6.55 | 0.84 | $5.8\times10^{8}$ | $6.2\times10^{7}$ |

"One projection" is the definition evaluated as written. `face_towards` is nalgebra 0.35's
`Rotation3::face_towards(dir, up)` (`dir` normalized, `normalize(up × dir)`, then one more cross
product), relabelled to this frame: two cross products, the first of which is orthogonal to its
factors only to $u\lVert a\rVert\lVert b\rVert$, which is $u/\sin\psi$ of its own length. The forward
error of every form is at its conditioning ($u/\sin\psi$, SO.17); orthogonality is what separates
them. At binary32 (numpy `float32`, the same protocol, $\psi$ from $10^{-6}$ to $\pi - 10^{-4}$)
decision 2 read at most 7.62 and 3.56 in the two columns. Scaled inputs ($\lVert x\rVert$ or
$\lVert z\rVert$ at $10^{\pm150}$, both at $10^{150}$, and $(10^{-300}, 10^{300})$, $\psi = 0.7$)
read at most 8.78, 2.91, and 3.42 $u$ on $\sin\psi$, every output finite.

`svd3`'s exact power-of-two ladder, which would scale the inputs, is crate-private to
`helicoid-linalg`; decision 2 needs none.

## Decision

1. **The surface**, beside `SO3::from_matrix` and `SO3::act_jacobians`:

   ```rust
   impl<S: Real> SO3<S> {
       /// `(R, sin ψ, valid)`: `R = [x̂ ŷ ẑ]`, `x̂` along `x` exactly, `ẑ` the hint `z` made
       /// orthogonal to it, `ŷ = ẑ × x̂`.
       pub fn from_x_axis_z_hint(x: Vec3<S>, z: Vec3<S>) -> (Self, S, S::Mask);
       /// `(R, ∂δ/∂x, ∂δ/∂z, sin ψ, valid)`, `δ` the perturbation of `R` on side `Sd`.
       pub fn from_x_axis_z_hint_jacobians<Sd: Side>(
           x: Vec3<S>, z: Vec3<S>,
       ) -> (Self, Mat3<S>, Mat3<S>, S, S::Mask);
   }
   ```

   The name states which axis is exact and which is a hint (R3). One pair of axes, the one a
   consumer names (`0044`). The vectors are by value, as `act`'s are. Both functions share one
   private kernel, so the rotation, the sine and the mask of the second are the first's to the bit.

2. **The algorithm** (`NUMERICS.md` gains §23, `maths/so3.md` SO.16–SO.17). With $\mathrm{m}(v)$
   the largest $\lvert v_i\rvert$, by `lt` and `select`:
   1. $x' = x/\mathrm m(x)$, $z' = z/\mathrm m(z)$, componentwise **divisions** (not a reciprocal
      and three products), with the safe argument $1$ where $\mathrm m = 0$.
   2. $c = z' \times x'$, `Vector::cross`. $c$ is exactly $0$ for every exactly parallel stored pair
      (SO.16(a)).
   3. $n_x = \lVert x'\rVert$, $\hat x = x'/n_x$.
   4. $c' = c/\mathrm m(c)$, $n_c = \lVert c'\rVert$ (safe argument $1$ for $\mathrm m(c)$ where
      $\mathrm m(c) = 0$).
   5. $w = \hat x \times c'$, $\hat z = w/\lVert w\rVert$; $\hat y = \hat z \times \hat x$. These two
      cross products take factors orthogonal to within $u/\sin\psi$, so each is orthogonal to its
      factors to a few $u$ of its own length: the frame is orthonormal at every $\psi$.
   6. $\mu = \mathrm m(c)\,n_c$, $d = z'\cdot x'$, $a = \lvert d\rvert$; $r = \min(a, \mu)/\max(a, \mu)$
      by `le` and `select`; $\sin\psi = 1/\sqrt{1 + r^2}$ where $a \le \mu$, else $r/\sqrt{1 + r^2}$,
      one quotient of the selected numerator ($\mu/\operatorname{hypot}(\mu, d)$ by Lagrange's
      identity, SO.16(e)).
   7. $R$ is the quaternion of $F = [\hat x\ \hat y\ \hat z]$ by `SO3::from_matrix`'s candidates
      and pivot $j$, to the bit, and then, in two words without a fused multiply-add: Shepperd's
      column $k = 4q_jq$ exactly as $h + l$ (two-sums), $y = \tfrac12/\sqrt{c_j}$,
      $v_i = \mathrm{fl}(h_iy)$, $t_i = (h_iy - v_i) + l_iy$ (Dekker), $e = 1 - \sum(v_i + t_i)^2$ to
      $u^2$, $q_i = v_i + (t_i + v_ie/2)$ (SO.16(d), `NUMERICS.md` §23's order). `SO3::from_matrix`
      is unchanged.

   Every norm is of a vector whose largest entry is $\pm1$, so no square overflows and none
   underflows to zero at any finite scale. Square roots and divisions only: no transcendental, so
   D16 holds with nothing new to argue.

3. **The mask and the degenerate arms.** `valid` is set iff all six inputs are finite (each
   $v\cdot0 \le 0$, the form of `helicoid-linalg`'s internal test), $\mathrm m(x) > 0$ and
   $\mathrm m(c) > 0$: comparisons with zero (R4, D4). Where it is clear:
   - a non-finite input gives a NaN rotation, sine and Jacobians, never a plausible rotation
     (`nearest_rotation`'s rule, R6);
   - $x = 0$ gives the identity and $\sin\psi = 0$;
   - $x \ne 0$ and $c = 0$ keeps $\hat x$ and takes the other two axes from `S2Chart`'s oriented
     basis at $\hat x$, $(\hat y, \hat z) = (b_1, b_2)$ with $b_1 \times b_2 = \hat x$ (`0082`), with
     no cancellation; $\sin\psi = 0$;
   - the Jacobians of a finite degenerate input are zero.

   The arm goes through `S::branch`, `#[cold]` on a scalar. By SO.16, a clear mask on finite
   $x \ne 0$ means $z$ is exactly parallel to $x$ (or zero), or $\sin\psi \le (2 + \sqrt2)u$ to first
   order, or a product $z'_ix'_j$ fell below the normal range. A scratch search over 100,000
   near-parallel pairs (each component of $kx$ moved one ulp with probability 0.3) found 20,221
   with $c = 0$, the largest exact $\sin\psi$ among them $0.86u$; every exactly parallel pair, with
   a power-of-two or a general exact ratio (20,000 each), cleared. Where the mask stays set at
   $\sin\psi$ of a few $u$, $c'$'s direction is noise but the frame is not: over 264,056 such pairs
   (each component of $kx$ moved one ulp up or down with probability 0.5) it read at most $8.69u$
   off orthonormal (measured with the $\hat y_0 = c'/n_c$ the amendment removed).

4. **The sine is the conditioning, and the caller reads it.** $\lVert\partial R/\partial z\rVert =
   1/(\lVert z\rVert\sin\psi)$ (SO.17). A hint at $\psi = 10^{-12}$ is valid, and its $\hat z$ is
   noise at the $10^{-4}$ level. No tolerance is typed here (D5): a consumer compares $\sin\psi$
   with its own bound.

5. **The Jacobians.** For the right side, $R \leftarrow R\,\mathrm{Exp}(\delta)$ with $\delta$ in the
   frame's own axes (SO.17):

   $$
   \frac{\partial\delta}{\partial x} = \frac{1}{\lVert x\rVert}
   \begin{bmatrix}\cot\psi\ \hat y^\top\\ -\hat z^\top\\ \hat y^\top\end{bmatrix},\qquad
   \frac{\partial\delta}{\partial z} = -\frac{1}{\lVert z\rVert\sin\psi}
   \begin{bmatrix}\hat y^\top\\ 0\\ 0\end{bmatrix}.
   $$

   The left side is $R$ times these ($\mathrm{Ad}_R = R$), formed as the outer products
   $(\cot\psi\,\hat x\hat y^\top - \hat y\hat z^\top + \hat z\hat y^\top)/\lVert x\rVert$ and
   $-\hat x\hat y^\top/(\lVert z\rVert\sin\psi)$, not as a matrix product. From the scaled quantities:
   $1/\lVert x\rVert = 1/(\mathrm m(x)\,n_x)$, $1/(\lVert z\rVert\sin\psi) = n_x/(\mathrm m(z)\,\mathrm m(c)\,n_c)$,
   $\cot\psi = (z'\cdot x')/(\mathrm m(c)\,n_c)$; $\hat y$, $\hat z$ are the returned frame's columns.
   The dispatch is `match Sd::IS_RIGHT`, as `act_jacobians`'.

6. **Verification.**
   - **Corpus ids `so3_from_x_z` and `so3_from_x_z_jac`** at binary64 and binary32 (`@f32`,
     inputs exactly binary32). Inputs $x$, $z$; outputs $q$, $\sin\psi$, `valid`, and for the second
     the four $3\times3$ blocks (`Jx`, `Jz` per side). Reference: the definition in exact
     arithmetic on the stored inputs at 120 digits, rounded; `valid` decided in rationals; the
     Jacobians by the calculus derivative, cross-checked by `mp.diff`. Strata: `psi:1e-12`,
     `psi:1e-8`, `psi:1e-4`, `psi:1e-1`, `psi:pi/2`, `psi:pi-1e-4`, `psi:pi-1e-8`;
     `scale:x:1e-150`, `scale:x:1e150`, `scale:z:1e-150`, `scale:z:1e150`, `scale:both:1e150`;
     `exact:parallel` (power-of-two and general exact ratios), `exact:zero-x`, `exact:zero-z`,
     `nonfinite` (expected non-finite, §11). The binary32 strata stop at `psi:1e-6` and
     `scale:*:1e±30`: `psi:1e-6`, `psi:1e-4`, `psi:1e-1`, `psi:pi/2`, `psi:pi-1e-4`,
     `scale:*:1e±30`, and the twins of the exact strata and `nonfinite`.
   - **Metric** (`NUMERICS.md` §11 gains it): the largest of the quaternion's direction metric
     (`so3_from_matrix`'s) weighted by $\sin\psi$ of the reference (0 where the reference is not
     unique); the angle between $R(\hat q)e_x$ and $x$, unweighted (the exact axis); the
     orthonormality of $R(\hat q)$ read on the quaternion, $\lvert\lVert\hat q\rVert^2 - 1\rvert/u$;
     $\lvert\widehat{\sin\psi} - \sin\psi\rvert/u$; and $1/u$ where `valid` is set on an exactly
     degenerate input, or is clear where the reference $\sin\psi > 4u$. For the Jacobians, forward
     error against the reference weighted by $\sin^2\psi$ (the $\cot\psi$ entry's derivative is
     $1/\sin^2\psi$), in each block's units: $\lVert\hat J - J\rVert_F\lVert v\rVert\sin^2\psi/u$, $v$
     the input the block differentiates by.

     *Amended at implementation.* $\lVert\hat R^\top\hat R - I\rVert_F$ of $R(\hat q)$, as first
     written, is a quaternion's norm drift and the matrix's own rounding (about $20u$ for
     `to_matrix`): a frame that is not orthonormal before `SO3::from_matrix` comes out as a unit
     quaternion whose every axis is tilted by the frame's error, at $u/\sin\psi$, which the
     $\sin\psi$ weight brings back to $O(u)$. The single projection then read $2.08u$ at
     $\psi = 10^{-8}$, the clean frame's figure. The exact axis $R(\hat q)e_x$ is conditioned at 1 at
     every $\psi$ and reads it at $2.1\times10^8u$; the norm drift stays as the orthonormality term.
     The $\sin^2\psi$ weighting of the Jacobians is kept: it is the relative error over the
     problem's relative condition number $1/\sin\psi$, $O(1)$ on the shipped blocks at every
     $\psi$ (at most $4.63u$, binary64, $4.97u$, binary32; $4.91u$ and $6.60u$ after the
     2026-12-15 amendment), where the relative error alone reads the conditioning
     ($6.1\times10^3u$ at $\psi = 10^{-4}$).
   - **Oracle:** nalgebra's `Rotation3::face_towards(&x, &z)` (`runners/nalgebra`), relabelled
     $[\hat x\ \hat y\ \hat z] = [z'\ x'\ y']$ of its columns. It has no mask and no Jacobians; it
     answers `so3_from_x_z`'s non-degenerate strata (NaN where an input is not finite, either is
     zero, or $z \times x$ rounds to zero). *Context*'s table predicts it loses
     orthogonality below $\psi \approx 10^{-1}$, which the metric scores.
   - **Seeded defects:** $\hat y = \hat x \times \hat z$ (a left-handed frame, which `from_matrix`
     turns into some rotation: caught by the forward error at every stratum); the single projection (caught at
     `psi:1e-8`, `psi:1e-6@f32`, on the exact axis); $c = z \times \hat x$ in place of $z' \times x'$
     (caught at `exact:parallel` on the mask).
   - **Twin (§14).** The Jacobians: `Dual<S, 6>` through `from_x_axis_z_hint` and `rminus`
     (`lminus` for the left), in $x$ and $z$
     (`from_x_axis_z_hint_jacobians_match_dual`); the value is a primitive with its corpus ids (D7).
   - **Laws** (`laws.rs`): equivariance, $\mathrm{from}(Qx, Qz) = Q\,\mathrm{from}(x, z)$ within the
     metric's bound; invariance under positive scaling of either argument, bit for bit for powers of
     two that keep the inputs normal; $R\,e_x$ parallel to $x$ and $(R\,e_z)\cdot z > 0$ where valid.
   - **Bench rows** `so3/from_x_axis_z_hint` and `so3/from_x_axis_z_hint_jacobians/{right,left}` at
     both precisions.

## Rationale

- **The sine by Lagrange's hypotenuse, not by the norms.** $\lVert c\rVert^2 + d^2 =
  \lVert z'\rVert^2\lVert x'\rVert^2$ takes the two norms out: what is left, $\mu$ and $d$, enters with
  weight $\cos^2\psi$, which vanishes where the quotient was worst. The squared form
  $\sqrt{\mu^2/(\mu^2 + d^2)}$ and $\mu/\sqrt{\mu^2 + d^2}$ read up to 2.0 and 3.0 `u` and
  need an underflow arm; the hypotenuse in two words on the rounded $\mu$, $d$ gains 0.35 `u`.
- **The rotation's quaternion in two words, not `SO3::from_matrix`.** Shepperd's quotients round the
  column and its scale apart, so the quaternion's norm and the exact axis carry `from_matrix`'s
  rounding on top of the frame's; changing `from_matrix` would move shipped bits. The private
  kernel keeps its pivot and so its branch, and spends only sums, products and their error terms
  (no root or quotient waits on the column), which is why it costs a quarter of the value row
  rather than doubling it.
- **Three cross products, not a projection.** Same operation count as the definition's two
  projections, orthonormal at every $\psi$ (*Context*). Gram–Schmidt twice, as `rq3` does (`0117`),
  would also work, at the cost of a second projection and its dot products.
- **Scaled by the largest entry, with a division.** `svd3`'s ladder is private to
  `helicoid-linalg`, and exporting it would add a public item and its own stratum for one caller.
  Division by the largest entry is the same scaling up to rounding of each component, which a
  direction does not see; it keeps exactness where the mask needs it, since $z_i/\mathrm m(z)$ and
  $x_i/\mathrm m(x)$ are the same real number for an exactly parallel pair and round alike (SO.16(a)).
  The reciprocal-and-multiply form does not: $1/\mathrm m(z)$ and $1/\mathrm m(x)$ round separately.
- **$z' \times x'$, not $z \times \hat x$.** $\hat x$ is rounded componentwise, so $z \times \hat x$ is
  not zero on an exactly parallel pair, and the mask would disagree with the exact test.
- **Returned, not thresholded.** `Mat3::inverse_adj`'s rule ("the caller decides what `det`
  means") and D5: the sine carries the conditioning and the caller owns the bound.
- **A finite frame where only the hint failed.** The identity in both cases would be simpler and
  would discard a correct axis; `S2Chart`'s basis is already oriented and cancellation-free.
- **In `helicoid`, not `helicoid-linalg`.** The output is a rotation with a tangent and a side; a
  `Mat3` routine beside `nearest_rotation` with the quaternion and Jacobians on top would be two
  items for one operation.
- **Closed-form Jacobians.** A grid kernel should not carry a `Dual<S, 6>` through a constructor;
  the structure is the geometry, with two zero rows, three multiples of $\hat y^\top$ and one of
  $\hat z^\top$. $\partial\delta/\partial z$ has rank one (the hint only turns the frame about
  $\hat x$); $\partial\delta/\partial x$ annihilates $x$ and has rank two; at $\psi = \pi/2$ the roll
  coupling $\cot\psi$ vanishes.
- **Not offered.** Other axis pairs (an exact $z$ with an $x$ hint is a cyclic relabelling, added
  when a consumer names it); the minimal rotation between two directions, a different map with a
  different singularity (the antipode), which `S2Chart` covers.

## Consequences

- `NUMERICS.md` gains §23 (decisions 2, 3, 5), a §11 metric, a §12 row (every input accepted,
  nothing asserted) and a §14 row; `API.md` R6's list of routines that assert nothing gains
  `SO3::from_x_axis_z_hint` and its Jacobians, and §3 their rows.
- `s2.rs`'s private `basis` becomes `pub(crate)`; its body does not change.
- `maths/so3.md` gains SO.16–SO.17.
- Two corpus ids with `PHASE1.md` rows, coverage, envelope rows, the nalgebra runner's answer and
  three seeded defects.
- No shipped body changes; every existing digest stays. `helicoid::coeffs`' four error-free terms
  (`halves`, `square_error`, `product_error`, `sum_error`) become crate-visible, their bodies unchanged.
- `PHASE6.md` §0.0 gains a row under §4.

## Implementation plan

1. Generator ids `so3_from_x_z` and `so3_from_x_z_jac`, strata, the §11 metric, the three seeded
   defects, the nalgebra runner entry. Verified by `just corpus-check` and
   `just conformance --self-test`.
2. `SO3::from_x_axis_z_hint`, the `NUMERICS.md` §23, §11, §12 and `API.md` lines, the laws and the
   bench row. Verified by the laws, `just conformance`, `just no-std`, `just wasm`.
3. `SO3::from_x_axis_z_hint_jacobians::<Sd>`, the §14 row and its bench rows. Verified by
   `from_x_axis_z_hint_jacobians_match_dual` at both sides and `just conformance` on
   `so3_from_x_z_jac`.

The release is the one that ships `0122`, `0123` and `0124` together, after `0124`'s last step.

## Further work

- Other axis pairs, when a consumer names one.
