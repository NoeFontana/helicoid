# helicoid — Numerics: formulas, series, domains

> **Companions:** [`PROJECT.md`](./PROJECT.md) D3–D9, D16;
> [`0002`](./decisions/0002-one-convention-for-a-stack-that-already-disagrees.md) (conventions),
> [`0004`](./decisions/0004-switch-points-are-generated-not-typed.md) (switch points),
> [`0005`](./decisions/0005-the-jacobian-is-a-dual-matrix.md) (Jacobian structure),
> [`0006`](./decisions/0006-the-instrument-comes-first.md) (the instrument).

Every formula a phase implements, **already stated in this repository's conventions**
(rotation-first, right perturbation, Hamilton `w`-first). Literature formulas (Barfoot, Solà,
Sophus) are translation-first; they have been permuted here. **Never permute them again in your
head: implement what is written.** The whole document is **NORMATIVE** except §13.

A formula here is a claim; the corpus is its test. The generator never uses these closed forms: it
computes from definitions (`PHASE1.md` §4.3), so a wrong line in this file fails the envelope.

## 0. Status

| Section | Status |
|---|---|
| §1–§12, §14, §15, §17, §20 | **Ready** (§9 Sim(3) by [`0070`](./decisions/0070-sim3-a-structured-jacobian-and-a-series-on-delta.md)) |
| §13 | **Informative** (literature references; non-normative) |
| §16 | **Ready** ([`0031`](./decisions/0031-what-the-cubic-port-inherits.md)) |
| §18 | **Ready** ([`0101`](./decisions/0101-svd3-is-one-sided-jacobi-on-eig3-s-rotation.md)) |
| §19 | **Ready** ([`0102`](./decisions/0102-the-nearest-rotation-takes-newton-where-it-is-well-posed.md), [`0122`](./decisions/0122-the-chordal-mean-returns-the-polar-eigenvalues.md)) |
| §21 | **Ready** ([`0114`](./decisions/0114-a-spline-evaluates-the-window-it-is-handed.md), [`0115`](./decisions/0115-the-spline-tables-are-exact-integers.md), [`0120`](./decisions/0120-the-spline-owes-a-third-derivative.md)); implemented in `helicoid-spline` |
| §22 | **Ready** ([`0117`](./decisions/0117-rq-and-lq-are-gram-schmidt-twice-on-scaled-rows.md)) |
| §23 | **Ready** ([`0123`](./decisions/0123-a-rotation-from-an-axis-and-a-hint-reports-its-sine.md)) |

## 1. Conventions

- **Quaternions.** $q = (w, x, y, z) = w + x\,i + y\,j + z\,k$, Hamilton ($i^2 = j^2 = k^2 = ijk = -1$),
  stored `w` first. Active: $v' = q\,v\,q^*$. With $u = (x, y, z)$:
  $R(q) = (w^2 - \|u\|^2)\,I + 2\,u u^\top + 2w\,[u]_\times$, evaluated as
  $(1 - 2\|u\|^2)\,I + 2\,u u^\top + 2w\,[u]_\times$, equal for a unit $q$: the diagonal is
  $1 - 2(u_j^2 + u_k^2)$ ([`0092`](./decisions/0092-r-of-q-takes-the-unit-diagonal.md)).
- **SE_N(3).** $X = (R, x_1, \dots, x_N)$, i.e. the $(3+N)\times(3+N)$ matrix
  $\begin{bmatrix} R & x_1 \cdots x_N \\ 0 & I_N \end{bmatrix}$. Composition
  $XY = (R_X R_Y,\ R_X y_i + x_i)$; inverse $(R^\top, -R^\top x_i)$. SE(3) is $N = 1$ with $x_1 = t$;
  `a * b` is $T_{a x}\,T_{x b}$ and `X * p` is $R p + t$.
- **Tangents are rotation-first.** $\tau = [\varphi;\ \rho_1;\ \dots;\ \rho_N] \in \mathbb{R}^{3+3N}$;
  a twist is $[\omega; v]$. Hat:
  $\tau^\wedge = \begin{bmatrix} \varphi^\wedge & \rho_1 \cdots \rho_N \\ 0 & 0 \end{bmatrix}$,
  $\varphi^\wedge = [\varphi]_\times$. SE(2): $[\theta; \rho]$. Sim(3): $[\varphi; \rho; \sigma]$.
- **Exp/Log.** $\mathrm{Exp}(\tau) = \exp(\tau^\wedge)$. $\mathrm{Log}$ is its inverse on the canonical
  branch $\theta = \|\varphi\| \in [0, \pi]$.
- **Perturbations.** Right (default): $X \oplus_R \tau = X\,\mathrm{Exp}(\tau)$,
  $Y \ominus_R X = \mathrm{Log}(X^{-1} Y)$. Left: $X \oplus_L \tau = \mathrm{Exp}(\tau)\,X$,
  $Y \ominus_L X = \mathrm{Log}(Y X^{-1})$.
- **Adjoints.** $X\,\mathrm{Exp}(\tau)\,X^{-1} = \mathrm{Exp}(\mathrm{Ad}_X\,\tau)$;
  $\mathrm{ad}_\tau\,\sigma = [\tau^\wedge, \sigma^\wedge]^\vee$.
- **Jacobians of Exp.** $\mathrm{Exp}(\tau + \delta) \approx \mathrm{Exp}(\tau)\,\mathrm{Exp}(J_r(\tau)\,\delta)
  \approx \mathrm{Exp}(J_l(\tau)\,\delta)\,\mathrm{Exp}(\tau)$, and
  $J_l(\tau) = J_r(-\tau) = \mathrm{Ad}_{\mathrm{Exp}(\tau)}\,J_r(\tau)$.

## 2. Notation and generic identities

### 2.1 Notation

$\theta^2 = \varphi \cdot \varphi$ is always computed as a dot product, never as the square of a
`sqrt`. $\theta = \sqrt{\theta^2}$ is formed only inside an exact arm, at the safe argument
(`PROJECT.md` §7). $W = \varphi^\wedge$. $u$ is the unit roundoff of the precision: $2^{-53}$ (`f64`,
`Dual<f64, N>`) or $2^{-24}$ (`f32`).

### 2.2 Dual-matrix notation for SE_N(3) Jacobians

A structured Jacobian `SEn3Jac { diag: A, col: [B_1, …, B_N] }` denotes the rotation-first dense
matrix

$$
\begin{bmatrix} A & 0 & \cdots & 0 \\ B_1 & A & & \\ \vdots & & \ddots & \\ B_N & & & A \end{bmatrix},
$$

written $A + \epsilon B$. Products and inverses (0005):
$(A + \epsilon B)(C + \epsilon D) = AC + \epsilon\,(B_i C + A D_i)$ and
$(A + \epsilon B)^{-1} = A^{-1} - \epsilon\,A^{-1} B_i A^{-1}$.

### 2.3 Sides and their Jacobians

Each side's Jacobians are expressed **in that side's perturbation convention**. Right: perturb as
$X \oplus_R \delta$. Left: perturb as $X \oplus_L \delta$.

| Operation | Right: $\partial/\partial$ first | Right: $\partial/\partial$ second | Left: $\partial/\partial$ first | Left: $\partial/\partial$ second |
|---|---|---|---|---|
| $X \oplus \tau$ | $\mathrm{Ad}_{\mathrm{Exp}(\tau)}^{-1}$ | $J_r(\tau)$ | $\mathrm{Ad}_{\mathrm{Exp}(\tau)}$ | $J_l(\tau)$ |
| $\tau = Y \ominus X$ ($\partial/\partial Y$, $\partial/\partial X$) | $J_r^{-1}(\tau)$ | $-J_l^{-1}(\tau)$ | $J_l^{-1}(\tau)$ | $-J_r^{-1}(\tau)$ |
| $X^{-1}Y$ ($\partial/\partial Y$, $\partial/\partial X$) | $I$ | $-\mathrm{Ad}_{X^{-1}Y}^{-1}$ | $\mathrm{Ad}_X^{-1}$ | $-\mathrm{Ad}_X^{-1}$ |
| $XY$ | $\mathrm{Ad}_Y^{-1}$ | $I$ | $I$ | $\mathrm{Ad}_X$ |
| $X^{-1}$ | $-\mathrm{Ad}_X$ | — | $-\mathrm{Ad}_X^{-1}$ | — |
| $\mathrm{Exp}(\tau)$ | $J_r(\tau)$ | — | $J_l(\tau)$ | — |
| $\mathrm{Log}(X)$ | $J_r^{-1}(\mathrm{Log}\,X)$ | — | $J_l^{-1}(\mathrm{Log}\,X)$ | — |

The $X^{-1}Y$ row is `LieGroup::between_jacobians` ($a = X$, $b = Y$;
[`0124`](./decisions/0124-a-joint-law-s-operations-form-their-own-jacobians.md),
[`0129`](./decisions/0129-between-uniform-actions-and-fused-spline-jacobians.md), GG.15(a)). It is
the $\ominus$ row before $\mathrm{Log}$: $J_r^{-1}(\tau)$ times $(\partial/\partial Y,\ \partial/\partial X)$
is $(J_r^{-1}, -J_l^{-1})$, through $J_l = \mathrm{Ad}_{\mathrm{Exp}\,\tau}J_r$. Each adjoint is
of a computed group element, $\mathrm{Ad}_{X^{-1}Y}^{-1}$ that of `LieGroup::between(b, a)`
$= Y^{-1}X$ and $\mathrm{Ad}_X^{-1}$ that of `a.inverse()`, never `Jac::inverse`; the negation is
`Jac::neg`, exact. `LieGroup::between(a, b)` is $a^{-1}b$ itself: the composition by default,
`SEn3` and `Sim3` (the subtraction before the rotation,
[`0048`](./decisions/0048-the-relative-transform-pair-earns-the-surface-dot-and-norm-do-not.md))
where overridden; `LieGroup::mul_inv` is $a\,b^{-1}$.

**A joint law through a group operation** (`Gaussian::{between, compose}`,
[`0124`](./decisions/0124-a-joint-law-s-operations-form-their-own-jacobians.md), GG.15). The joint
`Gaussian<S, Product<G, G>, Sd, 2D>` stores $\Sigma = \begin{bmatrix}\Sigma_{aa} & \Sigma_{ab}\\ \Sigma_{ba} & \Sigma_{bb}\end{bmatrix}$,
$\Sigma_{ab} = \mathbb E[\xi_a\xi_b^\top]$ above the diagonal, $\Sigma_{ba} = \Sigma_{ab}^\top$ exactly
(`0066`). The output covariance is $[J_a\ J_b]\,\Sigma\,[J_a\ J_b]^\top$ with $[J_a\ J_b]$ a row of
the table above, each with one block $\pm I$ or both sharing a factor, so two kernels serve the
four cases and no dense Jacobian is formed:

| | $[J_a\ J_b]$ | kernel |
|---|---|---|
| right `between` ($a^{-1}b$) | $[-A,\ I]$, $A = \mathrm{Ad}_{F^{-1}}$ = `G::between(b, a).adjoint()`, $F = a^{-1}b$ | K1, $p = a$, $q = b$, $s = -1$ |
| right `compose` ($ab$) | $[A,\ I]$, $A$ = `b.inverse().adjoint()` | K1, $p = a$, $q = b$, $s = +1$ |
| left `compose` | $[I,\ A]$, $A$ = `a.adjoint()` | K1, $p = b$, $q = a$, $s = +1$ |
| left `between` | $A[-I,\ I]$, $A$ = `a.inverse().adjoint()` | K2 |

- **K1** $= A\Sigma_{pp}A^\top + s(X + X^\top) + \Sigma_{qq}$, $X = A\Sigma_{pq}$: $A\Sigma_{pp}A^\top$ by
  `Jac::sandwich::<D>`, $X$ by `Jac::apply` on the $D$ columns of $\Sigma_{pq}$ (through
  `read_dense`/`write_dense`), and the lower triangle as
  $((S_{rc} + sX_{rc}) + sX_{cr}) + (\Sigma_{qq})_{rc}$, $r \ge c$, $s = -1$ a subtraction.
- **K2** $= A\,T\,A^\top$, $T_{rc} = (((\Sigma_{aa})_{rc} - (\Sigma_{ba})_{rc}) - (\Sigma_{ba})_{cr}) + (\Sigma_{bb})_{rc}$
  on the lower triangle, mirrored, then `Jac::sandwich::<D>`.
- `Gaussian::new` mirrors the lower triangle, so the output is exactly symmetric. The means are
  `G::between(a, b)` and `a * b`. First order: the covariance is right to relative $O(\Sigma)$, the mean
  to $O(\Sigma)$, and with correlated factors the second-order mean $\tfrac12\mathbb E[u, v]$
  (GG.15(c)) is not applied. Rounding: componentwise within $\gamma_{24}\lvert J\rvert\lvert\Sigma\rvert\lvert J\rvert^\top$
  of the dense twin (§14); where the factors are strongly correlated the four terms cancel, and the
  loss is in the stored $\Sigma$ (GG.15(d): about ten digits at binary64, one at binary32).
- `Gaussian::inverse` is exact and changes the side (GG.15(a)): $\mathcal N_R(\mu, \Sigma)^{-1} =
  \mathcal N_L(\mu^{-1}, \Sigma)$ and back, the covariance copied bit for bit.

### 2.4 Action Jacobians (SE(3), rotation-first)

$\partial(X p)/\partial X$: right $[\,-R[p]_\times,\ R\,]$; left $[\,-[Rp + t]_\times,\ I\,]$.
$\partial(Xp)/\partial p = R$. SO(3): right $-R[p]_\times$, left $-[Rp]_\times$.

The inverse action, with $x = X^{-1}p$
([`0103`](./decisions/0103-the-inverse-action-has-its-own-jacobians.md)):
$\partial(X^{-1}p)/\partial X$: right $[\,[x]_\times,\ -I\,]$; left $[\,R^\top[p]_\times,\ -R^\top\,]$.
$\partial(X^{-1}p)/\partial p = R^\top$. SO(3), with $x = R^\top v$: right $[x]_\times$, left
$R^\top[v]_\times$. Right: $(X\,\mathrm{Exp}\,\tau)^{-1}p = \mathrm{Exp}(-\tau)\,x$; left:
$(\mathrm{Exp}(\tau)\,X)^{-1}p = X^{-1}\,\mathrm{Exp}(-\tau)\,p$. The right block is the hat of the
value `inv_act` returns, $R^\top$ the transpose of one $R(q)$. Never the composition
$\mathrm{act\_jacobians}(X^{-1}, p)\cdot\mathrm{inverse\_jacobian}(X)$: its right block cancels
$R^\top[p]_\times R - R^\top[t]_\times R$ down to $[x]_\times$, its left one
$[x]_\times R^\top + [R^\top t]_\times R^\top$ down to $R^\top[p]_\times$.

## 3. SO(3)

### 3.1 Exp

$q = \left(\cos\tfrac{\theta}{2},\ k(\theta)\,\varphi\right)$, with $k$ from §4. One `sin_cos` of
$\theta/2$ in the exact arm; the series arm needs no transcendental for $k$ and computes
$\cos\tfrac{\theta}{2}$ from its own series (generated alongside $k$).

### 3.2 Log

1. If $w < 0$, $q \leftarrow -q$ (implemented as `copysign`, not a branch). At $w = +0$ nothing flips:
   **at exactly $\theta = \pi$, `Log` is a function of the quaternion, not of the rotation** — $q$
   and $-q$ return $\pm\pi\hat n$.
2. $n^2 = x^2 + y^2 + z^2$; $\theta = 2\,\mathrm{atan2}(n, w)$.
3. $\varphi = r(n^2, w)\,u$ with $r = 2\,\mathrm{atan2}(n, w)/n$ (§4). On $r$'s series arms it is
   evaluated as $t + (t/w)\,(d + s\,\tau(s))$ with $t = 2u$, $d = 1 - w$ and $\tau$ the series less
   its constant term: $t$ and $d$ are exact (Sterbenz), and $r$ lies just above $2$, where rounding
   it costs a whole $u$, so this rounds once at full size instead
   ([`0090`](./decisions/0090-log-scales-its-vector-by-an-exact-two.md)). On the exact arm
   ([`0106`](./decisions/0106-log-rounds-its-vector-once-on-the-exact-arm.md)), $r$ is carried
   as $r_h + r_\ell$ with $r_h = 2a\cdot(1/n)$, $a = \mathrm{atan2}(n, w)$, and each component rounds
   once, $r_h u_i + (\epsilon_i + r_\ell u_i)$, $\epsilon_i$ the product's exact error; $n$ carries the
   errors of $n^2$ and of its root as $n_\ell$, entering $r_\ell$ as
   $(2wn_\ell/(n^2 + w^2) - r_h n_\ell)/n$. Error-free products are Dekker's, on Veltkamp halves,
   without a fused multiply-add (D16). A zero $u_i$ returns $r_h u_i$, keeping its sign. Below
   $n = 2^{-450}$ ($2^{-38}$ at `f32`) the error terms leave the normal range and the arm is
   $(2a/n)\,u$.

`Log` is exactly scale-invariant in $q$ ($\mathrm{atan2}$ and $u/n$ are), so a non-unit input within
rounding returns the `Log` of its normalization. **Never $\mathrm{acos}((\mathrm{tr}R - 1)/2)$**
(D5): it resolves $\theta$ only to $\sim\sqrt{2u}$ near $0$ and $\pi$.

### 3.3 Action

$v' = v + 2w\,(u \times v) + 2\,u \times (u \times v)$. `act_many` forms $R(q)$ once and applies it
per point; its reference twin is the per-point `act`. `inv_act` is $R^\top v$, the same sandwich of
the conjugate $q^*$, which negates $u$ exactly
([`0103`](./decisions/0103-the-inverse-action-has-its-own-jacobians.md)).

### 3.4 From a matrix

Shepperd's method: select the largest $c_j$ of $\{1 + \mathrm{tr}R, \ldots\}$, the diagonal of
$K(R) + I = 4qq^\top$ (`docs/maths/so3.md` SO.12(b)), through nested `branch`es, and form Shepperd's
quotients: the pivot $q_j = \tfrac12\sqrt{c_j}$, the other three the pivot column's entries over
$2\sqrt{c_j}$, e.g. for the trace pivot $(R_{21} - R_{12},\ R_{02} - R_{20},\ R_{10} - R_{01}) /
2\sqrt{1 + \mathrm{tr}R}$. Each axis candidate adds its own diagonal first, as `tf_tree_math`
does: $c_1 = ((1 + R_{00}) - R_{11}) - R_{22}$ and its two rotations. The pivot component comes out
positive. They are kept when $\lvert \mathrm{fl}(\lVert q\rVert^2) - 1\rvert \le \varepsilon =
16u$, twice the most any rotation rounded to the precision was measured to reach; otherwise (a
scaled or non-orthogonal $R$, NaN) the pivot's column is normalized instead, one square root and
four divisions ([`0079`](./decisions/0079-from-matrix-normalizes-a-column-of-k.md)). The quotients
round $\sqrt{c_j}$ and $1/\sqrt{c_j}$ on opposite sides where a normalization rounds every
component the same way: an exact quarter turn gets $\mathrm{fl}(\lVert q\rVert^2) = 1$ from them and
$1 - 2u$ from the column ([`0086`](./decisions/0086-from-matrix-keeps-shepperd-s-quotients-on-the-sphere.md)). **Closed form, never iterative**:
avoids iterative convergence failures (such as Müller iteration hangs on degenerate input).
Projecting an arbitrary $3\times3$ onto SO(3) is `nearest_rotation` first, the rotation
nearest in the Frobenius norm where that is unique (§19), then this.

### 3.5 Jacobians and adjoints

$$
J_r = I - a\,W + b\,W^2,\quad J_l = I + a\,W + b\,W^2,\quad
J_r^{-1} = I + \tfrac12 W + c\,W^2,\quad J_l^{-1} = I - \tfrac12 W + c\,W^2,
$$

Where $b$ is on its exact arm, $J_r$'s diagonal is formed as $\sin\theta/\theta + b\varphi_i^2$, with the
$\sin\theta/\theta$ that arm formed $b$ from: $1 + bW^2_{ii}$ is the same number, and near $\pi$ it
cancels to $n_i^2$ where the two terms of the rewrite have one sign. Below that switch the identity's
$1$ dominates and $1 + bW^2_{ii}$, one rounding, is the better reading. The off-diagonal is $W^2$'s
either way (`0089`).

$\mathrm{Ad}_R = R$, $\mathrm{ad}_\varphi = W$.

### 3.6 Renormalization

Composition never normalizes. The explicit `renormalize` applies the second-order step
$q \leftarrow q - q\,h$, $h = \eta\,(\tfrac12 - \tfrac38\eta)$, $\eta = \|q\|^2 - 1$
([`0127`](./decisions/0127-renormalize-forms-eta-exactly-and-steps-to-second-order.md); exact to
$O(\eta^3)$, no `sqrt`, no division). $\eta$ is formed from a split of each component $c$ on a fixed
grid, $h_c = (c + \sigma) - \sigma$ with $\sigma = 3\cdot2^{26}$ (`f64`) or $3\cdot2^{11}$ (`f32`)
and $l_c = c - h_c$, as $\big((h_w^2 + h_x^2) + ((h_y^2 + h_z^2) - 1)\big) +
\big(((c_w + h_w)l_w + (c_x + h_x)l_x) + ((c_y + h_y)l_y + (c_z + h_z)l_z)\big)$, the first sum exact;
and $q\,h$ is subtracted, never $q$ multiplied by a rounded $1 - h$. It repairs drift, and is a
normalization for $|\eta| \le 2^{-17.44}$ (`f64`) or $2^{-7.77}$ (`f32`) (`maths/so3.md` SO.15(a)),
where its result is $q/\|q\|$ correctly rounded but within about $2^{-22}u$ ($2^{-8}u$) of a
midpoint (SO.15(d)). The multiplier $1 - h$ is at least $\tfrac56$, so $q$ keeps its direction for
every $\eta$; repeated steps converge from every $\|q\|^2 \in (0, \tfrac73)$ and grow $q$ beyond
(SO.14(b)). The **drift band** is $|\eta| \le 2^{-26.29}$ (`f64`) or $2^{-11.79}$ (`f32`), the band of
the first-order step $q\,(3 - \|q\|^2)/2$ that `renormalize` took until `0127` (SO.14(a)): it stays
the carried domain below and `quat_renormalize`'s strata.

Construction from external data **divides by the norm**: $q \leftarrow q/\|q\|$, one `sqrt` and one
division per component, whose domain is $\|q\|^2$ normal
([`0027`](./decisions/0027-a-normalizing-constructor-normalizes.md) — every `*_normalized`
constructor normalizes, as `API.md` R6 reads it, and the step belongs to `renormalize` alone).
`from_wxyz_unchecked` debug-asserts $|\|q\|^2 - 1| \le 2^{-40}$ (`f64`; `tf_tree_math`'s `1e-12`)
or $2^{-16}$ (`f32`); every $q$ it admits is inside the step's accuracy domain by 22.6 bits in
`f64` and 8.2 in `f32`.

**Vouched and carried** ([`0058`](./decisions/0058-a-drifted-quaternion-is-carried-not-vouched-for.md)).
That bound applies to the caller who *vouches* that $q$ is unit. A consumer whose chains drift by
design *carries* $q$ instead: it builds a struct literal or uses `from_xyzw`, then moves it into
`SO3::from_quat_unchecked`. Nothing is asserted, NaN propagates, and the domain is the drift
band. §12 states each operation's error there. **The budget:** a repeated step drifts up to
$0.73u$ per product, fresh random steps at most $0.024u$. So about $10^4$ products leave the
vouched bound and about $10^8$ leave the band. Where in the chain to renormalize is the consumer's
decision.

## 4. The coefficient catalogue

**Only `helicoid::coeffs` evaluates these.** Each is a function of a branch variable ($\theta^2$,
or $n^2$ for $r$) with an exact arm and a series arm; the switch point and the number of series
terms are **generated per precision** by `cargo xtask thresholds`
([`0004`](./decisions/0004-switch-points-are-generated-not-typed.md)). The series coefficients are
generated from mpmath's Taylor expansion as exact rationals; **the leading four below are asserted
by the generator**, as a cross-check, not typed into code.

| Name | Definition | Exact arm computes | Series (leading four) | Naive cancellation | Prior |
|---|---|---|---|---|---|
| $k$ | $\sin(\theta/2)/\theta$ | definition (0/0 only) | $\tfrac12 - \tfrac{\theta^2}{48} + \tfrac{\theta^4}{3840} - \tfrac{\theta^6}{645120}$ | none | — |
| $a$ | $(1 - \cos\theta)/\theta^2$ | $2\sin^2(\theta/2)/\theta^2$ (`0089`) | $\tfrac12 - \tfrac{\theta^2}{24} + \tfrac{\theta^4}{720} - \tfrac{\theta^6}{40320}$ | $\sim 2u/\theta^2$ naive; none after rewrite | `tf_tree` D12: $\theta < 0.1$, 4 terms |
| $b$ | $(\theta - \sin\theta)/\theta^3$ | $(1 - \sin\theta/\theta)/\theta^2$ (`0089`) | $\tfrac16 - \tfrac{\theta^2}{120} + \tfrac{\theta^4}{5040} - \tfrac{\theta^6}{362880}$ | $\sim 6u/\theta^2$ | `tf_tree` D12 |
| $c$ | $1/\theta^2 - (1 + \cos\theta)/(2\theta\sin\theta)$ | $(1 - \tfrac\theta2\cot\tfrac\theta2)/\theta^2$, regular at $\pi$ (`0089`) | $\tfrac1{12} + \tfrac{\theta^2}{720} + \tfrac{\theta^4}{30240} + \tfrac{\theta^6}{1209600}$ | $\sim 12u/\theta^2$ | `tf_tree` D12 |
| $d$ | $(\theta^2 + 2\cos\theta - 2)/(2\theta^4)$ | $(1 - 2a)/(2\theta^2)$, $a$ the row above's (`0089`) | $\tfrac1{24} - \tfrac{\theta^2}{720} + \tfrac{\theta^4}{40320} - \tfrac{\theta^6}{3628800}$ | $\sim 24u/\theta^4$ naive, $\sim 24u/\theta^2$ rewritten | — |
| $e$ | $(2\theta - 3\sin\theta + \theta\cos\theta)/(2\theta^5)$ | definition — **no rewrite exists** | $\tfrac1{120} - \tfrac{\theta^2}{2520} + \tfrac{\theta^4}{120960} - \tfrac{\theta^6}{9979200}$ | $\sim 360u/\theta^4$ | — |
| $r$ | $2\,\mathrm{atan2}(n, w)/n$ | definition | $\tfrac{2}{w}\left(1 - \tfrac{s}{3} + \tfrac{s^2}{5} - \tfrac{s^3}{7}\right)$, $s = n^2/w^2$ | none (0/0) | — |
| $\alpha$ | $\sin\theta/\theta$ | $2k\cos\tfrac\theta2$ on **both** arms of `exp_coeffs`: no switch, no series of its own | (those of $k$, $\cos\tfrac\theta2$) | none (0/0) | — |

**$a$, $b$ and $d$ take $\theta^2$ as given** (`0089`): their closed forms divide by the
branch variable $z = \theta^2$, the one $W^2$ is formed from, not by the rounded root squared again,
in GTSAM's arithmetic. $c$ is Sophus's form over $\hat\theta\hat\theta$, $\hat\theta = \mathrm{fl}(\sqrt z)$,
and $e$ divides by powers of $\hat\theta$: $c$ over $z$ measured worse. Each switch is the sweep's,
regenerated against these arms.

What the "naive cancellation" column means: evaluating the definition in the exact arm keeps
$-\log_{10}$ of that relative error in digits. $e$ is the reason one global threshold is wrong by
construction: at $\theta = 10^{-2}$ it keeps about five digits, at $10^{-3}$ about one.

**Call sites evaluate coefficients in groups, inside one `branch`:** `exp_coeffs` → $(k, \cos\tfrac\theta2)$;
`jr_coeffs` → $(a, b)$; `jr_inv_coeff` → $c$, and `jr_inv_coeff_dz` → $(c, \mathrm dc/\mathrm dz)$ on its `Dual` lane (§5.4); `q_coeffs` → $(b, d, e)$; `gamma2_coeffs` → $(b, d)$;
`log_ratio` → $r$. A call site never evaluates one coefficient from the catalogue on its own.

**One public coefficient.** `helicoid::sinc(z)` returns $(\alpha, \mathrm d\alpha/\mathrm dz)$ at
$z = \theta^2$: the value $2k\cos\frac\theta2$, the derivative the `Dual<S, 1>` lane of the same
evaluation, i.e. of the arm `exp_coeffs` takes. It is a group of one built from a group, and the only
item of `coeffs` outside the crate ([`0062`](./decisions/0062-sin-theta-over-theta-is-public-and-differentiates-its-branch.md):
both outputs within $2.5u$ (`f64`) and $4.1u$ (`f32`) times their condition number for
$\theta \le 6.2$; the closed form $(b - a)/2$ of the derivative measured up to $2.3\times$ worse).

**Continuity.** At every generated switch point, $|\text{series} - \text{exact}|$ is at most the
recorded max error of that coefficient; `branch_continuity_*` tests assert it.

## 5. SE_N(3)

### 5.1 Exp and Log

$\mathrm{Exp}(\tau) = (\mathrm{Exp}(\varphi),\ J_l(\varphi)\rho_1,\ \dots,\ J_l(\varphi)\rho_N)$.
$\mathrm{Log}(X) = (\varphi = \mathrm{Log}(R),\ \rho_i = J_l^{-1}(\varphi)\,x_i)$.
$J_l(\varphi)$ and $J_l^{-1}(\varphi)$ are §3.5's (the `V` and `V⁻¹` of `tf_tree_math`).
$J_l(\varphi)\rho = \rho + a\,\varphi\times\rho + b\,\varphi\times(\varphi\times\rho)$, by two cross products;
where $b$ is on its exact arm, $\tfrac{\sin\theta}{\theta}\rho + a\,\varphi\times\rho + b\,(\varphi\cdot\rho)\,\varphi$,
the same map without the cancellation of $1 - b\theta^2 = \sin\theta/\theta$ near $\pi$ (§3.5's $J_r$
diagonal; [`0095`](./decisions/0095-exp-translation-takes-the-far-diagonal.md)).

### 5.2 Adjoints

$\mathrm{Ad}_X = R + \epsilon\,[x_i]_\times R$, i.e. `diag = R`, `col[i] = [x_i]× R`.
$\mathrm{ad}_\tau = W + \epsilon\,[\rho_i]_\times$.

### 5.3 Jacobians

$$
J_l(\tau) = J_l(\varphi) + \epsilon\,Q(\rho_i, \varphi),\qquad
J_r(\tau) = J_r(\varphi) + \epsilon\,Q(-\rho_i, -\varphi),
$$

with Barfoot's block (Barfoot 2017; Barfoot & Furgale 2014), written with §4's coefficients:

$$
\begin{aligned}
Q(\rho, \varphi) ={}& \tfrac12\,\rho^\wedge
+ b\,\big(\varphi^\wedge\rho^\wedge + \rho^\wedge\varphi^\wedge + \varphi^\wedge\rho^\wedge\varphi^\wedge\big) \\
&+ d\,\big(\varphi^\wedge\varphi^\wedge\rho^\wedge + \rho^\wedge\varphi^\wedge\varphi^\wedge - 3\,\varphi^\wedge\rho^\wedge\varphi^\wedge\big)
+ e\,\big(\varphi^\wedge\rho^\wedge\varphi^\wedge\varphi^\wedge + \varphi^\wedge\varphi^\wedge\rho^\wedge\varphi^\wedge\big).
\end{aligned}
$$

In Barfoot's translation-first order this block sits upper-right; rotation-first puts it lower-left,
which is what `col[i]` holds. The block for each $\rho_i$ is independent of the others.

The program evaluates the same block in five words (`docs/maths/se3.md` SE.8 remark (ii)),
$$
Q(\rho, \varphi) = S(\rho) + \big[a\rho - (\varphi\cdot\rho)(b - 2d)\,\varphi\big]^\wedge,\qquad
S(\rho) = b\,(\varphi^\wedge\rho^\wedge + \rho^\wedge\varphi^\wedge) - 2e\,(\varphi\cdot\rho)\,\varphi^\wedge\varphi^\wedge,
$$
$a = \tfrac12 - zd$ §3.5's $a$ (CO.4(a)), $S$ symmetric with its diagonal formed as §5.4's, and
$b - 2d = (2a - \sin\theta/\theta)/z$ where $b$ is on its exact arm (`q_five_coeffs`). $Q(-\rho, -\varphi)$ has the
same $S$ and the skew part negated
([`0097`](./decisions/0097-the-jacobian-column-is-five-words.md)).

### 5.4 Inverses

$J_r^{-1}(\tau)$ and $J_l^{-1}(\tau)$ are the dual-matrix inverse (§2.2) of §5.3,
$J_r^{-1}(\varphi) - \epsilon\,J_r^{-1}(\varphi)\,Q(-\rho_i, -\varphi)\,J_r^{-1}(\varphi)$, **evaluated in
the four words it reduces to** (`docs/maths/se3.md` SE.17; [`0093`](./decisions/0093-the-inverse-jacobian-column-is-four-words.md)):
$$
J_r^{-1}(\tau) = J_r^{-1}(\varphi) + \epsilon\,\big(\tfrac12\rho_i^\wedge + S(\rho_i)\big),\qquad
J_l^{-1}(\tau) = J_l^{-1}(\varphi) + \epsilon\,\big(-\tfrac12\rho_i^\wedge + S(\rho_i)\big),
$$
$S(\rho) = c\,(\varphi^\wedge\rho^\wedge + \rho^\wedge\varphi^\wedge) + 2c'\,(\varphi\cdot\rho)\,\varphi^\wedge\varphi^\wedge$,
with $c$ of §4 and $c' = \mathrm dc/\mathrm d\theta^2$ the `Dual` lane of $c$'s own evaluation (no
switch of its own, as `sinc`'s derivative). $\varphi^\wedge\rho^\wedge + \rho^\wedge\varphi^\wedge =
\varphi\rho^\top + \rho\varphi^\top - 2(\varphi\cdot\rho)I$; each diagonal entry of $S$ is evaluated as
$-\big(2c(\varphi_j\rho_j + \varphi_k\rho_k) + 2c'(\varphi\cdot\rho)(\varphi_j^2 + \varphi_k^2)\big)$, so
neither $\varphi\cdot\rho$ nor $\theta^2$ cancels on it. The dense Gauss–Jordan inverse of $J_r(\tau)$ is
the reference twin (§14).

### 5.5 Action (N = 1)

$X p = Rp + t$, with §2.4's Jacobians.

$X^{-1}p = R^\top(p - t)$: the subtraction first, then §3.3's `inv_act` of the difference, with
§2.4's Jacobians ([`0103`](./decisions/0103-the-inverse-action-has-its-own-jacobians.md)). The
difference rounds once relative to itself, $\lvert\mathrm{fl}(p - t) - (p - t)\rvert \le u\lvert p - t\rvert$
componentwise (exactly, where $p$ and $t$ agree to within a factor of two), so the rotation sees
$x$'s scale. **Never $R^\top p - R^\top t$**, which is `X.inverse() * p`: it rounds two vectors of
size $\lVert t\rVert$ and cancels them to $\lVert x\rVert$, losing $u\lVert t\rVert/\lVert x\rVert$.

## 6. SO(2) and SE(2)

SO(2) is a unit complex $(c, s)$: $\mathrm{Exp}\,\theta = (\cos\theta, \sin\theta)$,
$\mathrm{Log} = \mathrm{atan2}(s, c)$, $J_r = J_l = 1$, $\mathrm{Ad} = 1$.

SE(2), tangent $[\theta; \rho]$: $\mathrm{Exp} = (R(\theta),\ V(\theta)\rho)$ with
$V(\theta) = \begin{bmatrix} \alpha & -\beta \\ \beta & \alpha \end{bmatrix}$,
$\alpha = \sin\theta/\theta$, $\beta = (1 - \cos\theta)/\theta = 2\sin^2(\theta/2)/\theta$ (both 0/0
only: series from the generator, switch generated). §4's $\alpha$ (`sinc`, `0062`) is this $\alpha$;
whether SE(2) keeps it or sweeps its own switch is a measurement on `coeff_alpha`. $\mathrm{Log}$: $\theta = \mathrm{atan2}(s, c)$,
$\rho = V(\theta)^{-1} t$. $J_r$, $J_l$ and their inverses: Solà et al. 2018, Appendix (SE(2)),
**permuted to rotation-first** in the Phase 3 PR that implements them, and verified by `Dual` and
the corpus; that PR adds the permuted matrices to this section.

## 7. Integrated exponentials

$\Gamma_m(\varphi) = \sum_{n \ge 0} W^n/(n+m)!$. $\Gamma_0 = \mathrm{Exp}$; $\Gamma_1 = J_l$;
$\Gamma_2 = \tfrac12 I + b\,W + d\,W^2$. With piecewise-constant body-frame $\omega$ and $a$ over
$\Delta t$: $\Delta R = \mathrm{Exp}(\omega\Delta t)$,
$\Delta v = \Gamma_1(\omega\Delta t)\,a\,\Delta t$, $\Delta p = \Gamma_2(\omega\Delta t)\,a\,\Delta t^2$
(Barrau & Bonnabel 2020; Brossard et al. 2022). Preintegration itself is not `helicoid`'s
([`0009`](./decisions/0009-what-helicoid-does-not-own.md)).

`gamma2_coeffs` is the group $(b, d)$ over the swept switches of its members: no switch of its own,
and `q_coeffs`' $b$ and $d$ to the bit ([`0064`](./decisions/0064-the-integrated-exponentials-reuse-the-swept-switches.md)). $\Gamma_1$ is `SO3::jl` to the bit.

**Directional Jacobians** $\partial(\Gamma_m(\varphi)\,v)/\partial\varphi$, $m \in \{1, 2\}$, take
$(\sigma_{m+1}, \sigma_{m+2})$ and their $z$-derivatives from **one** evaluation of `coeffs` on
`Dual<S, 1>` seeded at $z = \theta^2$, and the chain rule on
$g = v/m! + \sigma_{m+1}\,\varphi\times v + \sigma_{m+2}\,\varphi\times(\varphi\times v)$:

$$\frac{\partial g}{\partial\varphi} = -\sigma_{m+1}\,v^\wedge + \sigma_{m+2}\big((\varphi\cdot v) I + \varphi v^\top - 2 v\varphi^\top\big) + 2\big(\sigma_{m+1}'\,\varphi\times v + \sigma_{m+2}'\,\varphi\times(\varphi\times v)\big)\varphi^\top .$$

`so3::gamma_apply_jacobians` returns $g$, this, and $\Gamma_m$ itself ($= \partial g/\partial v$) from
that evaluation ([`0066`](./decisions/0066-gamma-shares-its-coefficients-and-a-gaussian-factors-once.md)). The result is the derivative of the computed
coefficients (GG.6): finite at $\varphi = 0$, subnormal included, and as accurate as the arm that
runs — worse than the value by $\approx 2K/\theta$ on a $K$-term series arm, by $\approx u/\theta$
($m = 1$) or $u/\theta^2$ ($m = 2$) on an exact arm. **The exact arm runs on $\theta \le \pi$**:
the generated switches are on $\theta^2$, at $5.83$ ($a$), $7.77$ ($b$) and $8.35$ ($d$) in binary64
and $8.98$ ($b$) and $9.65$ ($a$, $d$) in binary32 (`0089`), so it takes $\theta$ from $2.41$
($m = 1$) or $2.79$ ($m = 2$) in binary64 and from $3.00$ in binary32 ([`0066`](./decisions/0066-gamma-shares-its-coefficients-and-a-gaussian-factors-once.md) corrects `0064`, which read them
as $\theta$). Measured within $4.9u$ of the §14 twin on $\theta \in [1, \pi]$, exact arm included.

**One evaluation for a step.** `so3::exp_gamma_apply` returns $(\mathrm{Exp}\,\varphi,\ \Gamma_1 v,\ \Gamma_2 v)$, and `exp_gamma_apply_jacobians` returns $\mathrm{Exp}\,\varphi$ with `gamma_apply_jacobians`' triple for $m = 1$ and $m = 2$. Both evaluate $(k, \cos\tfrac\theta2, a, b, d)$ once, each member on the arm **its own group** takes, by that group's switches. One group over the five would put every member on its prefix below the smallest second switch, which parts from the separate groups in `d/dz` at up to 99,468 binary32 floats. Every output is therefore the separate calls' to the bit, with no new formula, coefficient or switch ([`0119`](./decisions/0119-exp-and-gamma-share-one-evaluation.md)).

## 8. S²

Storage: unit $n \in \mathbb{R}^3$. The chart at $n$ is frozen at construction:

- **Basis.** $\nu = n + \varsigma\,e_z$ with $\varsigma = +1$ unless $n_z < 0$, a comparison and not
  the sign bit, so $\pm0$ (and NaN) give $+1$
  ([`0063`](./decisions/0063-the-sphere-reads-its-sign-by-comparison-and-is-held-unit.md));
  $H = I - 2\,\nu\nu^\top/(\nu^\top\nu)$; $b_1 = H e_x$, $b_2 = \varsigma\,H e_y$. $H e_z = -\varsigma\,n$,
  so $b_1, b_2 \perp n$; $\nu^\top\nu = 2(1 + |n_z|) \ge 2$ never cancels. The factor $\varsigma$ on $b_2$
  orients the frame, $b_1 \times b_2 = n$ on both hemispheres (`maths/charts.md` CH.8(f);
  [`0082`](./decisions/0082-the-sphere-chart-is-oriented-and-shows-its-frames.md)): `S2Chart::rotation_basis` returns $B = [b_1\ b_2]$, and
  `S2Chart::displacement_basis` returns $T = [b_1 \times n,\ b_2 \times n] = [-b_2,\ b_1]$, which is
  $\partial(n \oplus \delta)/\partial\delta$ at $0$, with $T^\top = \partial\,\mathrm{local}/\partial m$ at $m = n$.
- **Retract.** $n \oplus \delta = \mathrm{Exp}(B\delta)\,n = \cos\theta\,n + \tfrac{\sin\theta}{\theta}(\delta_2 b_1 - \delta_1 b_2)$, $B = [b_1\ b_2]$.
- **Local.** $\delta = B^\top\,(\alpha\,\hat m)$ with $\hat m = (n \times m)/\|n \times m\|$,
  $\alpha = \mathrm{atan2}(\|n \times m\|, n \cdot m)$; the ratio $\alpha/\|n \times m\|$ is **half** §4's $r$,
  $\tfrac12 r(s^2, w)$ with $s = \|n\times m\|$, $w = n\cdot m$, from `log_ratio` with the mask on
  $s^2/w^2$ (`maths/charts.md` CH.9(c); `0063`). The form $r(s^2, 1 + w)$ is equal and 3 to 5 times
  less accurate near the antipode.
- **Unit norm.** `S2` is held unit by the quaternion's three entry points and bounds (§3.6, §12):
  vouched, normalized, and one step. The step is the first-order Newton step the quaternion took
  until `0127`, on three components, whose band is measured to hold there (`0063`).
- **The basis is discontinuous at $n_z = 0$**, and by the hairy ball theorem every global basis is
  discontinuous somewhere. The chart is therefore computed once per linearization and reused; it is
  never recomputed inside $\oplus$ ([`0012`](./decisions/0012-a-retraction-is-a-chart.md)).

## 9. Sim(3)

Stated by [`0070`](./decisions/0070-sim3-a-structured-jacobian-and-a-series-on-delta.md) from `docs/maths/sim3.md` (SM.1–SM.13, checked there). Storage $(q, t, \sigma)$
with scale $s = e^\sigma$ (so the inverse negates $\sigma$ exactly). $X = \begin{bmatrix} sR & t \\ 0 & 1\end{bmatrix}$;
$XY = (R_X R_Y,\ s_X R_X t_Y + t_X,\ \sigma_X + \sigma_Y)$, $X^{-1} = (R^\top,\ -s^{-1}R^\top t,\ -\sigma)$, $Xp = sRp + t$.
Tangent $[\varphi; \rho; \sigma]$, hat $\begin{bmatrix} \varphi^\wedge + \sigma I & \rho \\ 0 & 0\end{bmatrix}$; $W = \varphi^\wedge$,
$\Xi = \rho^\wedge$, $z = \theta^2$, $\Delta = \sigma^2 + z$, $M = W + \sigma I$.

- **Exp.** $\mathrm{Exp}\,\tau = (\mathrm{Exp}\,\varphi,\ \mathsf V\rho,\ \sigma)$, $\mathsf V = \sum_k M^k/(k+1)! = v_0I + v_1W + v_2W^2$ (SM.4), and for $\Delta > 0$
  $$v_0 = \frac{\mathrm{expm1}\,\sigma}\sigma,\quad v_2 = \frac{v_0 + \sigma e^\sigma a - e^\sigma\,\mathrm{sinc}\,\theta}\Delta,\quad v_1 = e^\sigma a - \sigma v_2 \ \text{(form a)} = \frac{\sigma e^\sigma\mathrm{sinc}\,\theta - \mathrm{expm1}\,\sigma + e^\sigma za}\Delta \ \text{(form b)}$$
  (SM.5(b)), $a$, $b$, $d$ of §4 and $\mathrm{sinc}\,\theta = 1 - zb$. $\mathsf V\rho$ is applied by two cross products;
  where $b$ is on its exact arm, as $\chi\rho + v_1\,\varphi\times\rho + v_2\,(\varphi\cdot\rho)\,\varphi$ with
  $\chi\Delta = \sigma^2v_0 + e^\sigma z\,\mathrm{sinc}\,\theta - \sigma e^\sigma za$ (SM.5(c)), which does not cancel where
  $v_0 - zv_2$ does, to $\mathrm{sinc}\,\theta$ at $\sigma = 0$ near $\pi$ (§5.1's far arm;
  [`0096`](./decisions/0096-sim3-exp-takes-chi-without-the-cancellation.md)).
- **Log.** $\mathrm{Log}\,X = (\varphi,\ \mathsf V^{-1}t,\ \sigma)$, $\varphi$ by §3.2, $\mathsf V^{-1} = i_0I + i_1W + i_2W^2$ with $\chi = v_0 - zv_2$,
  $\Lambda = \chi^2 + zv_1^2$, $i_0 = 1/v_0$, $i_1 = -v_1/\Lambda$, $i_2 = (v_1^2 - v_2\chi)/(v_0\Lambda)$ (SM.8). No `mp.logm`: the geometric $\mathrm{SO}(3)$ logarithm and a $\mathsf V$ solve are the reference.
- **Ad, ad** (SM.9): $\mathrm{Ad}_X = \begin{bmatrix}R & 0 & 0\\ [t]_\times R & sR & -t\\ 0 & 0 & 1\end{bmatrix}$, $\mathrm{ad}_\tau = \begin{bmatrix}W & 0 & 0\\ \Xi & M & -\rho\\ 0 & 0 & 0\end{bmatrix}$.
- **Jacobians** (SM.10, SM.11): $J_l = \begin{bmatrix}J_l(\varphi) & 0 & 0\\ \mathsf Q & \mathsf V & -\Gamma_2(M)\rho\\ 0 & 0 & 1\end{bmatrix}$, $J_r(\tau) = J_l(-\tau)$, with $y = \mathsf V\rho$,
  $\mathsf Q = [y]_\times J_l(\varphi) + 2(\partial_zv_1\,W\rho + \partial_zv_2\,W^2\rho)\varphi^\top - v_1\Xi + v_2(\Xi W - 2W\Xi)$, $\Gamma_2(M) = w_0I + w_1W + w_2W^2$,
  $w_0 = (\mathrm{expm1}\,\sigma - \sigma)/\sigma^2$, $w_2 = (w_0 + \sigma v_2 - v_1)/\Delta$, $w_1 = v_2 - \sigma w_2$, $\partial_zv_2 = (\sigma e^\sigma a' - e^\sigma\mathrm{sinc}' - v_2)/\Delta$, $\partial_zv_1 = e^\sigma a' - \sigma\partial_zv_2$,
  $a' = -\frac12(b - 2d)$, $\mathrm{sinc}' = -\frac12(a - b)$. The inverses by blocks (SM.10(c)): $J_l^{-1} = \begin{bmatrix}J_l^{-1}(\varphi) & 0 & 0\\ -\mathsf V^{-1}\mathsf QJ_l^{-1}(\varphi) & \mathsf V^{-1} & \mathsf V^{-1}\Gamma_2(M)\rho\\ 0 & 0 & 1\end{bmatrix}$.
- **Structure.** Every Jacobian above, and every §2.3 row built from them, is $\begin{bmatrix}A & 0 & 0\\ B & C & f\\ 0 & 0 & e\end{bmatrix}$, closed under product and inverse: `Sim3Jac`, not a dense $7\times7$ ([`0070`](./decisions/0070-sim3-a-structured-jacobian-and-a-series-on-delta.md)).
- **The coefficients** $v_0, v_1, v_2, w_0, w_1, w_2, \partial_zv_1, \partial_zv_2$ are one group: the limits $1, \frac12, \frac16, \frac12, \frac16, \frac1{24}, -\frac1{24}, -\frac1{120}$ at $\Delta = 0$; below $\Delta < r_\times^2$ the total-degree series of SM.6(b) by the recurrences of SM.3 and SM.11(c) at per-sequence depths ($\xi_k$ to $K$, $\zeta_k$ to $K+1$, $\xi'_k$ to $K+2$, $\zeta'_k$ to $K+3$), one mask on $\Delta$ for every direction, with $v_0 = g_1(\sigma)$ and $w_0 = g_2(\sigma)$, polynomials in $\sigma$ alone, by Horner (smallest term first) and $K$ itself the depth of the arm's top tier: three shorter depths below three generated switches in $\Delta$, each within $\frac1{16}u$ of depth $K$ at every sweep point ([`0099`](./decisions/0099-the-sim3-series-sums-smallest-first.md)); above it the closed forms, $v_1$ by form b for $\Delta \ge \Delta_b$, $w_0$ by its series in $\sigma$ below $\lvert\sigma\rvert < \sigma_w$, $v_0 = 1$ and $w_0 = \frac12$ at $\sigma = 0$; for $\sigma > 0$ the scaled arrangement of SM.7(g) ($e^\sigma \to 1$, $\mathrm{expm1}\,\sigma \to -\mathrm{expm1}(-\sigma)$, $e^\sigma$ applied last; `Log` applies $e^{-\sigma/2}(e^{-\sigma/2}t)$). $K$, $r_\times^2$, $\Delta_b$, $\sigma_w$ and the tiers are generated (`0004`) by a sweep over rays in $(\sigma, \theta)$ whose objective is the blocks' error, each scalar weighted by the power of $\theta$ that multiplies it.

## 10. Geodesics

$X(t) = X_0\,\mathrm{Exp}(t\,d)$ with $d = X_1 \ominus_R X_0$ and $\Delta = X_0^{-1}X_1$:

- **Definition = reference twin.** For SE(3) this is ScLERP; the unit-dual-quaternion power is the
  fast twin (`PHASE4.md` §1). For `Product<SO3, R3>` it is slerp + lerp, i.e. `tf2`'s semantics.
- **SO(3) ships GE.14's blend, and the denominator's spelling is NORMATIVE** ([`0050`](./decisions/0050-the-geodesic-s-denominator-is-the-whole-domination-gap.md)):
  $$\gamma(q_0, q_1, t) = \frac{\sin((1-t)\alpha)\,q_0 + \sin(t\alpha)\,q_1}{\sin\alpha},
  \qquad (w, \mathbf v) = q_0^{*}q_1 \text{ with } w \ge 0,\quad
  \alpha = \mathrm{atan2}(\lVert\mathbf v\rVert, w),$$
  with the denominator **$\sin\alpha$ recomputed from $\alpha$, never $\lVert\mathbf v\rVert$**,
  although for a unit quaternion the two are the same number. GE.14 proves this equal to
  $q_0\mathrm{Exp}(t\,\mathrm{Log}(q_0^{*}q_1))$, so it is not a different function and the
  definition above stands as the reference twin; what is normative is the spelling, because only the
  recomputed form makes both $t = 0$ and $t = 1$ exact — one number divided by itself — and that is
  the whole difference between dominating oracle #1 on all three `so3_geodesic` strata (1.644 /
  1.738 / 1.642 `u`) and losing two of them (1.572 / 2.721 / 2.429). $\lVert\mathbf v\rVert = 0$
  is the two rotations being equal and returns $q_0$; the domain below is unchanged, as the blend
  has none of its own.
- **Below `r`'s second switch the provided body is taken instead** ([`0051`](./decisions/0051-two-arms-on-the-switch-the-sweep-already-chose.md)), because it is
  both cheaper there — its coefficients are on their series arms, polynomials with no transcendental
  — and *more* accurate, 1.572 against 1.644 `u` at `geo:consecutive`. It is written out
  ([`0059`](./decisions/0059-the-short-arm-is-written-out.md)) by two identities exact in
  $\mathbb R$, $\theta^2 = r^2\,(t^2 n^2)$ and
  $q_0\,(c, k\,t r\,\mathbf v) = c\,q_0 + k\,t r\,(q_0 \otimes (0, \mathbf v))$, so the
  product waits for neither series; it reads 0.993 `u` there. The boundary is
  `s = \tan^2\alpha <` `short_below`, `r`'s own generated number and not a new one, and **exactly**
  $t = 1$ takes the blend on both sides of it, since only the blend is exact there. Not $t \ge 1$:
  extrapolation below the switch belongs to the provided body, whose error does not grow with $t$
  where the blend's weights do — it forms $\approx -(t-1)q_0 + t q_1$, and the cancellation reads
  about $1.2\times10^6\,u$ at $t = 10^6$, $\theta(d) = 10^{-9}$. The two spellings are the same
  function (GE.14), so this is one routine with two arms and not two routines. At
  $\lVert v\rVert = 0$ the blend's own limit $(1-t)q_0 + t q_1$ is taken, which is exact at both
  endpoints even where $n^2$ underflows on a pair that still differs.
- **SE(3) ships the screw power under SO(3)'s rotation, in two arms and the world frame**
  ([`0054`](./decisions/0054-the-screw-twin-takes-two-arms-in-the-world-frame.md)).
  The rotation is SO(3)'s routine above, to the bit, with its two arms. Each translation column
  is $x_0 + \text{step}$ on $\delta = x_1 - x_0$ and $v_{\mathrm w} = \mathrm{vec}(q_1q_0^*)$ (Log's
  flip applied), which is the power conjugated by $R_0$ (GE.15(a)), so no column is rotated:
  - **below `r`'s second switch** (`t = 1` included), the definition
    $t\,J_l(t\varphi)\,J_l^{-1}(\varphi)\,\delta$ with $\varphi = r\,v_{\mathrm w}$, by two cross
    products each way as `log` and `exp` write them, $c$, $a$, $b$ on their series arms;
  - **above it**, GE.12's dual part,
    $$q_{\mathrm d} = \tfrac12(0, \delta)\otimes(w, v_{\mathrm w}),\quad
    \varkappa = q_{\mathrm d,w}/\lVert v\rVert^2,\quad
    \bar m = q_{\mathrm d,v} + \varkappa w\,v_{\mathrm w},$$
    $$q_{\mathrm d}^t = \big(t\varpi_t q_{\mathrm d,w},\ \varpi_t\bar m - t\varkappa\cos(t\alpha)\,v_{\mathrm w}\big),\quad
    \text{step} = 2\,\mathrm{vec}\big(q_{\mathrm d}^t\otimes(\cos t\alpha, \varpi_t v_{\mathrm w})^*\big),$$
    both products Hamilton's, $\varpi_t = \sin(t\alpha)/\lVert v\rVert$ — **not** the blend's
    $\sin(t\alpha)/\sin\alpha$, which errs more on every regime measured — and $\cos t\alpha$ from
    the same `sin_cos`.

  The split is the cancellation's: $\varkappa$ multiplies an $O(\alpha^2)$ difference (GE.15(b)),
  so GE.12 loses $\approx10^2\alpha^{-1}u$ in a derivative and is $0/0$ at $\lVert v\rVert = 0$;
  the switch bounds the first and keeps the arm from the second. Other $N$ keep the definition
  until a stratum verifies the twin there (`0006`).
- **Invariance.** The SE(3) geodesic is left- and right-invariant:
  $X_0 H\,\mathrm{Exp}(t\,\mathrm{Ad}_{H^{-1}} d) = X_0\,\mathrm{Exp}(t\,d)\,H$. For
  `Product<SO3, R3>` **the answer depends on which law $a\cdot H$ uses**: under the product's own
  componentwise law it is left- *and* right-invariant, exactly; read as an SE(3) pose
  ($a\cdot H = (R_aR_H, R_a\mathbf t_H + \mathbf t_a)$) it is left-invariant only, and its
  right-invariance test is **supposed to fail** (`tf_tree` D5), by
  $\lvert\mu_s(\theta)\rvert\,\lVert\mathbf t_{H\perp}\rVert$ with
  $\lvert\mu_s\rvert = \tfrac12 s(1-s)\theta^2 + O(\theta^4)$ and
  $\mathbf t_{H\perp}\perp$ the axis (`docs/maths/geodesics.md` GE.5,
  [`0045`](./decisions/0045-two-phase-4-checks-cannot-be-taken-as-written.md)).
- **Jacobians.** $\partial X(t)/\partial t = d$ (right, body frame) on either side, and per side,
  with $d = X_1\ominus_R X_0$ and $d_L = X_1\ominus_L X_0 = \mathrm{Ad}_{X_0}d$:

  | | right | left |
  |---|---|---|
  | $\partial X(t)/\partial X_1$ | $t\,J_r(td)\,J_r^{-1}(d)$ | $t\,J_l(t\,d_L)\,J_l^{-1}(d_L)$ |
  | $\partial X(t)/\partial X_0$ | $(1-t)\,J_l\big((1-t)d\big)\,J_l^{-1}(d)$ | $(1-t)\,J_r\big((1-t)d_L\big)\,J_r^{-1}(d_L)$ |

  Each $\partial X(t)/\partial X_0$ is $\partial X(t)/\partial X_1$ of the swapped pair
  $(X_1, X_0)$ at $1-t$: swapping negates $d$, and $J_l(-x) = J_r(x)$ exchanges the pair.
  **This is the form that ships**
  ([`0043`](./decisions/0043-the-geodesic-jacobian-ships-the-cancellation-free-form.md)). The
  equal right form $\partial X(t)/\partial X_0 = \mathrm{Ad}_{\mathrm{Exp}(-td)} - t\,J_r(td)\,J_r^{-1}(d)\,\mathrm{Ad}_{\Delta^{-1}}$
  is the definition it is derived from and is **not** evaluated: it is a difference of two $O(1)$
  matrices vanishing like $1-t$, with relative error $O(u/(1-t))$ — measured $19\,u$ at
  $1-t = 10^{-1}$ and $1.3\times10^{12}\,u$ at $10^{-12}$, against $\le 0.72\,u$ for the form
  above — and it is not exactly $0$ at $t = 1$, which the boundary values require. The left
  $\partial X(t)/\partial X_0 = I - \partial X(t)/\partial X_1$ cancels the same way and is not
  evaluated either (`docs/maths/geodesics.md` GE.7).
- **Velocity.** Body velocity $d/\Delta t$, constant along the geodesic.
- **Domain.** $\theta(d) < \pi$ for a unique geodesic; at $\pi$ the problem is ill-posed and the
  result is §3.2's function of the quaternion sign.

## 11. Error metrics and conditioning

- **Forward error** $\|\hat y - y\| / \max(\|y\|, \|y\|_{\text{floor}})$ in units of $u$, norm-wise
  (vectors: 2-norm; matrices: Frobenius; quaternions: after aligning the sign of $\hat y$ with $y$).
  $\|y\|_{\text{floor}}$ is the function's scale (1 for rotations and Jacobians, $\|\rho\|$-scale for
  translations) so an exact zero is not divided by.
- **Backward error** for `Log`: $\|\mathrm{Exp}(\widehat{\mathrm{Log}}\,X) \ominus_R X\|$ in $u$. Primary
  for the near-π strata.
- **Quaternion inputs make `Log`'s forward error well-defined** everywhere except $w = +0$ exactly,
  where the metric is sign-invariant: $\min(\|\hat\varphi - \varphi\|, \|\hat\varphi + \varphi\|)$.
- **Eigenvectors** (`eig3`): column by column, sign-aligned, weighted by the reference gap,
  $\max_i \min(\|\hat v_i - v_i\|, \|\hat v_i + v_i\|)\,\mathrm{gap}_i / (\|\lambda\|_2\,u)$ with
  $\mathrm{gap}_i = \min_{j \ne i}\lvert\lambda_i - \lambda_j\rvert$: the Davis–Kahan scale
  $u\|A\|/\mathrm{gap}$, so a column at its conditioning reads $O(1)$ and a repeated eigenvalue's
  column, which is not unique, weighs 0 ([`0056`](./decisions/0056-the-routines-d7-does-not-reach.md)).
  The same at $n$ (`eig_sym_n*`).
- **Relative reading** (`eig_sym_n*`, [`0111`](./decisions/0111-eig-sym-is-eig3-s-jacobi-at-general-n.md)):
  where the reference's $\kappa = \kappa_2(D^{-1}AD^{-1})$, $D = \mathrm{diag}(\sqrt{a_{ii}})$, is
  positive (the stored $A$ positive definite, decided exactly) and $\kappa u \le 2^{-10}$, the
  larger of the above and
  $\max_k \max\bigl(\lvert\hat\lambda_k - \lambda_k\rvert/(\kappa\lambda_k u),\ \min(\lVert\hat v_k - v_k\rVert, \lVert\hat v_k + v_k\rVert)\min(\mathrm{relgap}_k, 1)/(\kappa u)\bigr)$,
  $\mathrm{relgap}_k = \min_{j \ne k}\lvert\lambda_k - \lambda_j\rvert/\sqrt{\lambda_k\lambda_j}$:
  Demmel and Veselić's scale, which a graded matrix's small eigenvalues need and the absolute
  reading cannot see. A relative gap above 1 would claim an angle below the $u$ a unit vector's
  components are rounded to, so it is capped there.
- **Singular value decompositions** (`svd3`): the largest of $\sigma$'s forward error in
  $u\lVert\sigma\rVert_2$; each singular pair with one sign for both vectors,
  $\max_i\min_{s=\pm1}\max(\lVert\hat u_i - s\,u_i\rVert, \lVert\hat v_i - s\,v_i\rVert)\,\mathrm{gap}_i/(\lVert\sigma\rVert_2\,u)$,
  $\mathrm{gap}_i = \min_{j\ne i}\min(\lvert\lvert\sigma_i\rvert - \lvert\sigma_j\rvert\rvert, \lvert\sigma_i\rvert + \lvert\sigma_j\rvert)$
  from the reference (Wedin's scale; a repeated singular value's pair weighs 0); the backward error
  $\lVert A - \hat U\hat\Sigma\hat V^\top\rVert_F/(\lVert A\rVert_F\,u)$, which sees what the
  weights hide at a tie; and $\lVert X^\top X - I\rVert_F/u$ for each of $\hat U$, $\hat V$. An
  ordering $\hat\sigma_1 \ge \hat\sigma_2 \ge \lvert\hat\sigma_3\rvert$ violated, or a determinant
  below zero, scores $1/u$
  ([`0101`](./decisions/0101-svd3-is-one-sided-jacobi-on-eig3-s-rotation.md)). The sign of
  $\hat\sigma_3$ has no test of its own: dropped, it reads $2\lvert\sigma_3\rvert/\lVert A\rVert$ in
  the forward and the backward error, and where $\lvert\sigma_3\rvert$ is at rounding a backward
  stable answer may carry either sign.
- **Nearest rotations** (`nearest_rotation`): the largest of the forward error weighted by the
  projection's conditioning, $\lVert\hat R - R\rVert_F\,(\sigma_2 + d\sigma_3)/(2\lVert M\rVert_F\,u)$
  ($\lVert\dot R\rVert \le 2\lVert\dot M\rVert/(\sigma_2 + d\sigma_3)$, `maths/svd3.md` PO.3; weight 0
  where the reference is not unique; the weight is exact, then rounded once),
  $\lVert\hat R^\top\hat R - I\rVert_F/u$, and $1/u$ where
  $\det\hat R \le 0$ ([`0102`](./decisions/0102-the-nearest-rotation-takes-newton-where-it-is-well-posed.md)).
- **Chordal means** (`so3_chordal_mean`): the nearest-rotation metric above on $\hat R = R_h(\hat q)$
  against the reference's $\bar R$, with $M = \sum_iw_iR(q_i)$ the exact sum of the stored samples:
  the weight $(\sigma_2 + d\sigma_3)/(2\lVert M\rVert_F) = (\lambda_1 + \lambda_2)/(2\lVert\lambda\rVert_2)$
  from the reference's $\lambda$ ($\lVert M\rVert_F = W\lVert\lambda\rVert_2$), 0 where the mean is not
  unique, exact and rounded once; $R_h(q) = \lVert q\rVert^2R(q/\lVert q\rVert)$, so the orthogonality
  reads a quaternion's drift $\eta = \lVert\hat q\rVert^2 - 1$ as $2\sqrt3\lvert\eta\rvert/u$. And
  $\lambda$'s forward error on a floor of 1 ($\lambda_k \in [-1, 1]$), where a subject returns one
  ([`0122`](./decisions/0122-the-chordal-mean-returns-the-polar-eigenvalues.md)).
- **Frames from an axis and a hint** (`so3_from_x_z`): the largest of the quaternion's direction
  metric (`so3_from_matrix`'s, sign-free) times the reference $\sin\psi$, the map's conditioning
  (weight 0 where the reference has no frame); the angle between $R(\hat q)e_x$ and $x$, **unweighted**:
  $x$ is the exact axis, conditioned at 1 at every $\psi$, and a frame that is not orthonormal before
  `SO3::from_matrix` tilts every axis of $R(\hat q)$ by its error, which the weighted angle hides
  (the single projection reads $2.08\mathsf u$ on it at $\psi = 10^{-8}$, the clean frame's figure,
  and $2.1\times10^8\mathsf u$ on the axis); the orthonormality of $R(\hat q)$ read on the quaternion,
  $\lvert\lVert\hat q\rVert^2 - 1\rvert/\mathsf u$, since forming the matrix adds its own rounding
  (about $20\mathsf u$); $\lvert\widehat{\sin\psi} - \sin\psi\rvert/\mathsf u$; and $1/\mathsf u$ where
  `valid` is set on an exactly degenerate input or clear where the reference $\sin\psi > 4\mathsf u$.
  The sine and the mask are scored where a subject returns them. A record with a non-finite input
  expects a non-finite answer: every returned `q` and `sin` entry non-finite and `valid` clear, or
  $1/\mathsf u$. For the Jacobians (`so3_from_x_z_jac`), each block's forward error in its own units,
  weighted by $\sin^2\psi$: $\lVert\hat J - J\rVert_F\lVert v\rVert\sin^2\psi/\mathsf u$, $v$ the input
  it differentiates by. That is the relative error $\lVert\Delta J\rVert/\lVert J\rVert$ ($\lVert J\rVert =
  1/(\lVert v\rVert\sin\psi)$) over the problem's relative condition number $1/\sin\psi$; the
  relative error alone reads the conditioning, $6.1\times10^3\mathsf u$ at $\psi = 10^{-4}$ on the
  shipped blocks, where the weighted reading is $0.61$. Blocks of a record with no frame are zero,
  scored absolutely; a non-finite input expects non-finite blocks
  ([`0123`](./decisions/0123-a-rotation-from-an-axis-and-a-hint-reports-its-sine.md)).
- **Triangular factorizations** (`rq3`): the largest of the rowwise backward error
  $\max_i\lVert m_i - (\hat U\hat R)_i\rVert/(\lVert m_i\rVert u)$ (a zero row reads 0 if reproduced exactly, else
  $1/u$); $\lVert\hat R^\top\hat R - I\rVert_F/u$; the forward errors $\lVert\hat R - R\rVert_F/(\kappa_Ru)$ and
  $\lVert\hat U - U\rVert_F/(\kappa_U\lVert M\rVert_Fu)$, $\kappa_R = \lVert\dot M\mapsto\dot R\rVert_2\lVert M\rVert_F$ and
  $\kappa_U = \lVert\dot M\mapsto\dot U\rVert_2$ the norms of `maths/rq3.md` RQ.6's map at the reference, each
  weighing 0 where the reference is not unique; and $1/u$ where $\det\hat R \le 0$, an entry below
  $\hat U$'s diagonal is nonzero, $\hat u_{22} < 0$ or $\hat u_{33} < 0$, or `valid` differs from
  $\hat U$'s diagonal test ([`0117`](./decisions/0117-rq-and-lq-are-gram-schmidt-twice-on-scaled-rows.md)). A wrong sign of $u_{11}$ reads in the forward error.
- **Roots** (`solve_cubic`): the Hausdorff distance between the valid slots $\hat R$ and the three
  reference roots $Z$, complex ones included, over $\|Z\|_2\,u$: each real root to its nearest
  valid slot, each valid slot to its nearest root, $\lvert\hat r - z\rvert$ in $\mathbb C$, over
  $\max(\|Z\|_2, \text{smallest normal})\,u$. Each distance is capped at $\|Z\|_2$, a total loss,
  and with no valid slot each real root is at the cap: the worst answer scores $1/u$ (`0056`).
- **Masks** (`chol`): a reported mask that differs from the reference scores $1/u$; where the
  reference reports failure, the values beside the mask are not scored (`0056`).
- **Mahalanobis distances** (`gaussian_mahalanobis_*`): `chol`'s mask rule, and $d^2$ relative
  where it is set. The reading is the componentwise condition number
  $\kappa = \sum_i\lvert\partial d^2/\partial x_i\cdot x_i\rvert/d^2$ over every input: a residual of
  two absolute poses against a $\sigma$ of $10^{-3}$ is conditioned to $\sim10^3$, and every
  stratum's maximum is measured at most $0.44\,\kappa$ ([`0065`](./decisions/0065-a-gaussian-names-its-side-and-is-stored-symmetric.md)).
- **Directions** (`s2_retract`, any unit-vector output): $\max(\mathrm{atan2}(\|\hat a \times a\|,
  \hat a\cdot a)/u,\ \lvert\|\hat a\|^2 - 1\rvert/(2u))$, the angle to the reference and the drift off the
  sphere, which the angle cannot see; `atan2` keeps the small angle that `acos` of the dot product
  resolves only to $\sim\sqrt{2u}$ ([`0063`](./decisions/0063-the-sphere-reads-its-sign-by-comparison-and-is-held-unit.md)).
  The angle's numerator is formed as $\|\hat a \wedge a\|^2 = \|\hat a\|^2\|a\|^2 - (\hat a\cdot a)^2$,
  which is $\|\hat a \times a\|^2$ in $\mathbb R^3$ and holds in any dimension.
- **Quaternions from a matrix** (`so3_from_matrix`): the direction metric in $\mathbb R^4$ with
  $\lvert\hat q\cdot q\rvert$ for $\hat q\cdot q$, since $q$ and $-q$ are one rotation, against
  the quaternion of the input's polar factor. That map is $\tfrac1{2\sqrt2}$-Lipschitz at every
  $\theta$, $\pi$ included (`maths/error-analysis.md` EA.9(a)), so the score is forward error, not
  backward; a rotation error $\Delta$ reads $\Delta/(2u)$. On a rounded input every routine also
  pays the gap between its extraction and the polar factor, $O(d_M)$ (EA.9(d)); the
  `matrix:exact` stratum, exact rotations, has none
  ([`0085`](./decisions/0085-from-matrix-is-measured-on-exact-rotations.md)).
- **Expected non-finite** (`mat2_inverse_adj`'s `cond:singular`, the only stratum that declares
  it): the reference is singular, so a non-finite inverse is the answer and a finite one scores
  $1/u$; `det` is scored absolutely, $\lvert\widehat{\det}\rvert/(\|M\|_F^2\,u)$
  ([`0061`](./decisions/0061-mat2-keeps-its-adjugate.md)).
- **Per stratum:** max and p99; never a mean. Non-finite outputs are counted separately and any
  non-zero count fails, except where a stratum declares them expected (above).
- **Bars** ([`0006`](./decisions/0006-the-instrument-comes-first.md)): domination over the best
  oracle's max; no-regress against the committed baseline, **exact** (D16).

## 12. Domains and singularities

| Routine | Domain | Outside (release) |
|---|---|---|
| `SO3::log` | all unit $q$; at $w = +0$ a function of $q$'s sign (§3.2) | — |
| `jr_inv`, `jl_inv` (SO(3), SE_N(3)) | $\theta < 2\pi$ | unspecified finite value |
| `from_wxyz_unchecked` | $\lvert\|q\|^2 - 1\rvert \le 2^{-40}$ (`f64`), $2^{-16}$ (`f32`) | garbage in, garbage out |
| `SO3::from_quat_unchecked` (carried, §3.6) | $\lvert\eta\rvert \le 2^{-26.29}$ (`f64`), $2^{-11.79}$ (`f32`), $\eta = \|q\|^2 - 1$; nothing asserted, NaN propagates. To first order in $\eta$: `log` returns the `Log` of $q/\|q\|$; `act` returns $Rv + \eta(Rv - v)$; `to_matrix` returns $(1 + \eta)R - \eta I$, `act`'s term ([`0092`](./decisions/0092-r-of-q-takes-the-unit-diagonal.md)); `Mul` gives $\eta_{ab} = \eta_a + \eta_b + \eta_a\eta_b$; `inverse` keeps $\eta$, so `inv_act` returns $R^\top v + \eta(R^\top v - v)$; `geodesic` keeps both endpoints bit-exact and is scale-invariant below `r`'s second switch, while the blend tilts by $\sin((1-t)\alpha)\sin(t\alpha)/\sin\alpha \cdot \lvert\eta_1 - \eta_0\rvert$; SE_N(3)'s columns carry `act`'s term ([`0058`](./decisions/0058-a-drifted-quaternion-is-carried-not-vouched-for.md)) | garbage in, garbage out |
| `from_wxyz_normalized` | $\|q\|^2$ normal (components within $\approx 10^{\pm154}$ `f64`, $10^{\pm19}$ `f32`); `debug_assert!` on the result (§3.6, [`0027`](./decisions/0027-a-normalizing-constructor-normalizes.md)) | NaN at $q = 0$; zero above the overflow |
| `renormalize` | none; a normalization only for $\lvert\|q\|^2 - 1\rvert \le 2^{-17.44}$ (`f64`), $2^{-7.77}$ (`f32`), correctly rounded inside the drift band but for near-ties (§3.6, [`0127`](./decisions/0127-renormalize-forms-eta-exactly-and-steps-to-second-order.md)) | defined everywhere; $q$ never zeroed or reversed (multiplier $\ge \tfrac56$); repeated steps converge from $\|q\|^2 \in (0, \tfrac73)$ and grow $q$ beyond; a NaN or infinite component gives NaN in every component; beyond the overflow of $\|q\|^2$ nothing is finite |
| `solve_cubic` | every input; the mask is the report: a non-finite coefficient, $a = 0$, or $1/a$, $b/a$, $c/a$ or $d/a$ overflowing gives no valid slot (§16) | — |
| `eig3` | every input, lower triangle read; every finite matrix (§17's exact power-of-two scaling); a subnormal largest entry keeps only its own digits | a non-finite entry: `NaN` eigenvalues, never a plausible number, and the identity frame; an eigenvalue beyond the largest finite number is infinite ([`0081`](./decisions/0081-eig3-is-four-jacobi-sweeps.md)) |
| `eig_sym` | every input, lower triangle read, $4 \le N \le 64$ at compile time; every finite matrix (§20's exact power-of-two scaling) | as `eig3` ([`0111`](./decisions/0111-eig-sym-is-eig3-s-jacobi-at-general-n.md)) |
| `svd3` | every input; every finite matrix (§18's exact power-of-two scaling) | a non-finite entry: `NaN` singular values and $U = V = I$; a singular value beyond the largest finite number is infinite ([`0101`](./decisions/0101-svd3-is-one-sided-jacobi-on-eig3-s-rotation.md)) |
| `nearest_rotation` | every input | a non-finite entry: a matrix of `NaN`; the zero matrix: $I$ ([`0102`](./decisions/0102-the-nearest-rotation-takes-newton-where-it-is-well-posed.md)) |
| `rq3`, `lq3` | every input; the mask is the report; every finite matrix (§22's exact row scaling) | a non-finite entry: $(I, I)$ and a clear mask; an entry of the triangle beyond the largest finite number is infinite; the zero matrix: $(0, I)$ ([`0117`](./decisions/0117-rq-and-lq-are-gram-schmidt-twice-on-scaled-rows.md)) |
| `so3::chordal_mean` | every $w_i$ finite and non-negative, `debug_assert!`ed per sample; no weight, or only zero weights, gives the identity and $\lambda = 0$ ([`0122`](./decisions/0122-the-chordal-mean-returns-the-polar-eigenvalues.md)) | a non-finite sample: a `NaN` rotation and `NaN` $\lambda$ |
| `SO3::from_x_axis_z_hint`, `from_x_axis_z_hint_jacobians` | every input; the mask and $\sin\psi$ are the report, the caller owns the bound on $\sin\psi$; every finite pair (§23's scaling by the largest entry); nothing asserted | a non-finite input: a `NaN` rotation, sine and Jacobians and a clear mask; $x = 0$: the identity; $c = 0$ with $x \ne 0$ ($z$ parallel to $x$ or zero, SO.16): $\hat x$ and `S2Chart`'s basis at it; $\sin\psi = 0$ and zero Jacobians on both ([`0123`](./decisions/0123-a-rotation-from-an-axis-and-a-hint-reports-its-sine.md)) |
| `so3::gamma1`, `gamma2`, `gamma_apply_jacobians` | every finite $\varphi$ with $\theta^2$ finite: $\Gamma_m$ is entire (GG.2), no singular $\theta$; the overflow of $\theta^2$ is `Exp`'s (CO.15(c)) ([`0064`](./decisions/0064-the-integrated-exponentials-reuse-the-swept-switches.md)) | — |
| `S2::from_vec_unchecked` | $\lvert\|v\|^2 - 1\rvert \le 2^{-40}$ (`f64`), $2^{-16}$ (`f32`); `debug_assert!`, NaN fails (`0063`) | garbage in, garbage out |
| `S2::from_vec_normalized` | $\|v\|^2$ normal (`0027`) | NaN at $v = 0$; zero above the overflow |
| `S2::renormalize` | none; the first-order step (SO.14(a)), a normalization only for $\lvert\|n\|^2 - 1\rvert \le 2^{-26.29}$ (`f64`), $2^{-11.79}$ (`f32`), within $5u$ of the sphere (measured, `0063`) | defined everywhere; $0$ at $\|n\|^2 = 3$, $n$ reversed beyond |
| `S2Chart::local` | $m \ne -n$; where $n \cdot m \le 0$, $\lVert n \times m\rVert^2$ normal ($m$ farther than about $1.5\times10^{-154}$ (`f64`), $1.1\times10^{-19}$ (`f32`) from $-n$) ([`0067`](./decisions/0067-the-sphere-takes-plane-coordinates-and-both-precisions.md)) | unspecified finite value; $0$ at $m = -n$ |
| `sinc`, `sinc_value` | every $z \ge 0$; for $\theta \le \pi$, value and derivative within $5u$ times their condition number (the range `coeff_alpha` scores; beyond it nothing is promised, `0062`) | NaN for NaN; a negative $z$ fails `coeffs`' `debug_assert!` |
| `Mat2::inverse_adj` | entries of magnitude $m$, $10^{-154} < m < 10^{154}$ (`f64`), $10^{-19} < m < 10^{19}$ (`f32`); the caller decides what `det` means (`0061`) | non-finite at $\det = 0$; outside the range, $\det$ overflows or underflows |
| `geodesic` | $\theta(d) < \pi$ | §10 |
| `Sim3::{exp, adjoint, ad, jr, jl, act, act_jacobians}` | $\lvert\sigma\rvert < \ln\mathrm{MAX}$ ($709.78$ `f64`, $88.72$ `f32`), by the scaled arrangement of §9 ([`0070`](./decisions/0070-sim3-a-structured-jacobian-and-a-series-on-delta.md)) | $e^{\pm\sigma}$ overflows beyond; the unscaled closed forms would fail silently from $\sigma \approx 703$ ($84$) |
| `Sim3::log` | $\theta(X) \le \pi$, $\lvert\sigma\rvert < \ln\mathrm{MAX}$; a function of $q$'s sign at $\theta = \pi$ (§3.2) | unscaled, $i_2$ would vanish silently from $\sigma \approx 242$ ($33$) |
| `Sim3::{jr_inv, jl_inv}` | $\theta < 2\pi$, $\lvert\sigma\rvert < \ln\mathrm{MAX}$ | singular at $\theta \in 2\pi\mathbb Z_{>0}$ |
| `Dual::sqrt` derivative | $v > 0$ | $\pm\infty$ ($d \ne 0$), NaN ($d = 0$); value unaffected (0020) |
| `Real::cbrt` | every $x$ (odd; signed zeros and infinities are their own cube roots) | — |
| `Dual::cbrt` derivative | $v \ne 0$ | $\pm\infty$ ($d \ne 0$), NaN ($d = 0$); value unaffected |
| `Dual::atan2` derivative | $x_v^2 + y_v^2$ normal (larger argument in $\approx 10^{\pm154}$ `f64`, $10^{\pm19}$ `f32`) | $\pm\infty$, NaN at the origin, or $0$; value unaffected |
| `Dual::acos` derivative | $\lvert v\rvert < 1$ | $\mp\infty$ ($d \ne 0$), NaN ($d = 0$) at $v = \pm1$; outside $[-1, 1]$ the value is NaN |
| `Real::exp`, `Real::exp_m1` | every $x$; finite below $\ln\mathrm{MAX}$ ($709.78$ `f64`, $88.72$ `f32`); `exp` subnormal below $-708.40$ ($-87.34$) and $+0$ below $-745.13$ ($-103.97$); `exp_m1` is $-1$ exactly below $-37.4$ ($-17.3$) ([`0068`](./decisions/0068-real-owes-exp-and-exp-m1.md)) | $+\infty$ above $\ln\mathrm{MAX}$; the `Dual` derivative is $e^v$ for both, the same overflow |
| `Real::round_from_f64` | every `f64`; at `f32`, $\pm\infty$ from $(2 - 2^{-24})2^{127}$, the binary32 subnormals below $2^{-126}$ and $\pm0$ from $2^{-150}$ down, ties to even throughout ([`0087`](./decisions/0087-real-rounds-a-runtime-f64.md)) | NaN for NaN; the `Dual` derivative is $0$ |
| `Dual` quotient derivative | $q = a_v/b_v$ finite | NaN (value $\pm\infty$) |
| `chol` | positive definite | `(L, mask = false)`; `L` finite for every input, nothing asserted (§15.3) |
| `solve_lower`, `solve_upper`, `chol_solve` | every diagonal entry nonzero and not NaN (`debug_assert!`) | $\pm\infty$ or NaN (§15.3) |
| Strided `get`, `set`, `block` | in bounds | **panic** (the one documented class, D11) |

## 13. References

- T. D. Barfoot, *State Estimation for Robotics*, 2017; T. D. Barfoot, P. T. Furgale,
  "Associating Uncertainty With Three-Dimensional Poses for Use in Estimation Problems", T-RO 2014.
- J. Solà, J. Deray, D. Atchuthan, "A micro Lie theory for state estimation in robotics", 2018.
- H. Sommer et al., "Why and How to Avoid the Flipped Quaternion Multiplication", 2018.
- A. Barrau, S. Bonnabel, "A Mathematical Framework for IMU Error Propagation with Applications to
  Preintegration", ICRA 2020; M. Brossard, A. Barrau, P. Chauchat, S. Bonnabel, "Associating
  Uncertainty to Extended Poses for on Lie Group IMU Preintegration With Rotating Earth", T-RO 2022.
- E. Eade, "Lie Groups for Computer Vision", 2014; H. Strasdat, *Local Accuracy and Global
  Consistency for Efficient Visual SLAM*, PhD thesis, 2012.
- S. W. Shepperd, "Quaternion from rotation matrix", J. Guidance and Control, 1978.
- A. McAdams et al., "Computing the Singular Value Decomposition of 3×3 matrices with minimal
  branching and elementary floating point operations", 2011; J. Kopp, "Efficient numerical
  diagonalization of hermitian 3×3 matrices", 2008.
- G. H. Golub, C. F. Van Loan, *Matrix Computations*, 4th ed., 2013, §8.5 (the symmetric Jacobi
  method, `sym.schur2`); J. Demmel, K. Veselić, "Jacobi's method is more accurate than QR", SIAM J.
  Matrix Anal. Appl. 1992 (§17).
- H. Sommer, J. Forbes, R. Siegwart, P. Furgale, "Continuous-Time Estimation of attitude using
  B-splines on Lie groups", 2016; C. Sommer, V. Usenko, D. Schubert, N. Demmel, D. Cremers,
  "Efficient Derivative Computation for Cumulative B-Splines on Lie Groups", CVPR 2020 (Phase 7).

## 14. Reference twins

Primitives (`Exp`, `Log`, coefficients, `act`) are checked against the corpus. Composites keep a
twin in `helicoid::reference` and a proptest `<name>_matches_reference`; `cargo xtask lint` checks
this table against the code. One exception: `helicoid-linalg` has no `reference` module, so a
composite there whose twin is a composition of its public functions has no `reference` item; the
row spells the composition and the proptest writes it inline
([`0019`](./decisions/0019-a-cholesky-solve-without-the-transpose.md)).

| Fast | Reference twin | Phase |
|---|---|---|
| `SEn3::jr_inv` (dual-matrix inverse) | dense Gauss–Jordan inverse of `jr` | 3 |
| `LieGroup::jl` (`jr(-τ)`) | $\mathrm{Ad}_{\mathrm{Exp}(\tau)}\,J_r(\tau)$, dense | 3 |
| `*_jacobians` (§2.3 closed forms) | chains of primitive Jacobians, dense | 3 |
| `LieGroup::between_jacobians` (§2.3's $X^{-1}Y$ row) | the dense chain `compose_jacobians(a⁻¹, b)` with `inverse_jacobian(a)` on the first block, each entry summed left to right, both sides (`between_jacobians_match_reference`), and `Dual` through `rplus`/`lplus` of both arguments of the composition (`between_jacobians_match_dual`), on SO(3), SE(3), SE₂(3), Sim(3), ℝ³ and SE(3)×SO(3) ([`0124`](./decisions/0124-a-joint-law-s-operations-form-their-own-jacobians.md), [`0129`](./decisions/0129-between-uniform-actions-and-fused-spline-jacobians.md)) | 5 |
| `LieGroup::between`, `LieGroup::mul_inv` | `Product` delegates to its factors **to the bit** (`product_and_default_between_delegate_to_the_bit`); `SO3::between` is the composition `a.inverse() * b`; `SEn3` and `Sim3` override with the single-rotation rows below ([`0124`](./decisions/0124-a-joint-law-s-operations-form-their-own-jacobians.md), [`0129`](./decisions/0129-between-uniform-actions-and-fused-spline-jacobians.md)) | 5 |
| `SO3::act_many` | per-point `R * v` | 3 |
| `SO3::inv_act`, `SE3::inv_act` ($R^\top(p - t)$, subtracting before the rotation) and their `inv_act_jacobians` | the composition `X.inverse() * p` and the dense `act_jacobians(X⁻¹, p) · inverse_jacobian(X)`; SO(3)'s value is the composition to the bit, SE(3)'s is not (`so3_inv_act_matches_reference`, `se3_inv_act_matches_reference`, [`0103`](./decisions/0103-the-inverse-action-has-its-own-jacobians.md)) | 5 |
| `SEn3Jac::mul`, `inverse` | dense product / Gauss–Jordan | 3 |
| `SEn3Jac::add`, `scale` | dense entrywise sum / $x\,k$: `reference::sen3jac_{add, scale}`, bit for bit on every stored entry, a structural zero compared as a zero (`sen3jac_add_matches_reference`, `sen3jac_scale_matches_reference`, [`0112`](./decisions/0112-a-jacobian-sums-by-name.md)) | 7 |
| `SEn3` `mul_inv` ($a\,b^{-1}$, one rotation per column) | the composition `a * b.inverse()`, which it is **not** bit-identical to (`sen3_mul_inv_matches_reference_n1`); it is `lminus`'s body ([`0048`](./decisions/0048-the-relative-transform-pair-earns-the-surface-dot-and-norm-do-not.md), [`0129`](./decisions/0129-between-uniform-actions-and-fused-spline-jacobians.md)) | 4 |
| `SEn3` `between` ($a^{-1}b$, subtracting before the rotation) | the composition `a.inverse() * b` (`sen3_between_matches_reference_n1`); it is `rminus`'s body ([`0048`](./decisions/0048-the-relative-transform-pair-earns-the-surface-dot-and-norm-do-not.md), [`0129`](./decisions/0129-between-uniform-actions-and-fused-spline-jacobians.md)) | 4 |
| `SEn3Jac::apply`, `apply_transpose` | dense $J x$ and $J^\top x$ | 3 |
| `SEn3Jac::sandwich` | dense $J\,\Sigma\,J^\top$; also the twin the `Gaussian` row below asks for | 3 |
| `ProductJac::sandwich` | dense $J\,\Sigma\,J^\top$ of the block-diagonal $J$ | 3 |
| `SO3::geodesic` (GE.14's blend, §10) | $q_0\,\mathrm{Exp}(t\,\mathrm{Log}(q_0^{*}q_1))$ — `reference::geodesic`, which is also `LieGroup::geodesic`'s **provided** body, so the `twin` leg of `laws::geodesic` is this row's proptest and reads 7.213 `u` at binary64 and 7.089 at binary32, where it read `gerr`'s 1.118 floor while the two were one expression ([`0050`](./decisions/0050-the-geodesic-s-denominator-is-the-whole-domination-gap.md)) | 4 |
| `SE3::geodesic` (screw power, §10) | $X_0\,\mathrm{Exp}(t\,\mathrm{Log}(X_0^{-1}X_1))$ — `reference::geodesic`; `se3_geodesic_matches_reference` ($10^5$ pairs per precision, three regimes, extrapolation its own row), `the_screw_twin_differentiates_like_the_reference` and the `twin` leg of `laws::geodesic`, 8.051 `u` at binary64 and 8.579 at binary32 ([`0054`](./decisions/0054-the-screw-twin-takes-two-arms-in-the-world-frame.md)) | 4 |
| `geodesic_jacobians` | `Dual` through the reference geodesic | 4 |
| `Gaussian::to_left` / `to_right` | dense $\mathrm{Ad}\,\Sigma\,\mathrm{Ad}^\top$: `reference::sen3jac_sandwich` with $J = \mathrm{Ad}$, componentwise within $2\gamma_{2D}\lvert A\rvert\lvert\Sigma\rvert\lvert A\rvert^\top$ (`to_left_and_to_right_match_reference_*`, [`0065`](./decisions/0065-a-gaussian-names-its-side-and-is-stored-symmetric.md)) | 5 |
| `Gaussian::between`, `Gaussian::compose` (K1, K2 of §2.3) | the dense $J\Sigma J^\top$, $J = [J_a\ J_b]$ written by `write_dense` into a $D\times 2D$ matrix from `between_jacobians` / `compose_jacobians`, sums left to right: `reference::gaussian_between`, `reference::gaussian_compose`; componentwise within $\gamma_{24}\lvert J\rvert\lvert\Sigma\rvert\lvert J\rvert^\top$, both sides, binary64 and binary32, SO(3), SE(3), SE₂(3), Sim(3), ℝ³ (`gaussian_between_matches_reference`, `gaussian_compose_matches_reference`); the laws `the_side_diagram_commutes`, `between_is_compose_after_inverse`, `independence_recovers_gg9c`, and the negative controls `between_rejects_*` ([`0124`](./decisions/0124-a-joint-law-s-operations-form-their-own-jacobians.md), [`0129`](./decisions/0129-between-uniform-actions-and-fused-spline-jacobians.md)) | 5 |
| `Gaussian::inverse` | none: the covariance and `mean.inverse()` bit for bit (`gaussian_inverse_is_exact`, [`0124`](./decisions/0124-a-joint-law-s-operations-form-their-own-jacobians.md)) | 5 |
| `gamma_apply_jacobians` | `Dual` through `reference::gamma_apply`: the first 40 terms of $\sum W^n v/(n+m)!$, left to right, for $\theta \le \pi$ and $m!$ exact at `S`; tolerance per $\theta$ band (`gamma_apply_jacobians_matches_reference_*`, [`0064`](./decisions/0064-the-integrated-exponentials-reuse-the-swept-switches.md), [`0066`](./decisions/0066-gamma-shares-its-coefficients-and-a-gaussian-factors-once.md)) | 5 |
| `so3::exp_gamma_apply`, `exp_gamma_apply_jacobians` | the separate calls `SO3::exp`, `gamma1(φ) * v`, `gamma2(φ) * v` and `gamma_apply_jacobians::<1 \| 2>`, **to the bit** on every lane, `Dual` included (`exp_gamma_apply_matches_reference_*`; on the corpus, `exp_gamma_apply_is_the_separate_calls_on_the_corpus`, [`0119`](./decisions/0119-exp-and-gamma-share-one-evaluation.md)) | 5 |
| `so3::chordal_mean` | `reference::chordal_mean`: the composition of public functions, $M$ and $W$ by `Matrix` sums of `to_matrix` times $w_i$ in the samples' order, `SO3::from_matrix(&nearest_rotation(&M))` and `eig3_values` of $\tfrac12(P + P^\top)$ over $W$, **to the bit** at `f64`, `f32`, `Dual<f64, 1>` and `Dual<f32, 1>` (`chordal_mean_matches_reference`, [`0122`](./decisions/0122-the-chordal-mean-returns-the-polar-eigenvalues.md)) | 6 |
| `Sim3Jac::mul`, `inverse`, `apply`, `apply_transpose`, `sandwich` | dense product / Gauss–Jordan / $Jx$ / $J^\top x$ / $J\Sigma J^\top$: `reference::sim3jac_*` ([`0070`](./decisions/0070-sim3-a-structured-jacobian-and-a-series-on-delta.md)) | 5 |
| `Sim3Jac::add`, `scale` | dense entrywise sum / $x\,k$: `reference::sim3jac_{add, scale}`, bit for bit on every stored entry, a structural zero compared as a zero (`sim3jac_add_matches_reference`, `sim3jac_scale_matches_reference`, [`0112`](./decisions/0112-a-jacobian-sums-by-name.md)) | 7 |
| `Sim3::jr_inv`, `jl_inv` (block algebra) | dense Gauss–Jordan inverse of `jr`, `jl` | 5 |
| `S2Chart::local` | $\mathrm{Log}$ of the minimal rotation taking $n$ to $m$, projected on $B$: `reference::s2_local`, the quaternion $(1 + n\cdot m,\ n \times m)$ normalized through `SO3::log`; `s2_local_matches_reference` scores the difference over `local`'s conditioning $\alpha/\sin\alpha$, 5.870 `u` at binary64 and 6.034 at binary32 ([`0067`](./decisions/0067-the-sphere-takes-plane-coordinates-and-both-precisions.md)) | 5 |
| `Quat::renormalize` (§3.6's split $\eta$ and $q - q\,h$) | $q\,(1 - h)$ with $\eta$ from `norm_sq` and $1 - h$ rounded: `reference::renormalize`; `renormalize_matches_reference` at binary64, binary32 and the `Dual<f64, 4>` lanes, twice the measured `2.00`, `2.00`, `7.00 u`; the step is a primitive too, scored by its corpus id `quat_renormalize` ([`0127`](./decisions/0127-renormalize-forms-eta-exactly-and-steps-to-second-order.md)) | 3 |
| `helicoid_spline::Segment::value` ($X_0 A_1 \cdots A_{K-1}$, left to right; on $\mathbb R^n$ (`Linear`) the anchored $\mathrm{Exp}(c_m + \sum_{s\ne m} b_s(c_s - c_m))$, [`0125`](./decisions/0125-a-spline-s-kernel-is-chosen-per-group.md)) | $X_0 (A_1 (\cdots A_{K-1}))$ with `Log` of $X_{j-1}^{-1}X_j$ spelled out, the cumulative form on every group: `reference::spline_value`; `spline_kinematics_matches_reference`, and on $\mathbb R^n$ the anchored sum and the Jacobians' basis recomputed from $\tilde n_s - \tilde n_{s+1}$ to the bit (`rn_is_the_anchored_sum_and_the_basis_bitwise`) | 7 |
| `helicoid_spline::Segment::kinematics` (§21's forward recursion) | the closed-form sums $\omega = \sum_j \mathrm{Ad}_{P_j^{-1}}\dot\lambda_jd_j$, $\dot\omega = \sum_j \mathrm{Ad}_{P_j^{-1}}(\ddot\lambda_jd_j + \dot\lambda_j\,\mathrm{ad}(\omega^{(j)})d_j)$ and $\ddot\omega = \sum_j \mathrm{Ad}_{P_j^{-1}}(\dddot\lambda_jd_j + \ddot\lambda_j\beta_j + \mathrm{ad}(d_j)(\dot\lambda_j^2\beta_j - 2\dot\lambda_j\dot\omega^{(j)}))$, $\dot\omega^{(j)}$ an explicit partial sum, over explicit suffix products, $O(K^2)$: `reference::spline_kinematics`; `spline_kinematics_matches_reference`, and `Dual` through the value (`velocity_and_acceleration_are_time_derivatives`) and through $\dot\omega$ (`jerk_is_the_time_derivative_of_acceleration`) | 7 |
| `helicoid_spline::JacSegment::kinematics_jacobians` (§21's backward accumulation, $O(K)$) | forward accumulation per control, $O(K^2)$, the same side conversion: `reference::spline_jacobians`; `spline_jacobians_matches_reference` at both sides, and `Dual` along $X_m\mathrm{Exp}(\epsilon)$ and $\mathrm{Exp}(\epsilon)X_m$ (`jacobians_match_dual`) | 7 |
| `SO3::from_x_axis_z_hint_jacobians` (SO.17's closed forms, §23) | `Dual<S, 6>` through `SO3::from_x_axis_z_hint` and `rminus` (`lminus` for the left), in $x$ and $z$; the value is a primitive with its corpus ids (D7). `from_x_axis_z_hint_jacobians_match_dual`, both sides, binary64 and binary32 ([`0123`](./decisions/0123-a-rotation-from-an-axis-and-a-hint-reports-its-sine.md)) | 6 |
| `chol_solve` (`helicoid-linalg`) | composition of public fns, no `reference` item: `solve_upper(&l.transpose(), solve_lower(&l, b))` | 2 |
| `lq3` (`helicoid-linalg`) | composition of public fns, no `reference` item: `rq3` of the reversed matrix, reversed, bit for bit at every `S` (`lq3_matches_reference`, [`0117`](./decisions/0117-rq-and-lq-are-gram-schmidt-twice-on-scaled-rows.md)) | 2 |
| `eig3_values` (`helicoid-linalg`, the frame not accumulated) | composition of public fns, no `reference` item: `eig3(a).0`, bit for bit at every `S`, a `NaN` one value (`eig3_values_matches_reference`, [`0104`](./decisions/0104-the-eigenvalues-come-without-the-frame.md)) | 2 |

## 15. Cholesky and the triangular solves

Fixed size $N$, over any `Real`; only one triangle of the input is read, the caller owns symmetry.

### 15.1 Recurrence

For symmetric positive definite $A$ there is a unique lower-triangular $L$ with positive diagonal
and $A = L L^\top$. Since $(L L^\top)_{ij} = \sum_{k \le j} L_{ik} L_{jk}$ for $i \ge j$, solving
for the last term column by column (Cholesky–Crout) gives, for $j = 0, \dots, N-1$:

$$
d_j = a_{jj} - \sum_{k<j} L_{jk}^2, \qquad L_{jj} = \sqrt{d_j}, \qquad
L_{ij} = \frac{a_{ij} - \sum_{k<j} L_{ik} L_{jk}}{L_{jj}}\quad (i > j).
$$

Every sum runs in increasing $k$ from its first term, and the pivot is $a_{jj}$ minus the
*finished* sum, not a running subtraction: the operation sequence is fixed (D16) and pinned to the
bit by `the_factor_sums_left_to_right_and_subtracts_the_finished_sum`. The solves are
$x_i = (b_i - \sum_{k<i} l_{ik} x_k)/l_{ii}$ (forward, $i$ ascending) and
$x_i = (b_i - \sum_{k>i} u_{ik} x_k)/u_{ii}$ (backward, $i$ descending, $k$ ascending); $A x = b$
from the factor is §15.6.

### 15.2 The mask and the failure convention

With $\mathrm{fin}(v) \Leftrightarrow 0 \cdot v = 0$ (false for NaN and $\pm\infty$), a pivot passes
iff $\mathrm{ok}_j = (0 < d_j) \wedge \mathrm{fin}(d_j)$, and an entry $\hat x_{ij}$ (the quotient
above, as computed) passes iff $\mathrm{fin}(\hat x_{ij})$. The mask is
$\bigwedge_j \mathrm{ok}_j \wedge \bigwedge_{\mathrm{ok}_j,\, i>j} \mathrm{fin}(\hat x_{ij})$: a statement
about the *computed* values, not a certificate about $A$. A zero pivot ($\pm 0$) is not positive:
a singular matrix is not positive definite. Nothing branches; every lane evaluates every arm, so
the failed arms are made harmless:

- a failed pivot stores $L_{jj} = 1$ ($\sqrt{\cdot}$ is fed $\mathrm{select}(\mathrm{ok}_j, d_j, 1)$,
  so a `Dual` derivative stays finite) and $L_{ij} = +0$ for every $i > j$, so garbage does not
  feed later columns (it squares per column: $M + M^\top$ with entries below 20 overflows `f32`
  at $N = 6$);
- an entry that is not finite (overflow, or NaN or $\infty$ read from $A$) is stored as $+0$.

Hence $L$ is finite for every input, entries above the diagonal are $+0$, and $\operatorname{diag}
L > 0$. Overflow is reported through the mask, not returned as $\infty$; the magnitude range of
$A$ is therefore not a domain of `chol`.

### 15.3 Domains

`chol` accepts every input, so it asserts nothing (`API.md` R4, R6: the mask is the report); its
domain is "positive definite", on which $L$ is the Cholesky factor. `solve_lower`, `solve_upper`
and `chol_solve` need every diagonal entry nonzero and not NaN, `debug_assert!`ed; a release build
divides and returns $\pm\infty$ or NaN.

### 15.4 Error bounds (Higham, *Accuracy and Stability of Numerical Algorithms*, 2nd ed.)

With $\gamma_k = k u/(1 - k u)$ and $u$ as in §2.1, when the mask is set (the factorization ran to
completion):

- **Thm 10.3.** $\hat L \hat L^\top = A + E$, $\lvert E \rvert \le \gamma_{N+1}
  \lvert \hat L \rvert \lvert \hat L \rvert^\top$ entrywise, however ill-conditioned $A$ is.
- **Thm 8.5.** A triangular solve returns $(T + E)\hat x = b$, $\lvert E \rvert \le \gamma_N
  \lvert T \rvert$.
- **Thm 10.4.** Solving $A x = b$ through $\hat L$ returns $(A + E)\hat x = b$,
  $\lvert E \rvert \le \gamma_{3N+1} \lvert \hat L \rvert \lvert \hat L \rvert^\top$.

The converse fails: a positive definite $A$ with $\mathrm{cond}(A)$ near $1/u$, or a rank-deficient
positive semidefinite one, has a pivot that is zero or tiny in exact arithmetic and is rounding
noise as computed, so the mask may go either way there. A clear mask means "a computed pivot was
not positive, or an entry overflowed". The tests check each bound with its own product's roundings
added (`chol_tests`, header).

### 15.5 Forward mode

Through `Dual` the recurrence differentiates itself. It agrees with
$\mathrm{d}L = L\,\Phi(L^{-1}\,\mathrm{d}A\,L^{-\top})$, $\Phi(X)$ the lower triangle of $X$ with
the diagonal halved (checked by hand at $A = \left[\begin{smallmatrix}4&2\\2&5\end{smallmatrix}\right]$
in `the_dual_derivative_matches_a_hand_derivation`). Derivative lanes of a failed arm are those of
the constants $1$ and $0$; outside the domain of `Dual::sqrt` and the quotient (§12) they follow
those rows.

### 15.6 Solving $A x = b$ from the factor

$A x = b$ is $L y = b$ (forward solve, §15.1) then $L^\top x = y$. With $u = L^\top$, $u_{ik} =
l_{ki}$, the second is the backward solve of §15.1 read from $L$ directly:

$$
x_i = \frac{y_i - \sum_{k>i} l_{ki}\, x_k}{l_{ii}}, \qquad i = N-1, \dots, 0,
$$

$k$ ascending from $i+1$, the sum accumulated from its first term and $+0$ when empty. $l_{ki}$ for
$k > i$ is column $i$ below its diagonal, so `chol_solve` reads $L$ in storage order and forms no
$L^\top$. It is defined as, and tested against (`chol_solve_matches_reference`), the composition
`solve_upper(&l.transpose(), solve_lower(&l, b))`, its reference twin (§14).

**Bit identity.** `transpose` moves entries and computes nothing, so $u_{ik}$ and $l_{ki}$ are the
same bits. Both routines then run the same sequence of `S` operations on the same operands: the
products $l_{ki} \cdot x_k$ in that operand order, the left fold of `sum`, the subtraction from
$y_i$, the division by $l_{ii}$, and the same `debug_assert!` on the same diagonal. The output is
therefore equal to the bit in every lane of every `S` (`f64`, `f32`, `Dual`), $\pm 0$ and
$\pm\infty$ included, and so is the release behaviour at a zero or NaN diagonal. The one exception
is the sign and payload of a NaN produced by arithmetic, which Rust leaves unspecified and a
release build may swap by commuting operands (`PHASE2.md` §3): a NaN is a NaN in both. The error
bound is that of the composition (Thm 10.4, §15.4).

## 16. The real roots of a cubic

`solve_cubic`'s formulas ([`0031`](./decisions/0031-what-the-cubic-port-inherits.md)); its
arms and tolerances are the rustdoc's table.

- **Monic form.** $a$, $b$, $c$, $d$ are first scaled by one power of two when $\lvert a\rvert$ lies
  outside $[2^{-1020}, 2^{1020})$ ($[2^{-124}, 2^{124})$ at `f32`), which changes no root; then
  $B = b\cdot(1/a)$, $C = c\cdot(1/a)$, $D = d\cdot(1/a)$. The cubic is one when $a \ne 0$ and
  $B$, $C$, $D$ are finite. There is no floor on $a$.
- **Homogenisation.** With $s = \max(\lvert B\rvert, \lvert C\rvert^{1/2}, \lvert D\rvert^{1/3})$ and
  $m$ a power of two, $x = m y$ gives $y^3 + (B/m)\,y^2 + (C/m^2)\,y + D/m^3$, formed exactly. $m = 1$
  while $s \in [2^{-128}, 2^{128})$ (`f64`), $[2^{-7}, 2^{16})$ (`f32`), where neither $p^3$ nor
  $q^2$ can over- or underflow; outside, two-sided power-of-two steps bring $s$ in. Every comparison
  is on an exact power-of-two multiple of a coefficient, so no $\sqrt{\ }$ or $\sqrt[3]{\ }$ is
  taken and scaling the cubic by $2^k$ scales its roots by $2^k$ exactly.
- **Depressed cubic.** $y = t - B/3$ gives $t^3 + p\,t + q$, $p = C - B^2/3$,
  $q = 2B^3/27 - BC/3 + D$, $\Delta = q^2/4 + p^3/27$.
- **One real root** ($\Delta$ above its band). $w = \sqrt[3]{-q/2 + \operatorname{copysign}(\sqrt\Delta, -q/2)}$,
  a sum of like signs, and $v = -(p/3)/w$ from $w v = -p/3$. Both of the following are formed and
  one selected, without a branch. The root is $w + v$ where
  $p \le 0$, where the two have one sign, and $-q / (w^2 + p/3 + v^2)$ where $p > 0$: the same root
  from $w^3 + v^3 = -q$ over $w^2 - wv + v^2$, a sum of positive terms, where $w + v$ cancels for a
  root small against $s$.
- **Three real roots** ($\Delta$ below its band, or $p < 0$): $2r\cos(\arccos(3q/(2pr))/3 - 2\pi k/3)$,
  $r = \sqrt{-p/3}$, the argument clamped to $[-1, 1]$. **Otherwise** ($p \ge 0$ and both summands
  of $\Delta$ zero or underflowed: a triple root of the scale) $\sqrt[3]{-q}$.
- **Each root** is $(t - B/3)\cdot m$.

## 17. The symmetric 3×3 eigendecomposition

`eig3`'s formulas ([`0081`](./decisions/0081-eig3-is-four-jacobi-sweeps.md),
[`0084`](./decisions/0084-eig3-leaves-jacobi-when-it-has-converged.md)). Only the lower
triangle $a_{ij}$, $i \ge j$, is read.

- **Non-finite input.** If any entry is not finite every entry is replaced by $0$ (the safe
  argument) and the eigenvalues are reported `NaN`.
- **Scaling.** With $m = \max\lvert a_{ij}\rvert$, the entries are multiplied by a power of two
  $f$ that brings $m$ into $[2^{-128}, 2^{128})$ (`f64`), $[2^{-32}, 2^{32})$ (`f32`); $f = 1$
  inside it and at $m = 0$. Outside, two-sided steps at $2^{512}, 2^{256}, 2^{128}, 2^{64}$
  ($2^{64}, 2^{32}, 2^{16}, 2^{8}$): at $2^k$, divide where $m \ge 2^k$, multiply where
  $m < 2^{1-k}$ (`real::pow2_step`). Every step goes the same way, and the entries are multiplied
  by the first step's factor, then by the product of the others: two factors, since one `f32`
  cannot carry the smallest subnormal to §18's window. The largest entry stays normal and scales
  exactly; an entry that falls below the smallest normal rounds, at most twice by less than
  $2^{-1074}\cdot2^k$, far below $u\lvert A\rvert$. Every window's steps reach it from every finite
  $m$, a compile-time check. The eigenvalues are multiplied by $1/f$ at the end.
- **Order of rotations.** The first rotation is $(p, q, r) = (0, 1, 2)$; each rotation is followed
  by the pair that shares its second index, $(p, q, r) \to (q, r, p)$: $(0, 1), (1, 2), (2, 0),
  (0, 1), \dots$, at most twelve, $V = I$ at the start. After the first, $a_{rp} = 0$, the entry the
  previous rotation annihilated.
- **Rotation.** $d = a_{qq} - a_{pp}$, $w = 2a_{pq}\operatorname{copysign}(1, d)$ and $w_2$ (below) for
  $w^2$: $h = \sqrt{d^2 + w_2}$ (the root of $1$ where $d^2 + w_2$ is below the smallest normal),
  $\mathrm{den} = \lvert d\rvert + h$, $t = w/\mathrm{den}$, $c^2 = \mathrm{den}/2h$,
  $c = \sqrt{c^2}$, $s = c\,t$ ($c^2 = c = 1$ in the safe arm). Then
  $a_{pp} \leftarrow a_{pp} - \delta$, $a_{qq} \leftarrow a_{qq} + \delta$ with
  $\delta = \operatorname{copysign}(1, d)\,(w_2/2)/\mathrm{den}$ ($= t\,a_{pq}$, read from $w_2$),
  $a_{pq} \leftarrow 0$, $(a_{rp}, a_{rq}) \leftarrow (c\,a_{rp} - s\,a_{rq},\ s\,a_{rp} + c\,a_{rq})$,
  $(v_p, v_q) \leftarrow (c\,v_p - s\,v_q,\ s\,v_p + c\,v_q)$. This is $J^\top A J$ with $J$ the
  rotation $\begin{bmatrix}c & s\\ -s & c\end{bmatrix}$ in the $(p, q)$ plane, $\tan\theta = t$,
  $\lvert t\rvert \le 1$, which annihilates $a_{pq}$; no step divides by $a_{pq}$.
- **The next square.** The next rotation's entry is $a_{rq} \leftarrow c\,z$ with $z = t\,a_{rp} +
  a_{rq}$ (so $z = a_{rq}$ after the first); its $w_2 = 4z^2c^2$, from $c^2$ rather than $c$. The
  first rotation's $w_2$ is $w^2$. The next $d$ is recomputed from the stored diagonal.
- **Exit.** After each rotation, with $\lvert A\rvert$ the largest scaled entry: where both entries
  left are at most $u\lvert A\rvert$ ($u = 2^{-53}$, $2^{-24}$), no further rotation. Then the
  **polish**: the rotations of $(p, q)$ (its carried $w_2$) and $(q, r)$ ($w_2 = (2a_{qr})^2$), both
  computed from that state as above, the
  first applied to $(v_p, v_q)$, the second to $(v_q, v_r)$, the diagonal moved by both $\delta$s,
  the entries dropped. The eigenpairs are $(a_{rr}, v_r), (a_{pp}, v_p), (a_{qq}, v_q)$, index order
  for an exit after the first rotation.
- **Order and sign.** The diagonal and the columns are sorted ascending by the compare-exchange
  network $(0, 1), (1, 2), (0, 1)$, an exchange where the second is strictly less; each exchange
  negates the first column's sign, so $\det V = +1$.
- **Normalisation.** After the sort, each column $v \leftarrow v\,(3/2 - \lVert v\rVert^2/2)$, one Newton
  step on $1/\lVert v\rVert$; every column is within about $17u$ of unit length before it.

## 18. The 3×3 singular value decomposition

`svd3`'s formulas ([`0101`](./decisions/0101-svd3-is-one-sided-jacobi-on-eig3-s-rotation.md),
`docs/maths/svd3.md`). The result is in the **signed convention**: $A = U\Sigma V^\top$,
$U, V \in \mathrm{SO}(3)$, $\sigma_1 \ge \sigma_2 \ge \lvert\sigma_3\rvert$,
$\operatorname{sign}\sigma_3 = \operatorname{sign}\det A$; then $UV^\top$ is the nearest rotation
where that is unique (SV.4).

- **Non-finite input and scaling** as §17, on all nine entries, with the windows
  $[2^{-128}, 2^{128})$ (`f64`) and $[2^{-7}, 2^{28})$ (`f32`), and at `f32` the steps
  $2^{64}, 2^{64}, 2^{32}, 2^{16}, 2^{8}$: the rotation's radicand is of degree four in $A$ (SV.6).
  $\Sigma$ is multiplied by $1/f$ at the end.
- **Sweep.** $B = A$, $V = I$. Pairs in §17's order, $(0, 1), (1, 2), (2, 0), \dots$, each followed by
  the pair that shares its second index. For the pair $(p, q)$: $\alpha = \lVert b_p\rVert^2$,
  $\beta = \lVert b_q\rVert^2$, $\gamma = b_p\cdot b_q$, and §17's rotation with $d = \beta - \alpha$,
  $a_{pq} = \gamma$, $w_2 = (2\gamma)^2$, which gives $(c, s)$, $c = 1$ in its safe arm (SV.1); then
  $(b_p, b_q) \leftarrow (c\,b_p - s\,b_q,\ s\,b_p + c\,b_q)$ and the same on $V$. The Gram entries
  are recomputed from the rotated columns; $\alpha_r$, whose column did not move, is carried.
- **Exit.** After each rotation, where every pair has $\gamma_{ij}^2 \le 16u^2\alpha_i\alpha_j$ or
  holds a null column, $\alpha_k \le f = u^2\max_k\alpha_k$ ($u = 2^{-53}$, $2^{-24}$), no further
  rotation; at most twelve. A null column's direction is not needed: the finish loses at most its
  norm, $u\lVert B\rVert$. Then the **polish**: the rotations of the two pairs other than the last
  one rotated, both computed from that state, applied in turn to $B$ and $V$. The columns leave in
  index order for an exit after the first rotation.
- **Order.** The columns of $B$ and $V$ are sorted by $\alpha$, descending, by the compare-exchange
  network $(0, 1), (1, 2), (0, 1)$, an exchange where the second is strictly larger; an exchange is
  $(x_p, x_q) \leftarrow (x_q, -x_p)$ on both.
- **Finish.** $\sigma_1 = \sqrt{\alpha_1}$, $u_1 = N(b_1/\sigma_1)$ ($e_1$ where $\alpha_1 = 0$);
  $w' = b_2 - (u_1\cdot b_2)u_1$, $w = w' - (u_1\cdot w')u_1$ (twice: $b_2$ may leave the exit far
  from orthogonal to $b_1$), $\sigma_2 = \lVert w\rVert$, $u_2 = N(w/\sigma_2)$ (where
  $\lVert w\rVert^2$ is below the smallest normal, or $\lVert w\rVert^2 \le 2(u_1\cdot w)^2$, $w$
  within 45° of $u_1$ and so the projections' rounding, not a direction: $\sigma_2 = 0$ and the
  normalised residual of the axis of $u_1$'s smallest $\lvert\text{component}\rvert$, the first of
  equals, against $u_1$; the second case is a rank-one $B$ whose columns are $u_1$ to the last bit,
  such as $\pm J$, the matrix of ones up to signs, which kept $w \parallel u_1$ and gave $u_3 = 0$);
  $u_3 = N(u_1\times u_2)$; $\sigma_3 = u_3\cdot b_3$. $V$: $v_1 = N(v_1)$,
  $v_2 = N(v_2 - (v_1\cdot v_2)v_1)$, $v_3 = N(v_1\times v_2)$.
  $N(v) = v\,(3/2 - \lVert v\rVert^2/2)$, §17's Newton step.
- **Ties.** Where $\sigma_1 < \sigma_2$: $(u_1, u_2) \leftarrow (u_2, -u_1)$, the same on $V$, the
  values exchanged. Then where $\sigma_2 < \lvert\sigma_3\rvert$, $s = \operatorname{copysign}(1, \sigma_3)$:
  $(u_2, u_3) \leftarrow (s\,u_3, -s\,u_2)$, $(v_2, v_3) \leftarrow (v_3, -v_2)$,
  $(\sigma_2, \sigma_3) \leftarrow (s\,\sigma_3, s\,\sigma_2)$. Then the first again (SV.5).

## 19. The nearest rotation

`nearest_rotation`'s formulas ([`0102`](./decisions/0102-the-nearest-rotation-takes-newton-where-it-is-well-posed.md),
`docs/maths/svd3.md` PO.1–PO.3). The result is $U\,\mathrm{diag}(1, 1, d)V^\top$, $d =
\operatorname{sign}\det M$, the Frobenius-nearest rotation (SO.13(c)), one of the nearest where it
is not unique.

- **Non-finite input and scaling** as §18; a non-finite entry gives a matrix of `NaN`. The rotation
  is not scaled back.
- **Arms.** With $n = \lVert M\rVert_F$, $\tau = 2^{-26}$ (`f64`), $2^{-12}$ (`f32`) and $\det M$ from
  the cofactors: Newton where $\det M > \tau n^3$; reflect where $\det M < -\tau n^3$; `svd3`
  between, the zero matrix included.
- **Newton**, from $X = M$: $C = [x_2\times x_3,\ x_3\times x_1,\ x_1\times x_2]$, $\delta = x_1\cdot c_1$,
  $\mu = \sqrt{\sqrt{\lVert C\rVert_F^2/\lVert X\rVert_F^2}/\lvert\delta\rvert}$,
  $X \leftarrow \tfrac12(\mu X + C/(\mu\delta))$; after each step, where $\lVert X_{k+1} - X_k\rVert_F^2
  \le 48u^2$, no further step; at most eight.
- **Reflect.** $Q$ = Newton from $M$ ($\det Q = -1$); $H = \tfrac12(Q^\top M + M^\top Q)$; $\lambda$ the
  smallest eigenvalue of `eig3`$(H)$, then $\lambda \leftarrow \lambda + \det(H - \lambda I)/t$,
  $t = \operatorname{tr}\mathrm{adj}(H - \lambda I)$, both at the old $\lambda$; where $t \le e(g + e)$,
  $e = 16u\,n$, $g$ the largest eigenvalue of `eig3`$(H)$ less the smallest, the `svd3` arm; otherwise $P = \mathrm{adj}(H - \lambda I)/t$ at the new $\lambda$ and $R = Q - 2QP$,
  then the polish.
- **`svd3`.** $R = UV^\top$ from §18, then the polish.
- **Polish.** One Newton step, and a second where the first had $\lVert\Delta\rVert_F^2 > u$.

`so3::chordal_mean`, the weighted chordal L2 mean of rotations
([`0122`](./decisions/0122-the-chordal-mean-returns-the-polar-eigenvalues.md), `docs/maths/svd3.md`
PO.4), is this projection of their weighted sum:

- $M = \sum_iw_iR(q_i)$ and $W = \sum_iw_i$, each entry accumulated in the iterator's order,
  $M_{jk} \leftarrow M_{jk} + w_iR_{jk}$ (a multiply then an add, no `mul_add`, D16), from
  `SO3::to_matrix`.
- $\bar R$ = `SO3::from_matrix(&nearest_rotation(&M))`, both unchanged.
- $P = \bar R^\top M$ from the matrix `from_matrix` read, $H = \tfrac12(P + P^\top)$ formed on one
  triangle, so symmetric exactly; $\lambda$ = `eig3_values(&H)` divided by $W$ entry by entry, $W$
  replaced by $1$ where $W \le 0$. In exact arithmetic $\lambda = (d\sigma_3, \sigma_2, \sigma_1)/W$,
  and $0 \le \lambda_1 + \lambda_2 \le 2$ is the projection's conditioning without its units.

## 20. The symmetric N×N eigendecomposition

`eig_sym`'s formulas, $4 \le N \le 64$ ([`0111`](./decisions/0111-eig-sym-is-eig3-s-jacobi-at-general-n.md), [`0118`](./decisions/0118-eig-sym-reaches-n-64.md)).
Only the lower triangle $a_{ij}$, $i \ge j$, is read; the working matrix holds both triangles.

- **Non-finite input and scaling** as §17, over the lower triangle, with §17's windows and steps.
  The eigenvalues are multiplied by $1/f$ at the end.
- **Order of rotations.** Sweeps over the pairs $(p, q)$, $p < q$, in lexicographic order (cyclic
  by rows), $V = I$ at the start.
- **Threshold.** With $r_i = \sqrt{\lvert a_{ii}\rvert}$, recomputed for $p$ and $q$ after each
  rotation, $u = 2^{-53}$, $2^{-24}$, and `tiny` the smallest normal number: the pair rotates where
  $\lvert a_{pq}\rvert > \max(u\,r_p r_q, \mathrm{tiny})$. Otherwise it is kept: every entry
  stays as it is, selected, not rotated by $(c, s) = (1, 0)$, which turns a $-0$ beside a negative
  entry into $+0$.
- **Rotation.** §17's, with $d = a_{qq} - a_{pp}$ and $w_2 = (2a_{pq})^2$, except for a small pair
  (below):
  - $a_{pp} \leftarrow a_{pp} - \delta$, $a_{qq} \leftarrow a_{qq} + \delta$, $a_{pq} = a_{qp} \leftarrow 0$;
  - for every $k$, $(a_{kp}, a_{kq}) \leftarrow (c\,a_{kp} - s\,a_{kq},\ s\,a_{kp} + c\,a_{kq})$, the
    same in rows $p$, $q$;
  - $(v_p, v_q) \leftarrow (c\,v_p - s\,v_q,\ s\,v_p + c\,v_q)$.
- **A small pair**, $\lvert 2a_{pq}\rvert < \sqrt{\mathrm{tiny}}$ ($2^{-511}$, $2^{-63}$): $w_2$
  underflows and §17's $\delta$, read from it, is lost; where $\lvert d\rvert$ is below
  $\sqrt{\mathrm{tiny}}$ too, §17 takes its safe arm and leaves the pair unrotated. Either loses an
  eigenvalue the relative threshold keeps. So:
  - where $\lvert d\rvert < \sqrt{\mathrm{tiny}}$, $d$ and $a_{pq}$ are multiplied by $2^{512}$,
    $2^{64}$ before §17's formulas and $\delta$ by the inverse after them. The scaling is exact and
    the angle invariant under it. A rotating pair has $\lvert a_{pq}\rvert > \mathrm{tiny}$, so the
    scaled $w_2$ is normal and the safe arm is not taken;
  - where $w_2$ is then still below `tiny`, $\delta = t\,a_{pq}$, which squares nothing.
- **Exit.** After a sweep in which every pair was kept, or after $\mathrm{CAP}_N$ sweeps:
  $8, 10, 11, 11, 12, 12, 12, 13, 13, 14, 14, 14, 15$ for $N = 4, \dots, 16$.
- **Polish.** One more sweep, every pair rotated whatever its size: §17's polish at $N$. An exactly
  zero entry rotates by the identity.
- **Order and sign.** The diagonal and the columns are sorted ascending by the odd–even transposition
  network: $N$ passes of the exchanges $(i, i+1)$ for $i$ even, then odd, alternately, each an
  exchange where the second is strictly less. The network is stable. Each exchange negates a
  sign, applied to the first column after the sort, so $\det V = +1$.
- **Normalisation** as §17, each column.

## 21. Uniform cumulative B-splines

`helicoid-spline`'s formulas ([`0114`](./decisions/0114-a-spline-evaluates-the-window-it-is-handed.md),
[`0115`](./decisions/0115-the-spline-tables-are-exact-integers.md)), on any `LieGroup`, rotation-first
and right-trivialized. Derivations: [`maths/splines.md`](./maths/splines.md).

- **Kernels** ([`0125`](./decisions/0125-a-spline-s-kernel-is-chosen-per-group.md)). A group's
  `SplineGroup::Kernel` chooses the evaluation. `Cumulative` is every bullet below. On
  `Product<A, B>`, `Pair` evaluates each factor with its own kernel on its own window and puts the
  results side by side: the value by `from_parts`, each derivative as the tangent pair, each
  Jacobian by `ProductJac::from_blocks`. Every product operation is componentwise, so this is
  `Cumulative` on the product to the bit wherever both factors are `Cumulative`.

- **Window.** Order $K$ (degree $K - 1$), controls $X_0, \dots, X_{K-1}$, segment parameter $u$,
  inverse knot spacing $h^{-1}$. Every array has length $K$; slot 0 of a per-increment array is
  unused.
- **Basis, as integers.** With $C(\cdot,\cdot)$ the binomial coefficient,
  $n_{s,k} = C(K-1, k)\sum_{l=s}^{K-1}(-1)^{l-s}\,C(K, l-s)\,(K-1-l)^{K-1-k}$ is an integer, and the
  non-cumulative basis is $b_s(u) = \sum_k n_{s,k}u^k / (K-1)!$. The cumulative numerators are
  $\tilde n_{j,k} = \sum_{s=j}^{K-1} n_{s,k}$. Every $\lvert n\rvert$, $\lvert\tilde n\rvert$,
  $k\lvert\tilde n_{j,k}\rvert$, $k(k-1)\lvert\tilde n_{j,k}\rvert$ and $k(k-1)(k-2)\lvert\tilde n_{j,k}\rvert$,
  and the same multiples of $\lvert n_{s,k}\rvert$ ([`0125`](./decisions/0125-a-spline-s-kernel-is-chosen-per-group.md); at most 360), for $K \le 6$ is below
  $2^{24}$,
  and a `const` assertion keeps it so.
- **Weights.** For $j \ge 1$:
  - $\lambda_j = H_j / (K-1)!$ with $H_j$ Horner on $\tilde n_{j,K-1}, \dots, \tilde n_{j,0}$ at $u$;
  - $\dot\lambda_j = h^{-1}\,(\dot H_j/(K-1)!)$, with $\dot H_j$ Horner on $k\,\tilde n_{j,k}$,
    $k \ge 1$;
  - $\ddot\lambda_j = (h^{-1}h^{-1})\,(\ddot H_j/(K-1)!)$, with $\ddot H_j$ Horner on
    $k(k-1)\,\tilde n_{j,k}$, $k \ge 2$;
  - $\dddot\lambda_j = (h^{-1}h^{-1}h^{-1})\,(\dddot H_j/(K-1)!)$, with $\dddot H_j$ Horner on
    $k(k-1)(k-2)\,\tilde n_{j,k}$, $k \ge 3$; for $K < 4$ it is not formed and reads $+0$
    ([`0120`](./decisions/0120-the-spline-owes-a-third-derivative.md)).

  Each coefficient is `S::lit` of an integer, the division is one correctly rounded operation, and
  the $h^{-1}$ product is formed last. $\lambda_0 = 1$ and $\dot\lambda_0 = \ddot\lambda_0 = \dddot\lambda_0 = 0$.
  A weight above the requested derivative order $D \le 3$ is not formed and reads 0. The rows below
  $D$ are the same operations at every $D$. `Weights` keeps $u$ and $h^{-1}$ ([`0125`](./decisions/0125-a-spline-s-kernel-is-chosen-per-group.md)).
- **Increments** (per segment). $d_j = \mathrm{Log}(X_{j-1}^{-1}X_j)$ for $j = 1, \dots, K-1$, with
  `rminus`'s body. A Jacobian segment also holds $J_r^{-1}(d_j)$ and $J_l^{-1}(d_j)$, through the
  group's own `jr_inv` and `jl_inv`.
- **Value.** $A_j = \mathrm{Exp}(\lambda_j d_j)$ and $X = X_0 A_1 \cdots A_{K-1}$, multiplied left to
  right.
- **Velocity and acceleration.** $R_j = \mathrm{Ad}_{A_j^{-1}}$. With $\omega^{(0)} = \dot\omega^{(0)} = 0$,
  for $j = 1, \dots, K-1$:
  $$\omega^{(j)} = R_j\,\omega^{(j-1)} + \dot\lambda_j\,d_j,\qquad
  \dot\omega^{(j)} = R_j\,\dot\omega^{(j-1)} + \ddot\lambda_j\,d_j + \dot\lambda_j\,\mathrm{ad}\big(\omega^{(j)}\big)\,d_j,$$
  and $\omega = \omega^{(K-1)}$, $\dot\omega = \dot\omega^{(K-1)}$: the right-trivialized
  $(X^{-1}\dot X)^\vee$ and its time derivative. The last term uses $\mathrm{ad}(d_j)\,d_j = 0$.
- **Jerk** ([`0120`](./decisions/0120-the-spline-owes-a-third-derivative.md)). With
  $\beta_j = \mathrm{ad}(\omega^{(j)})\,d_j$ and $\ddot\omega^{(0)} = 0$:
  $$\ddot\omega^{(j)} = R_j\,\ddot\omega^{(j-1)} + \dddot\lambda_j\,d_j + \ddot\lambda_j\,\beta_j + \dot\lambda_j\,\mathrm{ad}(d_j)\big(\dot\lambda_j\,\beta_j - 2\,\dot\omega^{(j)}\big),$$
  and $\ddot\omega = \ddot\omega^{(K-1)}$. $\beta_j$ is formed once, unscaled, and
  $\dot\omega^{(j)}$'s last term is $\beta_j$ scaled by $\dot\lambda_j$. The right-hand side is
  evaluated left to right, the argument of $\mathrm{ad}(d_j)$ first. A Jacobian evaluation at
  $D = 3$ forms $\ddot\omega$ by the same operations and no Jacobian of it.

  | Group | $\omega$, $\dot\omega$ | $\ddot\omega$ |
  |---|---|---|
  | SO(3) | body rate $\omega_B$, body angular acceleration $\alpha_B$ | $\dot\alpha_B$ |
  | $\mathbb R^n$ ($R_j = I$, $\mathrm{ad} = 0$) | $\dot p = \sum_j\dot\lambda_j d_j$, $\ddot p = \sum_j\ddot\lambda_j d_j$, world frame | $\dddot p = \sum_j\dddot\lambda_j d_j$ |
  | `Product<SO3, R3>` | componentwise: $(\omega_B, \dot p_W)$ and $(\alpha_B, \ddot p_W)$ | $(\dot\alpha_B, \dddot p_W)$ |
  | SE(3) | the body twist and its derivative; $\ddot p_W = R(\dot v + \omega \times v)$ downstream | the body twist's second derivative |
- **Jacobians, right** (`::<Right>`). Every control is perturbed as $X_m\,\mathrm{Exp}(\delta_m)$ and
  the value as $X\,\mathrm{Exp}(\epsilon)$; $\omega$ and $\dot\omega$ are tangents with no output side.
  - *Increments:* $\partial d_j/\partial\delta_j = J_r^{-1}(d_j)$ and
    $\partial d_j/\partial\delta_{j-1} = -J_l^{-1}(d_j)$. No other control reaches $d_j$.
  - *Step partials*, with $J_j = J_r(\lambda_j d_j)$:
    $$\frac{\partial\omega^{(j)}}{\partial d_j} = \lambda_j\,\mathrm{ad}\big(R_j\,\omega^{(j-1)}\big)J_j + \dot\lambda_j I,$$
    $$\frac{\partial\dot\omega^{(j)}}{\partial d_j} = \lambda_j\,\mathrm{ad}\big(R_j\,\dot\omega^{(j-1)}\big)J_j + \ddot\lambda_j I + \dot\lambda_j\,\mathrm{ad}\big(\omega^{(j)}\big) - \dot\lambda_j\,\mathrm{ad}(d_j)\,\frac{\partial\omega^{(j)}}{\partial d_j}.$$
  - *Carried maps*, accumulated backward from $T_{K-1} = I$, $C_{K-1} = 0$:
    $T_{j-1} = T_j R_j$ and $C_{j-1} = C_j R_j - \dot\lambda_j\,T_j\,\mathrm{ad}(d_j)\,R_j$.
    $T_j = \mathrm{Ad}_{P_j^{-1}}$ with $P_j = A_{j+1}\cdots A_{K-1}$. At $j = K - 1$ no
    product by $T_{K-1}$ or $C_{K-1}$ is formed: the operand is taken as is, and a $C_{K-1}$ term
    is not added. The values are those of the products, up to the sign of a zero entry.
  - *Per increment:*
    - $\partial X/\partial d_j = \lambda_j\,T_j J_j$;
    - $\partial\omega/\partial d_j = T_j\,\partial\omega^{(j)}/\partial d_j$;
    - $\partial\dot\omega/\partial d_j = C_j\,\partial\omega^{(j)}/\partial d_j + T_j\,\partial\dot\omega^{(j)}/\partial d_j$.
  - *Per control:* $\partial/\partial\delta_m = \sum_{j \in \{m, m+1\}\cap[1, K-1]}(\partial/\partial d_j)(\partial d_j/\partial\delta_m)$,
    plus $T_0$ for the value at $m = 0$. Each sum is `Jac::add`
    ([`0112`](./decisions/0112-a-jacobian-sums-by-name.md)), the term at $j = m + 1$ added to the
    term at $j = m$.

  The cost is $O(K)$ products per sample. The forward pass keeps $R_j$, $\omega^{(j)}$ and
  $\dot\omega^{(j)}$, and the backward pass forms $T_j$ and $C_j$.
- **Jacobians, left** (`::<Left>`), from the right ones:
  $J^{L}_{X,m} = \mathrm{Ad}_X\,J^{R}_{X,m}\,\mathrm{Ad}_{X_m^{-1}}$ for the value, and
  $J^{L}_{\omega,m} = J^{R}_{\omega,m}\,\mathrm{Ad}_{X_m^{-1}}$ for $\omega$ (likewise $\dot\omega$).
- **Gram matrices** ($\mathbb R^n$). The energy of the $r$-th derivative over one segment is
  $\mathbf c^\top(G^{(r)} \otimes I)\,\mathbf c$ in its $K$ controls, with
  $$G^{(r)}_{st} = h^{1-2r}\,\frac{1}{((K-1)!)^2}\sum_{p, q \ge r} n_{s,p}\,n_{t,q}\,\frac{p!}{(p-r)!}\,\frac{q!}{(q-r)!}\,\frac{1}{p+q-2r+1}.$$
  It is stored as integer numerators over one common denominator, both below $2^{24}$ for
  $K \le 6$, and each entry is `S::lit(num) / S::lit(den)` times $h^{-1}$ raised to $2r - 1$ by
  repeated products. A weighted energy $Q^{-1}$ is the caller's Kronecker product. Rows sum to 0
  for $r \ge 1$. Check values at $h = 1$: $G^{(1)}_{00} = 1/20$ at $K = 4$, and
  $G^{(2)}_{00} = 1/252$ at $K = 6$.
- **`Linear`, on $\mathbb R^n$** ([`0125`](./decisions/0125-a-spline-s-kernel-is-chosen-per-group.md)). `Rn`'s kernel. There every map above is
  its coordinate form exactly, and the spline is the weighted sum of its controls,
  $X = \sum_s b_sc_s$ (`maths/splines.md` BS.1, BS.10). Instead of the cumulative value and the
  backward pass:
  - *Segment.* $c_s = \mathrm{Log}(X_s)$ for $s = 0, \dots, K-1$, and the increments
    $d_j = c_j - c_{j-1}$ for $j \ge 1$ (`rminus`'s operation on `Rn`), both once per segment.
  - *Basis rows* $\beta^{(r)}_s = (d/du)^r\,b_s(u)$, without $h^{-r}$, for $r \le \min(D, 2)$: where
    $u < 1/2$, Horner at $x = u$ on row $s$; else at $x = 1 - u$ (exact on $[1/2, 2]$) on row
    $K-1-s$, negated for odd $r$, by $b_s(u) = b_{K-1-s}(1-u)$. Each row's coefficients are
    $k!/(k-r)!\;n_{\cdot,k}$, `S::lit` of an integer; then one division by $(K-1)!$. The choice is
    `lt` and `select`. A row with $r \ge K$ is not formed and reads 0.
  - *Value,* anchored on the control of largest weight, $m = (K-1)/2$ at odd $K$, and at even $K$
    $m = K/2 - 1$ where $u < 1/2$, else $K/2$ (the mirror's switch):
    $X = \mathrm{Exp}\big(c_m + \Sigma\big)$, $\Sigma = \beta^{(0)}_{s_1}(c_{s_1} - c_m) + \cdots$ over
    $s \ne m$ ascending, summed left to right from its first product; each difference is formed per
    sample. The weights sum to one, so this is $\sum_s b_sc_s$ with every term the size of the
    controls' spread about $c_m$, not of the controls.
  - *Derivatives* $\omega$, $\dot\omega$, $\ddot\omega$: the forward recursion above on the increments
    $d_j$, so they are the cumulative form's to the bit. The weighted sum $\sum_s\beta^{(r)}_sc_s$ cancels to a result far
    below the controls (its weights sum to zero) and is not used.
  - *Jacobians,* either side: control $m$'s is $\beta^{(0)}_m I$ for the value and
    $(h^{-r}\beta^{(r)}_m)\,I$ for $\omega$ ($r = 1$) and $\dot\omega$ ($r = 2$), $h^{-r}$ the weights'
    $h^{-1}$ and $h^{-1}h^{-1}$, multiplied last; no backward pass. The kinematics are the segment's,
    to the bit.

  On $\mathbb R^n$ the cumulative value rounds partial sums $c_0 + \sum_{j\le i}\lambda_jd_j$ as large
  as the increments, and its control Jacobian $\lambda_m - \lambda_{m+1}$ is a difference of two
  rounded weights. On `Product<SO3, R3>`, `Pair` gives the translation this kernel and the rotation
  `Cumulative`.
- **Domains.** $u$ is any finite value: outside $[0, 1]$ the polynomial extrapolates. $h^{-1}$ is
  finite and positive (`debug_assert!`). $d_j$ inherits `Log`'s domain: as the relative rotation of
  $X_{j-1}$ and $X_j$ approaches $\pi$, $d_j$ follows §3.2 and §12. $X$ is $C^{K-2}$ across a knot:
  segment $i$ at $u = 1$ and segment $i + 1$ at $u = 0$ agree in value and in derivatives up to
  order $\min(K - 2, 3)$.

## 22. The 3×3 RQ and LQ factorizations

`rq3`'s and `lq3`'s formulas ([`0117`](./decisions/0117-rq-and-lq-are-gram-schmidt-twice-on-scaled-rows.md), `docs/maths/rq3.md`). $M = UR$ with $U$ upper
triangular and $R \in \mathrm{SO}(3)$ by construction, $u_{22} \ge 0$, $u_{33} \ge 0$, and $u_{11}$ of
the sign of $\det M$: the unique such factorization wherever $m_2$ and $m_3$ are independent (RQ.1).
`valid` is $u_{11} > 0 \wedge u_{22} > 0 \wedge u_{33} > 0$ on the computed values (in exact
arithmetic $\det M > 0$); under a clear mask the factorization is returned all the same.

- **Scaling.** Each row is scaled into §17's window by its own exact power of two (`eig3`'s ladder
  on its three entries), and row $i$ of $U$ is scaled back by its own factor; $R$ is not, since
  $DM = (DU)R$ (RQ.9). A row with a non-finite entry runs on zeros.
- **Row 3.** $a_3 = m_3\cdot m_3$, $u_{33} = \sqrt{a_3}$, $r_3 = N(m_3/u_{33})$ (three divisions; not a
  product by $1/u_{33}$). Where $a_3$ is below the smallest normal: $u_{33} = 0$, $r_3 = e_3$.
- **Row 2.** $w_1 = m_2 - (m_2\cdot r_3)r_3$, $w_2 = w_1 - (w_1\cdot r_3)r_3$, $a_2 = w_2\cdot w_2$.
  The row is dependent where $a_2 < \tfrac12\,w_1\cdot w_1$ (Kahan's test, RQ.4) or $a_2$ is below
  the smallest normal: then $u_{22} = 0$ and $r_2 = N(x/\lVert x\rVert)$, $x = e_k - (r_3)_kr_3$, $k$
  the axis of $r_3$'s smallest $\lvert\text{component}\rvert$, the last of equals. Otherwise
  $u_{22} = \sqrt{a_2}$, $r_2 = N(w_2/u_{22})$.
- **Row 1.** $r_1 = N(r_2\times r_3)$; $u_{11} = m_1\cdot r_1$, $u_{12} = m_1\cdot r_2$,
  $u_{13} = m_1\cdot r_3$, $u_{23} = m_2\cdot r_3$; the strictly lower triangle is $+0$.
  $N(v) = v\,(3/2 - \lVert v\rVert^2/2)$, §17's Newton step.
- **Non-finite input** gives $(I, I, \mathrm{false})$.
- **`lq3`.** $M = LQ$ is $\mathrm{flip}$ of `rq3` of $\mathrm{flip}(M)$, $\mathrm{flip}(X) = JXJ$ with $J$
  the reversal (RQ.2), bit for bit: $l_{11} \ge 0$, $l_{22} \ge 0$, $l_{33}$ of the sign of $\det M$.
- **Exactness.** An upper triangle with a positive diagonal, $+0$ below it and no $-0$ entry,
  each row's entries within $2^{894}$ (`f64`), $2^{94}$ (`f32`) of the row's largest and $m_{22}$
  within $2^{383}$, $2^{31}$ of it, returns $(M, I)$ bit for bit; `lq3` the same for a lower
  triangle (RQ.7–RQ.9).

## 23. A frame from an axis and a hint

`SO3::from_x_axis_z_hint`'s formulas ([`0123`](./decisions/0123-a-rotation-from-an-axis-and-a-hint-reports-its-sine.md), `docs/maths/so3.md` §8).
$R = [\hat x\ \hat y\ \hat z]$ with $\hat x = x/\lVert x\rVert$, $\hat z$ the normalized
$z - (z\cdot\hat x)\hat x$ and $\hat y = \hat z\times\hat x$, for $x \ne 0$ and $\psi \in (0, \pi)$ the
angle between $x$ and $z$: $\hat x$ is exact, $z$ is a hint. $\mathrm m(v)$ is the largest
$\lvert v_i\rvert$, by `lt` and `select` (the first of equals).

- **Scaling.** $x' = x/\mathrm m(x)$, $z' = z/\mathrm m(z)$, componentwise **divisions**, not a
  reciprocal and three products: $z_i/\mathrm m(z)$ and $x_i/\mathrm m(x)$ are one real number on an
  exactly parallel pair and round alike, where $1/\mathrm m(z)$ and $1/\mathrm m(x)$ round apart. The
  safe argument is $1$ where $\mathrm m = 0$.
- **Cross.** $c = z'\times x'$, `Vector::cross`: exactly $0$ on every exactly parallel stored pair
  (SO.16(a)). Not $z\times\hat x$, which is not $0$ there, $\hat x$ being rounded.
- **Axis.** $n_x = \lVert x'\rVert$, $\hat x = x'/n_x$.
- **Hint.** $c' = c/\mathrm m(c)$, $n_c = \lVert c'\rVert$, the safe argument $1$ for $\mathrm m(c)$
  where $\mathrm m(c) = 0$.
- **Frame.** $w = \hat x\times c'$, $\hat z = w/\lVert w\rVert$, $\hat y = \hat z\times\hat x$. $c'$
  is orthogonal to $\hat x$ only to $\mathsf u/\sin\psi$ of its length; the two cross products take
  factors orthogonal to within that angle and are orthogonal to them to a few $\mathsf u$ of their
  own length, so the frame is orthonormal at every $\psi$ (SO.16(c)). $\lVert w\rVert \in [1, \sqrt3]$
  to rounding, so $c'$ need not be normalized first. Two projections, or `face_towards`'s two cross
  products, lose orthogonality as $\mathsf u/\sin\psi$.
- **Sine.** With $\mu = \mathrm m(c)\,n_c$ ($\lVert c\rVert$) and $d = z'\cdot x'$, Lagrange's identity
  $\lVert c\rVert^2 + d^2 = \lVert z'\rVert^2\lVert x'\rVert^2$ gives $\sin\psi = \mu/\operatorname{hypot}(\mu, d)$:
  with $a = \lvert d\rvert$, $r = \min(a, \mu)/\max(a, \mu)$ (by `le` and `select`; $\mu > 0$ where
  the mask is set), $\sin\psi = 1/\sqrt{1 + r^2}$ where $a \le \mu$, else $r/\sqrt{1 + r^2}$, one
  quotient of the selected numerator. Errors in $\mu$ and $d$ enter weighted by $\cos^2\psi$, the
  norms $\lVert z'\rVert$, $n_x$ not at all: $\sin\psi$ is exactly $1$ where $r^2$ rounds away
  against $1$ and never exceeds it (SO.16(e)). The quotient $\mu/(\lVert z'\rVert n_x)$ it
  replaces read $4\mathsf u$ at $\psi = \pi/2$ (three norms, a product and a quotient).
- **Rotation.** The quaternion of $F = [\hat x\ \hat y\ \hat z]$ (SO.16(d)), in two-word
  arithmetic without a fused multiply-add: `SO3::from_matrix`'s candidates
  $c_j$ and pivot $j$, to the bit; Shepperd's column $k = 4q_jq$ of $F$ (the pivot
  $1 \pm F_{00} \pm F_{11} \pm F_{22}$, three two-sums from the signed diagonal, then $1$; the other three
  entries one two-sum each of the two summands) exactly as $h + l$; $y = \tfrac12/\sqrt{c_j}$;
  $v_i = \mathrm{fl}(h_iy)$ and $t_i = (h_iy - v_i) + l_iy$, the first term exact by Dekker's
  halves; $e = 1 - \sum_i(v_i + t_i)^2$ to $\mathsf u^2$ ($v_i^2$ exactly through its halves, the four
  summed with their two-sum errors in index order, plus $2\sum v_it_i$); and
  $q_i = v_i + (t_i + v_i\,e/2)$, one Newton step on $1/\sqrt{\cdot}$, the pivot's entry put back at $j$.
  The root and the quotient wait only on $c_j$. `SO3::from_matrix` itself is unchanged; its
  quotients round the column and the scale apart and read $3\mathsf u$ on $\lvert\lVert q\rVert^2 - 1\rvert$
  and $3.7\mathsf u$ on $R(q)e_x$ for this frame.

Every norm is of a vector whose largest entry is $\pm1$, or of $\hat x\times c'$, so no square
overflows and none underflows to zero at any finite scale; the column's entries are at most $4$ in
magnitude, so its halves are exact. Square roots and divisions only: no transcendental (D16).

**The mask and the degenerate arms.** `valid` is set iff all six inputs are finite (each
$v\cdot0 \le 0$; their sum is read, which is $\pm0$ exactly when each term is), $\mathrm m(x) > 0$ and
$\mathrm m(c) > 0$. By SO.16, a clear mask on a finite $x \ne 0$ means $z$ is exactly parallel to $x$
or zero, or $\sin\psi \le (2 + \sqrt2)\mathsf u$ to first order, or a product $z'_ix'_j$ fell below
the normal range. The arm goes through `S::branch`, the clear one `#[cold]` on scalars:

- a non-finite input gives a `NaN` rotation, sine and Jacobians, never a plausible rotation;
- $x = 0$ gives the identity and $\sin\psi = 0$;
- $x \ne 0$ with $c = 0$ keeps $\hat x$ and takes $(\hat y, \hat z) = (b_1, b_2)$, `S2Chart`'s oriented
  basis at $\hat x$ (§8, $b_1\times b_2 = \hat x$), with no cancellation; $\sin\psi = 0$;
- the Jacobians of a finite input under a clear mask are zero.

**The sine is the conditioning.** $\lVert\partial R/\partial z\rVert = 1/(\lVert z\rVert\sin\psi)$
(SO.17): the frame's forward error is $\mathsf u/\sin\psi$, and a set mask at $\psi = 10^{-12}$
returns a $\hat z$ that is noise at the $10^{-4}$ level. No tolerance is typed (D5); the caller
compares $\sin\psi$ with its own bound.

**The Jacobians** (`SO3::from_x_axis_z_hint_jacobians::<Sd>`, SO.17), from the same kernel, so the
rotation, sine and mask are the value's to the bit. For the right side, $R \leftarrow R\,\mathrm{Exp}(\delta)$
with $\delta$ in the frame's own axes:

$$
\frac{\partial\delta}{\partial x} = \frac{1}{\lVert x\rVert}
\begin{bmatrix}\cot\psi\ \hat y^\top\\ -\hat z^\top\\ \hat y^\top\end{bmatrix},\qquad
\frac{\partial\delta}{\partial z} = -\frac{1}{\lVert z\rVert\sin\psi}
\begin{bmatrix}\hat y^\top\\ 0\\ 0\end{bmatrix}.
$$

The left side is $R$ times these ($\mathrm{Ad}_R = R$), formed as the outer products
$(\cot\psi\,\hat x\hat y^\top - \hat y\hat z^\top + \hat z\hat y^\top)/\lVert x\rVert$ (each entry
$(a_i\hat y_j - b_i\hat z_j) + c_i\hat y_j$ with $a = (\cot\psi/\lVert x\rVert)\hat x$,
$b = \hat y/\lVert x\rVert$, $c = \hat z/\lVert x\rVert$) and $-\hat x\hat y^\top/(\lVert z\rVert\sin\psi)$,
not as a matrix product. $\hat x, \hat y, \hat z$ are the frame's columns, and the scalars come from
the scaled quantities, with $\mu = \mathrm m(c)\,n_c$ (the sine's numerator):
$1/\lVert x\rVert = 1/(\mathrm m(x)\,n_x)$, $1/(\lVert z\rVert\sin\psi) = n_x/(\mathrm m(z)\,\mu)$,
$\cot\psi = (z'\cdot x')/\mu$. The right side's two zero rows of $\partial\delta/\partial z$ are
$\sin\psi\cdot0$: $+0$, or `NaN` on a non-finite input. Dispatched by `match Sd::IS_RIGHT`.

**Measured** (`so3_frame_tests`, 2 000 draws per $\psi$, norms in $[0.5, 2]$): the frame's
$\lVert C^\top C - I\rVert_F$ at most $9.67\mathsf u$ for $\psi$ from $10^{-12}$ to $\pi - 10^{-8}$ at
binary64 and $8.69\mathsf u$ from $10^{-6}$ to $\pi - 10^{-4}$ at binary32, $\lvert\lVert q\rVert^2 - 1\rvert$
at most $1.42$ and $1.65\mathsf u$ (SO.16(d) bounds it by $2\mathsf u$); at binary32 against the
definition in binary64, the forward error times $\sin\psi$ at most $4.14\mathsf u$ and $\sin\psi$
within $0.81\mathsf u$. Every finite scale, $10^{\pm150}$ and $(10^{-300}, 10^{300})$ at binary64,
$10^{\pm30}$ at binary32, at $\psi = 0.7$: a set mask, every output finite, within $5.03\mathsf u$ of
the unscaled pair. Against 60 digits on the stored inputs (scratch, 2 000 draws per stratum as the
generator draws them, binary64): $R(q)e_x$ within $2.62\mathsf u$ of $x$, $\lvert\lVert q\rVert^2 - 1\rvert$
at most $1.58\mathsf u$, and $\sin\psi$ within $1.96\mathsf u$ (exactly $1$ at $\psi = \pi/2$), where
`SO3::from_matrix` of the same frame and the quotient sine read $3.81$, $3.21$ and $4.00\mathsf u$, and
nalgebra's `face_towards` and `from_rotation_matrix` $4.46$ and $4.35\mathsf u$ on the first two.
The Jacobians against `Dual<S, 6>` through the value (§14): at most $12.60\mathsf u$ (binary64) and
$10.21\mathsf u$ (binary32) relative to their size $1/(\lVert v\rVert\sin\psi)$ where
$\sin\psi \ge \sqrt{\mathsf u}$; below it the two differ at second order in the frame's rounding,
$(\mathsf u/\sin\psi)^2$, and the $\sin^2\psi$-weighted figure stays at most $12.60\mathsf u$.
