# Changelog

Format: [Keep a Changelog](https://keepachangelog.com/en/1.1.0/). Released
entries live in [`docs/changelog/`](./docs/changelog/).

**`0.0.x` is not ordinary semver.** Every release may break every other. What is implemented is
defined by the status tables in `docs/`; they win over this file.

## [Unreleased]

### Added

- **`so3::chordal_mean`**
  ([`0122`](docs/decisions/0122-the-chordal-mean-returns-the-polar-eigenvalues.md)): the weighted
  chordal L2 mean of `(SO3, weight)` samples from any iterator, summed in its order, and `λ`, the
  eigenvalues of the symmetric polar factor of `M/W` ascending: `λ₁ + λ₂ ∈ [0, 2]` is the
  projection's conditioning with `det M`'s sign, `0` where the mean is not unique (three half
  turns read `(−1, 1, 1)/3`). The composition of `SO3::to_matrix`, `nearest_rotation`,
  `SO3::from_matrix` and `eig3_values`, which is its twin `reference::chordal_mean` to the bit at
  every scalar. No threshold, no allocation; a dispersion is a second pass, never `λ`. On the
  corpus id it reads at most 6.83 `u` (`f64`) and 8.06 (`f32`) where nalgebra's `mean_of` reads
  14.3 and 12.3. Bench rows `so3/chordal_mean_64`.
- **`SO3::from_x_axis_z_hint`**
  ([`0123`](docs/decisions/0123-a-rotation-from-an-axis-and-a-hint-reports-its-sine.md)): the
  rotation `R = [x̂ ŷ ẑ]` of a frame whose `x` axis is along `x` exactly and whose `z` axis is the
  hint `z` made orthogonal to it, with `sin ψ`, the angle between them, as its conditioning and a
  mask. Three cross products keep the frame orthonormal at every `ψ` (measured at most 9.67 `u`
  from `ψ = 1e-12` at `f64`, 8.69 `u` at `f32`), and division by each input's largest entry reaches every finite scale.
  The quaternion is Shepperd's column of the frame in two-word arithmetic, normalized and rounded
  once: unit to 2 `u` (measured 1.58), `R e_x` within 2.62 `u` of `x`. `sin ψ` is
  `‖c‖/hypot(‖c‖, z'·x')`, within about 2 `u`, exactly 1 at `ψ = π/2` and never above it. The mask is
  clear on every exactly parallel input (and otherwise only within (2 + √2) `u` of one); a zero axis gives the identity, a hint parallel to the axis
  keeps the axis, and a non-finite input gives `NaN`. No tolerance is applied: the caller compares
  `sin ψ` with its own bound.
- **`SO3::from_x_axis_z_hint_jacobians::<Sd>`**
  ([`0123`](docs/decisions/0123-a-rotation-from-an-axis-and-a-hint-reports-its-sine.md)): the same
  rotation, sine and mask to the bit, with `∂δ/∂x` and `∂δ/∂z` on either side in closed form:
  rank one in the hint, `1/(‖z‖ sin ψ)` its size, zero under a clear mask on finite input and `NaN`
  on a non-finite one. Checked against `Dual` differentiation of the value at both precisions.
- **`LieGroup::inv_mul` and `LieGroup::inv_mul_jacobians::<Sd>`**
  ([`0124`](docs/decisions/0124-a-joint-law-s-operations-form-their-own-jacobians.md)):
  `base⁻¹ · self` and its two Jacobians, `NUMERICS.md` §2.3's new `X⁻¹Y` row — right
  `(I, −Ad_{F⁻¹})`, left `(Ad_{base⁻¹}, −Ad_{base⁻¹})`, each adjoint of a computed group element.
  Provided methods: `SEn3` and `Sim3` override `inv_mul` with their inherent body, to the bit, so a
  generic caller now reaches the subtraction-first form; `Product` overrides both with its factors'.
  An outside implementor gets the defaults. No existing body changes.
- **A joint law's operations, `Gaussian::{between, compose, inverse}`**
  ([`0124`](docs/decisions/0124-a-joint-law-s-operations-form-their-own-jacobians.md)): on
  `Gaussian<S, Product<G, G>, Sd, 2D>`, built by `Gaussian::new(Product::from_parts(a, b), cov)`
  with `Σ_ab = E[ξ_a ξ_bᵀ]` above the diagonal, `between::<D>()` is the law of `a⁻¹ b` (mean
  `b.inv_mul(&a)`) and `compose::<D>()` that of `a b`, first order, on the joint's side. They take
  no Jacobian: the side is read from the law, so the left pair cannot meet a right law. Two kernels
  (`NUMERICS.md` §2.3) and no dense Jacobian; componentwise within `γ₂₄ |J||Σ||J|ᵀ` of the new
  twins `reference::gaussian_{between, compose}`. A strongly correlated joint cancels in the stored
  `Σ` (about one digit left at `f32` on a rigid camera pair): hold it at `f64`. `inverse` is exact
  and changes the side, `Right` → `Left` and back, the covariance copied bit for bit. Bench rows
  `gaussian/{between,compose}_se3/{right,left}`.
- **`LieGroup::VECTOR_SPACE`**
  ([`0125`](docs/decisions/0125-on-a-vector-space-the-spline-is-the-weighted-sum-of-its-controls.md)):
  a defaulted `const bool`, `false`. `Rn` sets it, and `Product` where both factors do: the group is
  `(Rⁿ, +)` in its coordinates and every map is its coordinate form bit for bit, so a consumer may
  evaluate the vector-space formula a chain of group operations equals. A defaulted associated
  const: no implementation needs a change.

### Changed

- **On a vector space the spline is the weighted sum of its controls**
  ([`0125`](docs/decisions/0125-on-a-vector-space-the-spline-is-the-weighted-sum-of-its-controls.md)).
  On `Rn` (and a `Product` of vector spaces) `Segment` holds the controls, the value is
  `c_m + Σ_{s≠m} b_s (c_s − c_m)` anchored on the control of largest weight, and control `m`'s
  Jacobian is the basis `h⁻ʳ b⁽ʳ⁾_m I`, Horner on exact integers mirrored at `1 − u` from `u = 1/2`,
  with no backward pass. The cumulative form subtracted two rounded weights there, which lost the
  deep tier's domination bar to basalt-headers on `rn_spline_{value,vel}_jac` (`u:0`, `u:half`).
  Committed tier, worst stratum before → after: `rn_spline_value_jac` 2.01 → 0.65 `u`,
  `rn_spline_vel_jac` 2.04 → 1.03, `rn_spline_acc_jac` 3.04 → 1.80, `rn_spline_value` 3.07 → 0.92;
  over 4 000 draws per stratum the value reads at most 2.78 `u` where basalt reads 3.18 (was 6.36 on
  `inc:large`). Velocity, acceleration and jerk keep their bits (the recursion on `c_j − c_{j−1}`),
  and so does every non-vector group, `Product<SO3, R3>` included. **API break:** `Weights` gains
  the public fields `u` and `inv_h`, the arguments it was formed at, so a struct literal needs them.
- **`Quat::renormalize`** (and `SO3`, `SEn3`, `Sim3::renormalize`, which delegate to it)
  ([`0127`](docs/decisions/0127-renormalize-forms-eta-exactly-and-steps-to-second-order.md)): the
  second-order step `q − q h`, `h = η (1/2 − 3η/8)`, replaces the first-order Newton step
  `q (3 − ‖q‖²)/2`. `η = ‖q‖² − 1` is formed exactly, from a split of each component on a fixed
  grid. Inside the drift band the result is `q/‖q‖` correctly rounded but for near-ties: on the
  corpus id `quat_renormalize` it reads at most 0.715 `u` (`f64`) and 0.725 (`f32`), where it read
  2.05 and 1.75. Over 5000 draws per stratum it is the correctly rounded floor, at most 0.86 `u`,
  where nalgebra's `renormalize_fast` reads up to 2.64 (`f64`) and 2.01 (`f32`).
  The step is a normalization for `|η| ≤ 2^-17.44` (`f64`) or `2^-7.77` (`f32`), not `2^-26.29`
  and `2^-11.79`. It never zeroes or reverses `q` (it returned zero at `‖q‖² = 3`); repeated steps
  converge from every `‖q‖²` in `(0, 7/3)` and grow `q` beyond. A NaN or infinite component now
  gives NaN in every component. It costs more: +36–39% in a loop that composes and renormalizes
  every step, +38–59% in independent batches. New twin `reference::renormalize`.
  `S2::renormalize` keeps the first-order step.

### Fixed

- **`nearest_rotation` of a rank-one matrix of equal magnitudes is a rotation, not `NaN`.**
  `svd3`'s second left singular vector on `±J`, the matrix of ones up to the signs of its rows and
  columns, was the projections' rounding along `u₁`, so `U` had a zero third column and
  `nearest_rotation`'s polish divided by its determinant. A residual within 45° of `u₁` now counts
  as null, as one below the smallest normal does (`NUMERICS.md` §18). Every other output keeps its
  bits: no `svd3` or `nearest_rotation` corpus digest moves.

### Instrument

Not shipped in the crates.
- **The corpus id `so3_chordal_mean`**
  ([`0122`](docs/decisions/0122-the-chordal-mean-returns-the-polar-eigenvalues.md)): the weighted
  chordal mean and the eigenvalues of its polar factor over `W`, against `mp.svd_r` of the exact
  sum of the stored samples, over `spread:*`, `n:*`, `gap:1e-6`, `gap:0`, `det:neg`, `w:graded`
  and `qsign` with `@f32` twins (336 records, 0.66 MB). `Rule::Chordal` is `0102`'s
  nearest-rotation metric on `R(q̂)`, weighted from the reference's `λ`, and `λ`'s forward error.
  nalgebra's `UnitQuaternion::mean_of` answers the equal-weight records, read back from the
  component order its 0.35.0 returns. Two seeded defects, the conditioning without `d` and the
  summed quaternions, caught on `det:neg` and `qsign` at both precisions.
- **The corpus ids `so3_from_x_z` and `so3_from_x_z_jac`**
  ([`0123`](docs/decisions/0123-a-rotation-from-an-axis-and-a-hint-reports-its-sine.md)): the
  frame of an exact axis and a hint, its sine, its mask and its Jacobians on both sides, against
  the definition on the stored inputs at 120 digits (the mask in rationals, the Jacobians SO.17's,
  cross-checked by `mp.diff`), over `psi:*`, `scale:*`, `exact:*` and `nonfinite` with `@f32`
  strata (720 records, 0.59 MB). `nonfinite` holds the corpus's first non-finite inputs, spelled
  `nan`, `inf` and `-inf` as `float.hex` spells them, and expects a non-finite answer.
  `Rule::Frame` weighs the quaternion's direction by the reference `sin ψ` and adds the exact axis
  `R(q̂) e_x`, unweighted, and the quaternion's norm; `Rule::FrameJac` weighs each block by
  `sin²ψ` in its units. nalgebra's `Rotation3::face_towards`, relabelled, answers the value: it
  loses `1/sin ψ` (6.3·10¹⁰ `u` at `ψ = 1e-12`) where helicoid reads at most 1.94. Three seeded
  defects, the left-handed frame, the single projection and `c = z × x̂`, caught at both
  precisions.

## [0.0.14] - 2026-12-04

The spline jerk release. `helicoid-spline` evaluates the third derivative, `ω̈` (on Rⁿ `p⃛`), as a value in the same pass as the velocity and acceleration, with no jerk Jacobian (`0120`). **API break:** `Weights` and `Kinematics` each gain a public field. Every existing output keeps its bits, except one `NaN` that becomes `+0` (below).

### Added

- **The spline's third derivative**
  ([`0120`](docs/decisions/0120-the-spline-owes-a-third-derivative.md)): `Weights<S, K, 3>` with
  `dddot` (`λ⃛`, `+0` below `K = 4`), and `Kinematics::jerk`, `ω̈` (on Rⁿ `p⃛`), from
  `Segment::kinematics::<3>`. `JacSegment::kinematics_jacobians::<_, 3>` forms the jerk as a value
  in the same pass, and its Jacobians are the `D = 2` ones to the bit; there is no jerk Jacobian.
  One recursion step on what `D = 2` already forms: one `R_j`, one `ad(d_j)` bracket. **API
  break:** `Weights` and `Kinematics` each gain a public field, so a struct literal of either needs
  it. Every existing output keeps its bits but one `NaN` (*Fixed*).

### Fixed

- **`Weights<S, 2, D>::ddot` is `+0` where `inv_h²` overflows**, as at any `inv_h`
  ([`0120`](docs/decisions/0120-the-spline-owes-a-third-derivative.md)). At `K = 2` the second
  derivative's row is zero, and it is no longer multiplied by `inv_h²`: `inf · 0` gave `NaN` there.

### Instrument

Not shipped in the crates.
- **The corpus ids `{so3,rn,se3}_spline_jerk`**
  ([`0120`](docs/decisions/0120-the-spline-owes-a-third-derivative.md)): the third derivative,
  scaled by `h³`, on `0116`'s strata, with two seeded defects (the jerk's factor 2, `λ⃛`'s `h⁻³`).

## Released versions

Frozen history, newest first, in [`docs/changelog/`](./docs/changelog/); leave it
out of searches and sweeps.

- [`0.0.13`](./docs/changelog/0.0.13.md) — 2026-11-19 (`eig_sym` to `N = 64`)
- [`0.0.12`](./docs/changelog/0.0.12.md) — 2026-11-18 (the fused preintegration step `exp_gamma_apply`)
- [`0.0.11`](./docs/changelog/0.0.11.md) — 2026-11-15 (the triangular factorizations `rq3` and `lq3`)
- [`0.0.10`](./docs/changelog/0.0.10.md) — 2026-11-13 (the continuous-time spline, `helicoid-spline`)
- [`0.0.9`](./docs/changelog/0.0.9.md) — 2026-10-29 (general symmetric eigensolver `eig_sym`)
- [`0.0.8`](./docs/changelog/0.0.8.md) — 2026-10-24 (the portable `atan2`, `eig3_values`)
- [`0.0.7`](./docs/changelog/0.0.7.md) — 2026-10-22 (`nearest_rotation`, `inv_act` and its Jacobians)
- [`0.0.6`](./docs/changelog/0.0.6.md) — 2026-10-19 (`svd3` in the signed convention)
- [`0.0.5`](./docs/changelog/0.0.5.md) — 2026-10-16 (closed-form SE_N(3) Jacobians, `Exp` near `π`, the deep tier)
- [`0.0.4`](./docs/changelog/0.0.4.md) — 2026-10-14 (`from_matrix` on the unit sphere, `round_from_f64`, `just determinism`)
- [`0.0.3`](./docs/changelog/0.0.3.md) — 2026-10-13 (Phase 5, `eig3` as Jacobi, three C++ oracles)
- [`0.0.2`](./docs/changelog/0.0.2.md) — 2026-10-09 (the carried path and a faster geodesic)
- [`0.0.1`](./docs/changelog/0.0.1.md) — 2026-10-08 (first release)

[0.0.1]: https://github.com/NoeFontana/helicoid/releases/tag/v0.0.1
[0.0.2]: https://github.com/NoeFontana/helicoid/releases/tag/v0.0.2
[0.0.3]: https://github.com/NoeFontana/helicoid/releases/tag/v0.0.3
[0.0.4]: https://github.com/NoeFontana/helicoid/releases/tag/v0.0.4
[0.0.5]: https://github.com/NoeFontana/helicoid/releases/tag/v0.0.5
[0.0.6]: https://github.com/NoeFontana/helicoid/releases/tag/v0.0.6
[0.0.7]: https://github.com/NoeFontana/helicoid/releases/tag/v0.0.7
[0.0.8]: https://github.com/NoeFontana/helicoid/releases/tag/v0.0.8
[0.0.9]: https://github.com/NoeFontana/helicoid/releases/tag/v0.0.9
[0.0.10]: https://github.com/NoeFontana/helicoid/releases/tag/v0.0.10
[0.0.11]: https://github.com/NoeFontana/helicoid/releases/tag/v0.0.11
[0.0.12]: https://github.com/NoeFontana/helicoid/releases/tag/v0.0.12
[0.0.13]: https://github.com/NoeFontana/helicoid/releases/tag/v0.0.13
