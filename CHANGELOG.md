# Changelog

Format: [Keep a Changelog](https://keepachangelog.com/en/1.1.0/). Released
entries live in [`docs/changelog/`](./docs/changelog/).

**`0.0.x` is not ordinary semver.** Every release may break every other. What is implemented is
defined by the status tables in `docs/`; they win over this file.

## [Unreleased]

### Performance

- **Spline Jacobians skip the products by `T_{K−1} = I` and `C_{K−1} = 0`** (`NUMERICS.md` §21),
  seven of about seventeen products per increment at `D = 2`. Callgrind instructions per sample:
  SO(3) and `Product<SO3, R3>` Jacobians −5 to −12% (`kin2` K = 6: −9.5%), SE(3) −4 to −9%.
  Values are those of the products, up to the sign of a zero entry; every determinism digest is
  unchanged.

### Added

- **A spline kernel per group**
  ([`0125`](docs/decisions/0125-a-spline-s-kernel-is-chosen-per-group.md)): `helicoid_spline::SplineGroup` names a group's evaluation, `Kernel` (sealed), `Cumulative`, `Linear` and `Pair`. `Product<A, B>`'s spline is its factors' splines side by side, bit for bit. **API break:** `Segment`, `JacSegment` and their methods take `G: SplineGroup` (every `helicoid` group implements it; a group defined elsewhere adds `impl SplineGroup for G { type Kernel = Cumulative; }`).
- `ProductJac::{from_blocks, blocks}` (`0125`): each block is the factor's own `Jac`.

### Changed

- **On Rⁿ the spline is the weighted sum of its controls** (`0125`, `Linear`). `Rn`'s segment holds
  the controls and their differences; the value is `c_m + Σ_{s≠m} b_s (c_s − c_m)` anchored on the
  control of largest weight, and control `m`'s Jacobian is the basis `h⁻ʳ b⁽ʳ⁾_m I`, Horner on exact
  integers mirrored at `1 − u` from `u = 1/2`, with no backward pass. The cumulative form subtracted
  two rounded weights there, which lost the deep tier's domination bar to basalt-headers on
  `rn_spline_{value,vel}_jac` (`u:0`, `u:half`). Committed tier, worst stratum before → after:
  `rn_spline_value_jac` 2.01 → 0.65 `u`, `rn_spline_vel_jac` 2.04 → 1.03, `rn_spline_acc_jac`
  3.04 → 1.80, `rn_spline_value` 3.07 → 0.92; over 4 000 draws per stratum the value reads at most
  2.78 `u` where basalt reads 3.18 (was 6.36 on `inc:large`). Velocity, acceleration and jerk keep
  their bits, as does every other group. `Product<SO3, R3>`'s translation now takes the same
  evaluation, bit for bit a bare `R3`'s. **API break:** `Weights` gains the public fields `u` and
  `inv_h`, the arguments it was formed at, so a struct literal needs them.

## [0.0.16] - 2026-12-16

The surface-cleanup release. Core traits move to associated types and `LieGroup: Manifold` (`0128`); `LieGroup::inv_mul` becomes `between` with `mul_inv`, `SO3` acts through `Mul<Vec3>`, and spline Jacobians are fused and side-aware (`0129`). **API break:** most generic signatures lose their scalar parameter, and `inv_mul`/`inv_mul_jacobians` are gone. The rest is internal: shared oracle and runner harnesses, a modular `xtask`, a trimmed doc set, and a `helicoid` crate boundary without a direct `libm` dependency.

### Changed

- **Associated types on the core traits**
  ([`0128`](docs/decisions/0128-associated-trait-types-and-manifold-supertrait.md)): `Scalar`, `Tangent`, `Jac`, `Point` and `Chart` are associated types of `Tangent`, `Jac`, `Chart`, `Manifold`, `LieGroup` and `Se3Chart`; `Blend<S>` stays parameterized. `LieGroup: Manifold`, so a group has one `Manifold` impl. The redundant `S` parameter is dropped from `Gaussian`, `Whitener`, `Segment`, `JacSegment`, `Kinematics` and `ControlJacobians`.
- **`LieGroup::between`, `between_jacobians` and `mul_inv`**
  ([`0129`](docs/decisions/0129-between-uniform-actions-and-fused-spline-jacobians.md)): replace `inv_mul` and `inv_mul_jacobians`; `between(a, b)` is `a⁻¹ b`. The inherent `SEn3`/`Sim3` `inv_mul` and `mul_inv` are removed.
- **`SO3` action** is `Mul<Vec3>` like `SE3` and `Sim3`, in place of the public `act`.
- **Spline Jacobians** are fused (one coefficient pass for `jr_inv` and `jl_inv`) and side-aware, with a smaller `Right` stack footprint.

### Added

- `ProductChart<CA, CB>`, and `Product<A, B>: Manifold` for any same-scalar pair of manifolds; `Blend` for `Gaussian`, `Whitener`, chart values and spline types; `Debug` on `JacSegment`.

### Internal

- `helicoid` drops its direct `libm` dependency; `docs.rs` builds with `features = []`; `chol` solves assert via `S::zero().lt(..)`.
- Shared `runners/common` crate and `docker/oracles/common` C++ harness; `xtask` shipped dispatch modularized; `helicoid-linalg` helpers deduplicated.
- Docs: phase specs slimmed, ADR statuses promoted, new `[book]`, `[twins]` and `[drafts]` lints.


## Released versions

Frozen history, newest first, in [`docs/changelog/`](./docs/changelog/); leave it
out of searches and sweeps.

- [`0.0.15`](./docs/changelog/0.0.15.md) — 2026-12-16 (`chordal_mean`, `from_x_axis_z_hint`, `inv_mul`)
- [`0.0.14`](./docs/changelog/0.0.14.md) — 2026-12-04 (the spline jerk release)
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
[0.0.14]: https://github.com/NoeFontana/helicoid/releases/tag/v0.0.14
[0.0.15]: https://github.com/NoeFontana/helicoid/releases/tag/v0.0.15
[0.0.16]: https://github.com/NoeFontana/helicoid/releases/tag/v0.0.16
