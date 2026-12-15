# 0125: On a vector space the spline is the weighted sum of its controls

**Status:** ready
**Owner:** @NoeFontana
**Implementation:** (filled in as work lands)

> Amends [`0114`](./0114-a-spline-evaluates-the-window-it-is-handed.md) decisions 2 and 4
> (`Weights` keeps `u` and `h⁻¹`; on a vector space the value and the control Jacobians leave the
> cumulative form) and [`0115`](./0115-the-spline-tables-are-exact-integers.md) (a basis table).

## Context

`cargo xtask envelope --deep` fails domination against basalt-headers
([`0116`](./0116-the-spline-is-measured-before-it-ships.md) decision 4) on two ids, binary64, where
basalt answers (integer nanoseconds: `u:0`, `u:half`), paired swap test `p ≤ 2.4 × 10⁻⁴`:

| Id | Stratum | `helicoid` | basalt |
|---|---|---|---|
| `rn_spline_value_jac` | `u:0` / `u:half` | 0.75 / 1.01 `u` | 0.41 / 0.69 |
| `rn_spline_vel_jac` | `u:0` / `u:half` | 0.47 / 0.94 | 0.24 / 0.75 |
| `rn_spline_acc_jac` | `u:0` | 0.43 | 0.23 (not resolved) |

**The Jacobians: a cancellation.** On Rⁿ every adjoint and Jacobian is the identity, so
`NUMERICS.md` §21's per-control sum reads control `m`'s `k I` as `λ_m − λ_{m+1}` (`λ̇_m − λ̇_{m+1}`,
`λ̈_m − λ̈_{m+1}`), a difference of two separately rounded cumulative weights. The answer is the
non-cumulative basis `b_m(u) = Σ_k n_{m,k} u^k / (K−1)!`, whose integer numerators `order.rs`
already forms.

**The value: the form.** Large samples (4 000 draws per stratum, the generator's own draw code on
fresh seeds, exact rational references, basalt run in its image, the harness's metric) find one
more real loss: `rn_spline_value` `inc:large`, `helicoid` max 6.36 / mean 0.98 `u` against
basalt's 3.18 / 0.79, swap test `p < 0.0005` (the deep tier's 64 draws read it at `p = 0.25`).
Exact `λ` and exact `d_j` still read 5.6–6.0: the cumulative sum `c_0 + Σ λ_j d_j` rounds partial
sums as large as the increments, which on that stratum are far larger than the point. Basalt's
form, `Σ_s b_s c_s`, reads 2.59 / 0.73 in the same harness.

**Evaluating the basis.** Horner on `n_{m,·}` at `u`, then one division, is correctly rounded where
the numerator is exact (`u = 0`, `u = 1/2`). Near `u = 1` it is not: the rows' coefficients
alternate and grow. The uniform basis is mirror-symmetric, `b_m(u) = b_{K−1−m}(1 − u)`
(`docs/maths/splines.md` BS.10(a)), and `1 − u` is exact on `[1/2, 2]`, so Horner at `1 − u` on
the mirrored row keeps the argument at most `1/2` on the segment. On 10⁵ `u` per `(K, r)`, against
exact rationals, `‖k − b⁽ʳ⁾‖₂ / max(‖b⁽ʳ⁾‖₂, 1)` in `u`:

| `K`, row | `λ` difference (before) max / mean | basis at `u` | mirrored basis |
|---|---|---|---|
| 4, `b` | 3.97 / 0.86 | 1.41 / 0.43 | 1.11 / 0.38 |
| 4, `b̈` | 2.44 / 0.74 | 1.93 / 0.76 | 1.80 / 0.61 |
| 5, `b̈` | 5.06 / 0.89 | 3.77 / 0.89 | 1.72 / 0.65 |
| 6, `b̈` | 3.64 / 0.88 | 3.98 / 0.91 | 2.07 / 0.60 |

Mirrored, every `(K, r)` is at most 2.07 `u` (binary32 within 0.16 of these in its own `u`), and at
`u = 0` and `u = 1/2` it is the exact value rounded once.

## Decision

1. **`LieGroup::VECTOR_SPACE`,** a defaulted associated `const bool`, `false`. Where it is set, the
   group is `(Rⁿ, +)` in its coordinates and every map is its coordinate form **bit for bit**:
   `exp`, `log` the identity on the components, `compose` their sum, `inverse` their negation,
   `adjoint`, `jr`, `jl`, `jr_inv`, `jl_inv` the identity Jacobian and `ad` the zero one. `Rn` sets
   it; `Product<A, B>` sets `A::VECTOR_SPACE && B::VECTOR_SPACE`. Abelian is not enough: a group
   whose `log` wraps does not interpolate by a weighted sum of logarithms. Tests assert the
   identities bit for bit on `Rn` and `Product<Rn, Rn>` at both precisions, and `false` on every
   other group. A defaulted const breaks no implementation.
2. **`Weights` keeps its arguments:** `pub u: S`, `pub inv_h: S`, set by `Weights::at`. A struct
   literal must now name them: an **API break**, as `0120`'s `dddot` was, which `0.0.x` permits.
3. **A basis table,** `Tables::BASIS[r]`, `r = 0, 1, 2`: `k!/(k−r)! n_{s,k}`, asserted below `2²⁴`
   with the others (largest 360, at `K = 6`, `r = 2`). The basis rows, formed only on a vector space: where
   `u < 1/2`, Horner at `x = u` on row `s`; else at `x = 1 − u` on row `K − 1 − s`, negated for odd
   `r`; one division by `(K−1)!`; the choice by `lt` and `select`.
4. **On a vector space** (a `const` branch, folded at compile time):
   - `Segment::new` stores `c_s = Log(X_s)` in the increments' slots; the struct is unchanged.
   - **The value** is anchored on the control of largest weight `m` (`(K−1)/2` at odd `K`; at even
     `K`, `K/2 − 1` below `u = 1/2` and `K/2` from it on, BS.10(b)):
     `Exp(c_m + Σ_{s≠m} b_s (c_s − c_m))`, ascending `s`, summed from its first product, each
     difference formed per sample. The weights sum to one, so every term is the size of the
     controls' spread about `c_m`.
   - **The derivatives** run §21's recursion on `d_j = c_j − c_{j−1}`, formed per sample (`Rn`'s
     `rminus` operation): `ω`, `ω̇`, `ω̈` keep their bits.
   - **The control Jacobians** are `b⁽ʳ⁾_m I` with `h⁻ʳ` multiplied last, on either side (every
     `Ad` is `I`), with no backward pass. `JacSegment::new` forms no `J⁻¹` and no adjoint there.
   - Every other group, `Product<SO3, R3>` included, keeps today's code and bits.
5. **The seeded subject** follows decision 4 on Rⁿ (`0116` decision 5): its value is the anchored
   sum and its Jacobian the mirrored basis, from its own numerators. A new planted defect,
   `seeded:spline-cumulative-for-basis` (the cumulative weights in place of the basis, in the value
   and the Jacobians), is caught by `just conformance --self-test`, as every earlier one still is.
6. **Tests.** `rn_is_the_anchored_sum_and_the_basis_bitwise` (and `_on_a_grid`): every `K`,
   `D = 0..3`, both precisions, `u` on a `2⁻¹⁰` grid over `[−1/4, 5/4]` and drawn, value,
   derivatives and Jacobians recomputed independently to the bit; `Σ_m b_m = 1`, `Σ ḃ = Σ b̈ = 0`
   within twice the worst of 40 000 draws. `a_product_of_vector_spaces_is_its_factors_bitwise`.
   `a_product_equals_its_rotation_bitwise_and_its_translation_closely` replaces the bitwise
   `Product<SO3, R3>` test: its translation runs the cumulative form while a bare `R3` runs the
   vector-space one. The twins are unchanged; `spline_jacobians_matches_reference` reads each row
   relative to `h⁻ʳ`, at twice the worst of 20 000 draws.

## Rationale

Three alternatives were built and measured; each lost.

- **The basis split on every group** (control `m`'s value Jacobian
  `λ_m U_m − λ_{m+1} V_m` formed as `b_m U_m + λ_{m+1}(U_m − V_m)`, and likewise the `λ̇`, `λ̈`
  parts, with `U`, `V`, `W = T_m J_r⁻¹(d_m)`, `Z = T_{m+1} J_l⁻¹(d_{m+1})`). It is exact on Rⁿ
  and checked at 60 digits against §21 (`1.0 × 10⁻⁵⁹`). On SO(3), 2 000 draws per stratum, it
  lowers the means (velocity 10–35 %, `u:1-ulp` acceleration 44 %, `inc:tiny` value 60 %) but on
  `inc:large` and `inc:near-pi` the maxima rise 5–12 % (value 14.2 → 15.2, acceleration
  7.85 → 8.22), and it costs SO(3) +4–27 %, Rⁿ +20–53 % (two Jacobian products per increment).
  No dominance gain on SO(3) for the cost, and Rⁿ paid to compute exactly what it can read.
- **The plain weighted sum** `Σ_s b⁽ʳ⁾_s c_s` for the value and every derivative. For a derivative
  the weights sum to zero, so terms the size of the controls cancel to a small result: committed
  tier `rn_spline_acc` `inc:generic` 0.49 → 4.43, `rn_spline_jerk` 0.10 → 2.45, `rn_spline_vel`
  `u:half` 0.02 → 0.46; at 4 000 draws, acceleration `inc:generic` 1.69 → 5.89 and `inc:large`
  7.45 → 16.95 (basalt, which evaluates this form: 4.56 and 15.49). Its value is basalt's form
  (bit for bit at `u = 0`) and reads 2.59 on `inc:large`.
- **The anchored sum for the derivatives too.** At 4 000 draws it beats basalt everywhere but
  raises maxima against the cumulative recursion: acceleration `inc:large` 7.45 → 8.48, velocity
  `inc:generic` 1.21 → 1.33, `u:half` 0.96 → 1.22. The recursion's derivatives already beat basalt
  by wide margins, so their bits stay.
- **The basis at `u` without the mirror** resolves `u:0` and `u:half` but is no better than the
  cumulative difference on `b̈` and moved committed strata up (`rn_spline_vel_jac` `u:1-ulp`
  0.73 → 1.74).
- **`b` formed by `Weights::at`** would charge every value-only caller on every group `K` Horner
  passes per row; two scalars cost nothing.

## Consequences

- **Measured, committed tier** (`just conformance`, per-stratum maxima in `u`, before → after; the
  rest of the 108 rows within a stratum's ±1 `u` noise at 12 records):

  | Id | binary64 worst stratum | binary32 worst stratum |
  |---|---|---|
  | `rn_spline_value` | 1.61 → 0.90 | 3.07 → 0.92 |
  | `rn_spline_value_jac` | 2.01 → 0.62 | 1.96 → 0.65 |
  | `rn_spline_vel_jac` | 1.84 → 0.80 | 2.04 → 1.03 |
  | `rn_spline_acc_jac` | 3.04 → 1.14 | 3.04 → 1.80 |

  Five 12-record strata read higher, all ≤ 1.80 `u` (`rn_spline_acc_jac` `inc:large@f32`
  0.97 → 1.80, `h:1e-3` 0.65 → 1.01; `rn_spline_vel_jac` `inc:generic@f32` 0.55 → 0.81,
  `inc:large@f32` 0.95 → 1.03; `rn_spline_acc_jac` `inc:mixed@f32` 0.78 → 0.81), against the
  mirrored basis's 10⁵-draw bound of 2.07.
- **Against basalt, 4 000 draws per stratum** (max / mean `u`, `helicoid` then basalt): value
  `u:0` 1.01 / 0.30 vs 2.24 / 0.52, `u:half` 1.09 / 0.37 vs 2.91 / 0.66, `inc:generic` 1.23 / 0.36
  vs 2.75 / 0.72, `inc:large` 2.32 / 0.53 vs 3.18 / 0.79, `inc:mixed` 2.78 / 0.46 vs 2.96 / 0.76,
  `h:1e±3` ≤ 1.29 vs ≥ 3.08. Velocity and acceleration (unchanged) beat basalt's maxima on every
  stratum but velocity `u:0` (1.51 vs 0.96, swap `p = 0.50`, means 0.057 vs 0.141). The Jacobians
  are `u ≤ 0.24` at `u:0` and `u:half`, the basis rounded once.
- `just determinism`: `rn_spline_value` and the three `rn_spline_*_jac` digests move at both
  precisions; every other digest, `rn_spline_{vel,acc,jerk}` and every `so3`/`se3` spline id
  included, is byte-identical to the base commit's.
- **Cost** (minimum of 3 × 300 batches, one pinned core, a loaded shared host, ns per call,
  `Weights::at` included): Rⁿ `value` `K = 4` 4.4 → 8.3, `K = 6` 11.2 → 14.3; `kinematics::<2>`
  10.0 → 10.1, 25.3 → 26.0; `kinematics_jacobians::<Right, 2>` 28.7 → 37.8, 42.9 → 70.4; SO(3)
  rows unchanged (0.94–1.05×). The Rⁿ value and Jacobian pay the basis rows' Horner passes beside
  the `λ` rows `Weights::at` already formed. Replacing the divisions by a reciprocal product saves
  under 10 % of it, so it is not division-bound; see *Further work*.
- `NUMERICS.md` §21 states the vector-space branch and its operation order, §14 the twin row;
  `API.md` names the const and the fields; `docs/maths/splines.md` gains BS.10.

## Implementation plan

1. This record, `NUMERICS.md` §21 and §14, `API.md`, BS.10. Verified by `just lint`.
2. `LieGroup::VECTOR_SPACE` (`Rn`, `Product`) and its tests. Verified by `just test`.
3. `Weights`, `Tables::BASIS`, the vector-space `Segment` and `JacSegment`, the seeded subject,
   tests and the changelog. Verified by decision 6's tests, `just test`, `just conformance` at
   both precisions, `just conformance --self-test`, `just determinism`, and the basalt envelope.

## Open questions

None.

## Further work

- **Per-factor dispatch on a `Product`,** so `Product<SO3, R3>`'s translation takes this branch.
- **The Rⁿ cost:** a vector space reads none of the `λ` rows `Weights::at` forms; a
  vector-space-aware constructor, or the value's divisions folded into one per component, would
  return the value to its old cost.
- **SO(3) value against basalt:** at 4 000 draws the value's mean is about 10 % above basalt's
  (1.49 vs 1.36 `u`; maxima not significant). `helicoid` never renormalizes the product chain,
  where every Sophus product does; one renormalization at the end reads 1.22 / 4.47 against
  basalt's 1.38 / 4.79. It needs a provided `LieGroup::renormalize`.
- **SO(3) velocity and acceleration means** are 5–9 % above basalt's on `inc:tiny`, `u:0` and
  `inc:generic` (maxima not significant); not yet traced.
- **Rⁿ velocity at `u:0`:** maximum 1.51 against basalt's 0.96 at 4 000 draws (not significant).
