# 0120: The spline owes a third derivative

**Status:** ready
**Owner:** @NoeFontana

> Amends [`0113`](./0113-phase-7-opens-for-a-calibration-consumer.md) (*Derivatives*),
> [`0114`](./0114-a-spline-evaluates-the-window-it-is-handed.md) decision 2 (`D`),
> [`0115`](./0115-the-spline-tables-are-exact-integers.md) (the rows) and
> [`0116`](./0116-the-spline-is-measured-before-it-ships.md) decisions 1, 4, 5 and 6.

## Context

`0113` answered *Derivatives* with "value, velocity and acceleration … No third derivative", and
`PHASE7.md` §3 keeps third derivatives gated by
[`0011`](./0011-continuous-time-waits-for-a-consumer.md) until a consumer asks. The calibration
consumer of `0113` now asks. Its records are private, so this record states the need itself.

The consumer estimates a time offset `t_ga`. Its residual reads the trajectory's kinematics up to
`D = 2` at `t − t_ga`, with their control Jacobians. The residual's `t_ga` column is minus the
residual's time derivative, which reads the third derivative at the **same** sample: `p⃛` of the
translation (Rⁿ), and `ω̈`, the time derivative of the body angular acceleration, of the rotation
(SO(3)). The column is a primal value. No control Jacobian of a third-order term is read.

Today `Weights::at` asserts `D ≤ 2`, and `Segment::kinematics` stops at `ω̇`.

**The recursion is checked.** `docs/maths/splines.md` BS.9 derives decision 2 from BS.4. The check
compares decision 2 with `mp.diff` of `X⁻¹Ẋ` at 50 digits (mpmath 1.4.1):
- SO(3) and SE(3), in matrix form, at `K = 4` and `K = 6`, `t = 0.37`;
- increments with components uniform in `±1.2` (norms up to about 2.1 on SO(3) and 2.9 on SE(3));
- random quintic weights, since the recursion holds for any smooth `λ_j`.

The worst component of `ω̈` differs by `5.1 × 10⁻⁵⁰`, against a largest component of 22.
Decision 7's two reference forms (the quaternion and the SE(3) closed form) agree with the
recursion to `1.0 × 10⁻⁴⁹`.

## Decision

1. **Weights to `D = 3`.**
   - `Weights<S, K, D>` takes `D ≤ 3`, asserted at monomorphization.
   - It gains `pub dddot: [S; K]`, `λ⃛_j = h⁻³ d³λ_j/du³`, zero when `D < 3`.
   - `Tables::ROWS` gains `r = 3`: `k(k−1)(k−2) ñ_{j,k}`, `k ≥ 3`. Its largest entry is 0, 0, 12,
     72 and 360 at `K = 2..6`, below `2^24`. `Tables::EXACT` asserts all four rows.
   - `λ⃛_j = (h⁻¹h⁻¹h⁻¹)(H⃛_j/(K−1)!)`: Horner, then one division, then the `h⁻³` product, as
     for `λ̈`.
   - At `K < 4` the curve has degree at most 2, and the row is not formed. `D ≥ 3 && K ≥ 4` is a
     compile-time condition, so `dddot` reads `+0`, and an `inv_h³` that overflows is never
     multiplied by it.
   - The rows below `D` are the same operations at every `D`: `Weights<3>`'s `lambda`, `dot` and
     `ddot` equal `Weights<2>`'s bitwise.
2. **The jerk recursion** (`NUMERICS.md` §21). Let `β_j = ad(ω^(j)) d_j`, the bracket `D = 2`
   already forms, and `ω̈^(0) = 0`:
   $$\ddot\omega^{(j)} = R_j\,\ddot\omega^{(j-1)} + \dddot\lambda_j\,d_j + \ddot\lambda_j\,\beta_j + \dot\lambda_j\,\mathrm{ad}(d_j)\big(\dot\lambda_j\,\beta_j - 2\,\dot\omega^{(j)}\big).$$
   - Evaluation order:
     1. `β_j` once, unscaled.
     2. `ω̇^(j)` from `β_j.scale(λ̇_j)`. These are the operations `D = 2` runs today, so `D ≤ 2`
        keeps its bits.
     3. The right-hand side above, left to right. The `ad(d_j)` argument is formed first, as
        `β_j.scale(λ̇_j).sub(ω̇^(j).scale(2))`, and `2·` is exact.
   - Per increment over `D = 2` this is one `R_j` apply, one `ad` and its apply, four scales and
     four adds or subtractions. It reuses `R_j`, `β_j`, `λ̇_j β_j`, `ω^(j)` and `ω̇^(j)`, and needs
     no Jacobian product.
   - On Rⁿ, `p⃛ = Σ_j λ⃛_j d_j`. Products run componentwise. On SE(3), the result is the body
     twist's second derivative.
3. **`Kinematics` gains `pub jerk: G::Tangent`**: `ω̈`, zero above `D`.
   `Segment::kinematics::<3>` forms it.
4. **`kinematics_jacobians::<Sd, 3>` forms the jerk as a primal.**
   - Its forward pass runs decision 2's step on the `ω^(j)` and `ω̇^(j)` it already keeps.
   - Its `Kinematics` equals `Segment::kinematics::<3>`'s bitwise.
   - `ControlJacobians` is unchanged and has no jerk row. Its Jacobians at `D = 3` equal those at
     `D = 2` bitwise, and the rustdoc says so.
5. **No third-order control Jacobian.** `∂ω̈/∂δ_m` is not formed and has no type, nor is the
   Rⁿ jerk's Jacobian on a control.
6. **`D ≤ 2` is unchanged.**
   - Bits: the `just determinism` digest of every existing corpus id is identical before and
     after.
   - Instructions: callgrind Ir on every existing bench row is compared with `main`, and each
     changed row is named and explained in the PR that changes it.
   - `kinematics_jacobians` is not `#[inline]`, so the zeroed `jerk` it returns at `D ≤ 2` may
     cost a store.
7. **Measured first.**
   - Ids, in the form of `0116` decision 1's table:

     | Id | Input | Output |
     |---|---|---|
     | `so3_spline_jerk` | as `so3_spline_acc` | `ω̈ h³` |
     | `rn_spline_jerk` | as `rn_spline_acc` | `p⃛ h³` |
     | `se3_spline_jerk` | as `se3_spline_acc` | the body twist's second derivative, times `h³` |

     There is no `_jerk_jac` id (decision 5). Strata, orders and record counts are `0116`
     decision 2's. The ids take about 0.3 MiB at both precisions, against the 100 MiB cap of
     [`0118`](./0118-eig-sym-reaches-n-64.md), which has about 15 MiB free.
   - References, from `0116` decision 3's curves, in `u`:
     - SO(3): `ω̈ h³ = 2 vec(q*q‴ + q′*q″)`.
     - SE(3): with `v = Rᵀx′` and `α = 2 vec(q*q″)`, it is
       `[ω̈; Rᵀx‴ − 2ω × Rᵀx″ − α × v + ω × (ω × v)]`.
     - Rⁿ: exact rationals.

     `gen/check_spline.py` holds each record to decision 2 at the working precision, and holds
     continuity to order `min(K − 2, 3)`.
   - Seeded defects, added to `0116` decision 5's table:

     | Planted defect | Must be detected by |
     |---|---|
     | `ω̇^(j)` without its 2 in the `ad(d_j)` argument | every `so3_spline_jerk` stratum but `inc:tiny` reads more than `1024×` the clean max |
     | `λ⃛` without its `h⁻³` | `h:1e-3` and `h:1e3` of `so3_spline_jerk` and `rn_spline_jerk` read more than `1024×` the clean max; every other stratum (all at `h = 1`) reads the clean max to the bit |

     The self-test confirms the exceptions against measured clean maxima, and a row that does not
     hold as written amends this record; it is never quietly widened. Measured: the clean seeded
     maxima of the three ids are at most 7.95 `u` (binary64) and 6.29 `u` (binary32). Off `inc:tiny`, `inc:mixed` included,
     the first defect reads at least `2.7 × 10¹³` `u` (binary64) and `5.1 × 10⁴` `u` (binary32). On
     `inc:tiny` it reads the clean max, because `‖d‖²` is under `u` there. The second defect reads
     at least `5.9 × 10¹⁵` `u` and `1.6 × 10⁷` `u` on `h:*`, and the clean max to the bit
     elsewhere.
   - Oracle: basalt-headers, after a spike recorded here per id in `0116` decision 4's form. The
     spike settles whether `evaluate_lie` takes a jerk output at `b7f915b`, and whether
     `evaluate<double, 3, 3>` is in bounds at `K < 4`. Where basalt does not answer, the id is held
     to its reference.
   - Bench rows: `spline/{so3, rn3, so3xr3, se3}/{4, 5, 6}/kin3/{plain, jac}` and
     `spline/so3xr3/6/batch64/kin3_jac`.
8. **Twins (D6).** `reference::spline_kinematics` adds the closed form
   `ω̈ = Σ_j Ad_{P_j⁻¹}(λ⃛_j d_j + λ̈_j β_j + λ̇_j ad(d_j)(λ̇_j β_j − 2ω̇^(j)))`, with `ω̇^(j)` an
   explicit partial sum like `ω^(j)`. Its `NUMERICS.md` §14 row says so when it lands.

## Rationale

- **The same sample, one pass.** The consumer reads the jerk where it reads the `D = 2` Jacobians.
  Refusing `kinematics_jacobians::<_, 3>` would charge every factor a second forward pass, `K − 1`
  exponentials and adjoints, for a value the first pass is one step from.
- **No jerk Jacobian.** The `t_ga` column is a primal, and the residual's control columns stop at
  `D = 2`. A third-order Jacobian would add `O(K)` Jacobian products per factor on the solver's hot
  path, for an entry no solver reads. A `ControlJacobians` without the row cannot be misread as a
  zero.
- **A field, not a second type.** A `Kinematics3` or a `jerk` method would keep the `D ≤ 2` layouts.
  But it would add a second spelling of `kinematics` (`API.md` §6, check 5). `0114`'s open
  question already chose rows that read zero above `D` over entry points split by order.
- **One bracket.** `2 ad(ω̇^(j)) d_j + λ̇_j ad(d_j) β_j` is `ad(d_j)(λ̇_j β_j − 2ω̇^(j))`, by
  antisymmetry and linearity. One `ad` and one apply replace two, and both forms are `D = 3`-only.
  `β_j` stays `ad(ω^(j)) d_j`, as `D = 2` forms it today. Writing it as `−ad(d_j) ω^(j)` would
  share the matrix with the jerk, but it would change `D = 2`'s operations.

## Consequences

- Once this record is `ready`:
  - `0113`, `0114`, `0115` and `0116` carry an *Amended by* line;
  - `PHASE7.md` §2's scope names the third derivative as a primal, and §3 names it as answered
    here. Non-uniform knots and GP priors stay gated.
- `NUMERICS.md` §21's continuity statement reads `min(K − 2, 3)`: the jerk jumps at a knot for
  `K = 4`.
- `API.md` §3.1's `Weights` and `Kinematics` rows gain `dddot` and `jerk` when they land. §6's
  checklist holds as for `0114`: no new type, no `bool`, no dense Jacobian, and the side stays a
  type parameter.
- `coverage::required()`, the seeded subject's id list, and `PHASE1.md` §4.3 and §10 gain the rows.

## Implementation plan

1. This record, the *Amended by* lines, `NUMERICS.md` §21, `docs/maths/splines.md` BS.9 and its
   notation row, and `PHASE7.md` §0.0, §2 and §3. Verified by `just lint`.
2. Generator ids, references, checks and the two seeded defects. Verified by `just corpus-check`,
   `just corpus-test`, the budget lint and `just conformance --self-test`.
3. `Weights`, `Tables`, `Segment::kinematics`, `kinematics_jacobians`, the twin, its §14 row,
   `API.md` §3.1, the shipped subject and the bench rows. Verified by:
   - `weights_match_exact_rationals`, `spline_kinematics_matches_reference` and
     `jerk_is_the_time_derivative_of_acceleration` (`Dual` `u` through `kinematics::<2>`);
   - continuity to `min(K − 2, 3)`, and proptests for the bitwise product, for `Weights<3>` below
     `D`, and for `kinematics_jacobians` at `D = 3`;
   - `just conformance` at both precisions;
   - decision 6's digests and Ir.
4. The basalt-headers spike and runner. Verified by `just oracle-basalt` answering the ids the
   spike lists.

## Open questions

None.

## Further work

- A third-order control Jacobian, if a consumer's residual ever differentiates past `D = 2`. Its
  backward pass would carry a third block row of BS.6's `S_j`.
