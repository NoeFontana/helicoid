# 0125: A spline's kernel is chosen per group; on Rⁿ it is the weighted sum

**Status:** ready
**Owner:** @NoeFontana
**Implementation:** (filled in as work lands)

> Amends [`0114`](./0114-a-spline-evaluates-the-window-it-is-handed.md) decisions 2 and 4: the
> spline types take `G: SplineGroup`, `Weights` keeps `u` and `h⁻¹`, and on Rⁿ the value and the
> control Jacobians leave the cumulative form. Also amends
> [`0115`](./0115-the-spline-tables-are-exact-integers.md) (a basis table) and
> [`0028`](./0028-two-ready-specs-disagree-on-the-blocks-of-sen3jac.md) (block accessors).

## Context

**Rⁿ fails domination against basalt.** `cargo xtask envelope --deep` fails domination against
basalt-headers ([`0116`](./0116-the-spline-is-measured-before-it-ships.md) decision 4) on two ids at
binary64. Basalt answers only the integer-nanosecond strata `u:0` and `u:half`. The paired swap test
reads `p ≤ 2.4 × 10⁻⁴`:

| Id | Stratum | `helicoid` | basalt |
|---|---|---|---|
| `rn_spline_value_jac` | `u:0` / `u:half` | 0.75 / 1.01 `u` | 0.41 / 0.69 |
| `rn_spline_vel_jac` | `u:0` / `u:half` | 0.47 / 0.94 | 0.24 / 0.75 |
| `rn_spline_acc_jac` | `u:0` | 0.43 | 0.23 (not resolved) |

**The Jacobians lose to a cancellation.** On Rⁿ every adjoint and Jacobian is the identity. So
`NUMERICS.md` §21's per-control sum reads control `m`'s `k I` as `λ_m − λ_{m+1}`, a difference of two
separately rounded cumulative weights. The same holds for `λ̇` and `λ̈`. The answer is the
non-cumulative basis `b_m(u) = Σ_k n_{m,k} u^k / (K−1)!`, whose integer numerators `order.rs`
already forms.

**The value loses to its form.** Larger samples find one more real loss. The protocol: 4 000 draws
per stratum, made by the generator's own draw code on fresh seeds, scored against exact rational
references by the harness's metric, with basalt run in its image.

- On `rn_spline_value` `inc:large`, `helicoid` reads max 6.36 / mean 0.98 `u` against basalt's
  3.18 / 0.79. The swap test reads `p < 0.0005`; the deep tier's 64 draws read the same stratum at
  `p = 0.25`.
- Exact `λ` and exact `d_j` still read 5.6–6.0. The cause is the cumulative sum
  `c_0 + Σ λ_j d_j`: it rounds partial sums as large as the increments, which on that stratum are
  far larger than the point.
- Basalt's form, `Σ_s b_s c_s`, reads 2.59 / 0.73 in the same harness.

**Evaluating the basis.** Horner on `n_{m,·}` at `u`, followed by one division, is correctly
rounded where the numerator is exact (`u = 0`, `u = 1/2`). Near `u = 1` it is not, because the rows'
coefficients alternate and grow. The fix is the mirror:

- The uniform basis is mirror-symmetric: `b_m(u) = b_{K−1−m}(1 − u)` (`docs/maths/splines.md`
  BS.10(a)).
- `1 − u` is exact on `[1/2, 2]`.
- So Horner at `1 − u` on the mirrored row keeps the argument at most `1/2` on the segment.

The table measures 10⁵ `u` per `(K, r)` against exact rationals. Each cell is
`‖k − b⁽ʳ⁾‖₂ / max(‖b⁽ʳ⁾‖₂, 1)` in `u`, max / mean:

| `K`, row | `λ` difference (before) | basis at `u` | mirrored basis |
|---|---|---|---|
| 4, `b` | 3.97 / 0.86 | 1.41 / 0.43 | 1.11 / 0.38 |
| 4, `b̈` | 2.44 / 0.74 | 1.93 / 0.76 | 1.80 / 0.61 |
| 5, `b̈` | 5.06 / 0.89 | 3.77 / 0.89 | 1.72 / 0.65 |
| 6, `b̈` | 3.64 / 0.88 | 3.98 / 0.91 | 2.07 / 0.60 |

Mirrored, every `(K, r)` is at most 2.07 `u`; binary32 lands within 0.16 of these in its own `u`.
At `u = 0` and `u = 1/2` the mirrored basis is the exact value rounded once.

**The consumer's path is a product.** The calibration consumer of
[`0113`](./0113-phase-7-opens-for-a-calibration-consumer.md) uses two splines:

- its trajectory is `Product<SO3, R3>`;
- its biases are `Rⁿ`.

A fix that reaches only a bare `Rn` leaves the trajectory's translation in the cumulative form. That
is the form whose Jacobians lose above. One generic recursion cannot give the R³ factor of a product
a different evaluation from the product's SO(3) factor.

**Where the cost is** (callgrind instructions per call, `Weights::at` included). Protocol: a scratch
crate per tree, `#[inline(never)]` wrappers on the bench's fixtures, per-call Ir =
`(Ir(1000 calls) − Ir(0)) / 1000`.

| Row | main | basalt-headers |
|---|---|---|
| `so3/6/kin2/jac` | 11 609 | 20 404 |
| `so3/6/kin2/plain` | 1 221 | 6 126 |
| `so3xr3/6/kin2/jac` | 12 476 | — |
| `rn3/6/kin2/jac` | 588 | 893 |
| `rn3/6/value/plain` | 116 | 296 |

- Basalt is built with `g++ -O3`, Eigen vectorized, SSE2. Its SO(3) row is `evaluate` plus
  `accelerationBody` with Jacobians; its Rⁿ row is three `evaluate<r>` calls.
- On the consumer's row, SO(3) is 93% of the instructions and Rⁿ about 5%.
- In SO(3)'s Jacobians, 77% of the instructions are dense `Mat3` arithmetic and 3% are the `exp` and
  `J_r` coefficients. A fused exponential and Jacobian would therefore buy little; the products are
  where the time goes.
- `helicoid` already runs below basalt-headers on every row, because the segment cache keeps `Log`
  and `J⁻¹` out of the per-sample loop.

## Decision

1. **`SplineGroup` and its kernels.** `helicoid-spline` gains:
   ```rust
   pub trait SplineGroup: LieGroup { type Kernel: Kernel<Self>; }
   pub trait Kernel<G: LieGroup>: /* sealed */ {}
   pub struct Cumulative;            // NUMERICS.md §21's recursion, on any LieGroup
   pub struct Linear;                // Rⁿ only (decision 4)
   pub struct Pair<KA, KB>(/* private */);  // Product<A, B>: KA on A, KB on B
   ```
   - **The choice is open.** A group defined elsewhere writes
     `impl SplineGroup for MyGroup { type Kernel = Cumulative; }`.
   - **The kernels are sealed.** Their storage and evaluations live in a supertrait in a private
     module, so no other crate can name or call them. `Linear` implements `Kernel` for `Rn<S, N>`
     only, so no group can claim it wrongly.
   - **The impls.**
     - `SO3`, `SEn3` and `Sim3` take `Cumulative`.
     - `Rn` takes `Linear` (step 2; `Cumulative` in step 1).
     - `Product<A, B>` takes `Pair<A::Kernel, B::Kernel>`.
   - **The public types.** `Segment<G: SplineGroup, K>`, `JacSegment<G, K, Sd>`, `Kinematics` and
     `ControlJacobians` keep their names and methods. A segment holds the kernel's per-segment
     storage. A Jacobian segment holds that storage plus the kernel's per-side extra: for
     `Cumulative`, `0129`'s `J_r⁻¹`, `−J_l⁻¹` and, on `Left`, `Ad_{X_m⁻¹}`.
   - **Inlining.** The plain value and kinematics are `#[inline(always)]` through the kernel. Without
     it, a second caller of the same instance, such as `Pair`, takes the single-call-site inline away
     from every caller, and SO(3)'s plain kinematics cost 30–40% more.
2. **`Pair` is its factors, to the bit.** Every `Product` operation is componentwise and every
   `ProductJac` operation blockwise. So `Pair<Cumulative, Cumulative>` performs exactly the operations
   `Cumulative` performs on the product. The value, kinematics and every Jacobian row of
   `Product<A, B>` equal `A`'s and `B`'s on their own windows, bit for bit, on either side.
3. **`ProductJac::{from_blocks, blocks}`**, mirroring `Product::{from_parts, parts}`
   ([`0029`](./0029-a-product-needs-a-way-to-be-built-from-its-factors.md)).
   - The fields stay `pub(crate)`. `0025` decision 5 and `0028` option A are about fields whose type
     carries `Add`. A block here is the factor group's own `Jac`, which that group already returns
     publicly, so the accessor opens no new way to be wrong.
   - The precedent is `TwistBlockJac::{from_blocks, rotation_block, translation_block}`
     ([`0060`](./0060-the-charts-go-first-and-name-their-frame.md)).
   - `Pair` needs the constructor.
   - The consumer gains the accessor: it can write `Product<SO3, R3>`'s 3×3 rotation block and its
     `k I` translation block directly, where `write_dense` also writes 18 structural zeros.
4. **`Linear` on `Rn`** (step 2):
   - **`Weights` keeps its arguments:** `pub u: S`, `pub inv_h: S`, set by `Weights::at`. A struct
     literal must now name them. This is an **API break**, as `0120`'s `dddot` was, which `0.0.x`
     permits.
   - **A basis table:** `Tables::BASIS[r]`, `r = 0, 1, 2`, holding `k!/(k−r)! n_{s,k}`. It is
     asserted below `2²⁴` with the others; the largest entry is 360, at `K = 6`, `r = 2`.
   - **The basis rows**, formed only by `Linear`:
     - where `u < 1/2`, Horner at `x = u` on row `s`;
     - else Horner at `x = 1 − u` on row `K − 1 − s`, negated for odd `r`;
     - then one division by `(K−1)!`;
     - the choice is made by `lt` and `select`.
   - **The segment** stores the controls' coordinates `c_s = Log(X_s)` and the increments
     `d_j = c_j − c_{j−1}` (`Rn`'s `rminus` operation), both once per segment.
   - **The value** is `Exp(c_m + Σ_{s≠m} b_s (c_s − c_m))`, anchored on the control of largest
     weight `m`:
     - at odd `K`, `m = (K−1)/2`;
     - at even `K`, `m = K/2 − 1` below `u = 1/2` and `K/2` from it on (BS.10(b));
     - the sum runs ascending in `s`, starting from its first product, with each difference formed
       per sample.

     The weights sum to one, so every term is the size of the controls' spread about `c_m`.
   - **The derivatives** run §21's recursion on `d_j`, so `ω`, `ω̇` and `ω̈` keep their bits.
   - **The control Jacobians** are `b⁽ʳ⁾_m I`, with `h⁻ʳ` multiplied last, on either side (every
     `Ad` is `I`). There is no backward pass, and a Jacobian segment holds nothing beyond the segment.
5. **The seeded subject** follows decision 4 on Rⁿ (`0116` decision 5): its value is the anchored
   sum and its Jacobian the mirrored basis, both from its own numerators. A new planted defect,
   `seeded:spline-cumulative-for-basis`, puts the cumulative weights in place of the basis in the
   value and the Jacobians. `just conformance --self-test` must catch it, as it catches every
   earlier defect.
6. **Tests.**
   - `a_product_is_its_factors_bitwise` (step 1):
     - pairs `Product<SO3, R3>` and `Product<R3, R3>`;
     - `K = 2..6` across `D = 0..3`, both sides;
     - compares value, kinematics and every Jacobian row, read back through `ProductJac::blocks`.
   - Step 2 adds `rn_is_the_anchored_sum_and_the_basis_bitwise` and `_on_a_grid`:
     - every `K`, `D = 0..3`, both precisions;
     - `u` on a `2⁻¹⁰` grid over `[−1/4, 5/4]`, and drawn;
     - value, derivatives and Jacobians recomputed independently, to the bit;
     - `Σ_m b_m = 1` and `Σ ḃ = Σ b̈ = 0`, within twice the worst of 40 000 draws.
   - The twins are unchanged. `spline_jacobians_matches_reference` reads each row relative to
     `h⁻ʳ`, at twice the worst of 20 000 draws.

## Rationale

- **A core `LieGroup::VECTOR_SPACE` const (the first draft of this record).** It is a defaulted
  `const bool` that `Rn` sets and `Product` sets when both factors do. It was built and rejected for
  three reasons:
  - It is the spline-shaped hook in the core that `PHASE7.md` §1 rules out.
  - It is a promise a third-party group can make wrongly: an abelian group whose `log` wraps is not
    interpolated by a weighted sum of logarithms.
  - It cannot reach the consumer's trajectory. `Product<SO3, R3>` is not a vector space, so its R³
    factor kept the cumulative form, and the bitwise product test had to be relaxed to "closely".

  A type-level kernel answers all three. A const could not choose per factor without the product
  exposing its factors' spline paths, which is a kernel anyway.
- **A blanket impl or specialization** would spare every group its one-line `SplineGroup` impl.
  Specialization does not exist at MSRV 1.85, and a blanket impl over `LieGroup` would forbid
  `Rn`'s and `Product`'s own impls.
- **The basis split on every group.** Control `m`'s value Jacobian `λ_m U_m − λ_{m+1} V_m` is
  formed as `b_m U_m + λ_{m+1}(U_m − V_m)`, and likewise for the `λ̇` and `λ̈` parts, with `U`, `V`
  from `T_m J_r⁻¹(d_m)` and `T_{m+1} J_l⁻¹(d_{m+1})`.
  - It is exact on Rⁿ, and checked at 60 digits against §21 (`1.0 × 10⁻⁵⁹`).
  - On SO(3), at 2 000 draws per stratum, it lowers the means: velocity by 10–35%, `u:1-ulp`
    acceleration by 44%, `inc:tiny` value by 60%.
  - But on `inc:large` and `inc:near-pi` the maxima rise 5–12%: value 14.2 → 15.2, acceleration
    7.85 → 8.22.
  - It costs SO(3) +4–27% and Rⁿ +20–53%, two Jacobian products per increment.
- **The plain weighted sum** `Σ_s b⁽ʳ⁾_s c_s` for the value and every derivative.
  - For a derivative the weights sum to zero, so terms the size of the controls cancel to a small
    result.
  - Committed tier: `rn_spline_acc` `inc:generic` 0.49 → 4.43, `rn_spline_jerk` 0.10 → 2.45,
    `rn_spline_vel` `u:half` 0.02 → 0.46.
  - At 4 000 draws: acceleration `inc:generic` 1.69 → 5.89 and `inc:large` 7.45 → 16.95. Basalt,
    which evaluates this form, reads 4.56 and 15.49.
  - Its value is basalt's form, bit for bit at `u = 0`, and reads 2.59 on `inc:large`.
- **The anchored sum for the derivatives too.** At 4 000 draws it beats basalt everywhere. But it
  raises the maxima against the cumulative recursion: acceleration `inc:large` 7.45 → 8.48,
  velocity `inc:generic` 1.21 → 1.33, `u:half` 0.96 → 1.22. The recursion's derivatives already beat
  basalt by wide margins, so their bits stay.
- **The basis at `u` without the mirror** resolves `u:0` and `u:half`. But it is no better than the
  cumulative difference on `b̈`, and it moved committed strata up: `rn_spline_vel_jac` `u:1-ulp`
  0.73 → 1.74.
- **`b` formed by `Weights::at`** would charge every value-only caller, on every group, `K` Horner
  passes per row. Two stored scalars cost nothing.

## Consequences

- **Step 1 moves no bit.**
  - `just determinism` digests equal the base commit's on every id.
  - SO(3), SE(3) and Rⁿ rows equal main's Ir, within ±1% register-allocation noise on the jerk rows.
  - `Product<SO3, R3>` Jacobians drop 2.7–3.5%: `kin2/jac` K = 6 goes 12 476 → 12 044, and
    `batch64/kin2_jac` 797 608 → 769 960.
  - `Product` plain kinematics at `D = 1` and `D = 3` rise 4.5–10%, since two loops replace one
    interleaved loop. These are not the consumer's rows.
- **Step 2, measured on the committed tier** (`just conformance`, per-stratum maxima in `u`, before →
  after). The other rows of the 108 stay within a stratum's ±1 `u` noise at 12 records.

  | Id | binary64 worst stratum | binary32 worst stratum |
  |---|---|---|
  | `rn_spline_value` | 1.61 → 0.90 | 3.07 → 0.92 |
  | `rn_spline_value_jac` | 2.01 → 0.62 | 1.96 → 0.65 |
  | `rn_spline_vel_jac` | 1.84 → 0.80 | 2.04 → 1.03 |
  | `rn_spline_acc_jac` | 3.04 → 1.14 | 3.04 → 1.80 |

  Five 12-record strata read higher, all at most 1.80 `u`, against the mirrored basis's 10⁵-draw
  bound of 2.07:
  - `rn_spline_acc_jac`: `inc:large@f32` 0.97 → 1.80, `h:1e-3` 0.65 → 1.01, `inc:mixed@f32`
    0.78 → 0.81;
  - `rn_spline_vel_jac`: `inc:generic@f32` 0.55 → 0.81, `inc:large@f32` 0.95 → 1.03.
- **Step 2 against basalt**, 4 000 draws per stratum (max / mean `u`, `helicoid` then basalt):

  | Value stratum | `helicoid` | basalt |
  |---|---|---|
  | `u:0` | 1.01 / 0.30 | 2.24 / 0.52 |
  | `u:half` | 1.09 / 0.37 | 2.91 / 0.66 |
  | `inc:generic` | 1.23 / 0.36 | 2.75 / 0.72 |
  | `inc:large` | 2.32 / 0.53 | 3.18 / 0.79 |
  | `inc:mixed` | 2.78 / 0.46 | 2.96 / 0.76 |
  | `h:1e±3` | ≤ 1.29 | ≥ 3.08 |

  - Velocity and acceleration are unchanged. They beat basalt's maxima on every stratum but velocity
    `u:0`: 1.51 vs 0.96, swap `p = 0.50`, means 0.057 vs 0.141.
  - The Jacobians read `u ≤ 0.24` at `u:0` and `u:half`: the basis, rounded once.
- `just determinism` after step 2: the `rn_spline_value` and three `rn_spline_*_jac` digests move at
  both precisions. Every other digest is byte-identical to the base commit's, including
  `rn_spline_{vel,acc,jerk}` and every `so3`/`se3` spline id.
- **Step 2's cost**, callgrind Ir per call against the base commit (`f64`, `N = 3`, `D = 2` unless
  named):

  | Row | K = 4 | K = 6 |
  |---|---|---|
  | `rn3` value, plain | 81 → 106 | 116 → 146 |
  | `rn3` kinematics `D = 2`, plain | 146 → 148 | 288 → 293 |
  | `rn3` value + Jacobians | 135 → 55 | 185 → 59 |
  | `rn3` kinematics + Jacobians | 346 → 109 | 588 → 252 |
  | `so3xr3` kinematics + Jacobians | 7 573 → 7 142 | 12 464 → 11 703 |
  | `so3xr3` 64-sample batch, kinematics + Jacobians | | 796 840 → 748 232 |

  - The plain value pays 25–31% for the anchored sum and the mirror's selects: the accuracy fix.
  - The Jacobians drop 2.3–3.2× on Rⁿ, with no backward pass; that is 6.1% on the calibration
    consumer's `Product<SO3, R3>` rows.
  - `basis_rows`, `inv_h_pow` and `Linear`'s evaluations are `#[inline(always)]` and loop by index.
    Out of line, or through `core::array::from_fn`'s closure, the rows came back through memory
    and the unread `λ` rows were formed: the value cost 2.7× and the Jacobians 1.4–2.2× the base's.
- `Product<SO3, R3>`'s translation now equals a bare `R3` spline's, bit for bit, and so inherits
  every `rn_spline_*` measurement above. No product spline id is needed.
- `NUMERICS.md` §21 states the kernels and the vector-space operation order; `API.md` §3.1 names the
  trait, the kernels, the accessors and the fields; `docs/maths/splines.md` gains BS.10.

## Implementation plan

1. This record, `SplineGroup`, `Kernel`, `Cumulative`, `Pair` (with `Rn` on `Cumulative`),
   `ProductJac::{from_blocks, blocks}`, `a_product_is_its_factors_bitwise`, and the `NUMERICS.md`
   §21, `API.md` and `PHASE7.md` §0.0 edits. Verified by `just test`, `just lint`, `just doc`,
   `just determinism` (every digest unchanged), `just conformance --self-test`, and the callgrind
   table above.
2. `Linear`, `Weights::{u, inv_h}`, `Tables::BASIS`, the seeded subject and its defect, BS.10, and
   `Rn`'s impl moved to `Linear`. Verified by decision 6's tests, `just test`, `just conformance` at
   both precisions, `just conformance --self-test`, `just determinism`, `just envelope --deep`
   against basalt, and the callgrind table.

## Open questions

None.

## Further work

- **SO(3) Jacobians: fewer dense products.** These are 77% of the consumer's instructions. §21's
  backward pass forms 17 `Mat3` products per increment at `D = 2`. Three candidates, measured first:
  - The last increment's `T_{K−1} = I` and `C_{K−1} = 0` make seven of those products trivial. This
    keeps the bits up to the sign of a zero, which §21's forward pass already accepts at `j = 1`.
  - `T ad(v) = ad(T v) T` replaces dense products with `ad` products. It moves digests.
  - Products with a skew `ad` cost 18 multiplies rather than 27.
- **SO(3) value against basalt.** At 4 000 draws the value's mean is about 10% above basalt's
  (1.49 vs 1.36 `u`); the maxima are not significant. One renormalization at the end, `0127`'s
  `Quat::renormalize`, reads 1.22 / 4.47 against basalt's 1.38 / 4.79. As a kernel's finish step it
  needs no core hook.
- **SO(3) velocity and acceleration means** are 5–9% above basalt's on `inc:tiny`, `u:0` and
  `inc:generic`. The maxima are not significant, and the cause is not yet traced.
- **Rⁿ velocity at `u:0`.** The maximum is 1.51 against basalt's 0.96 at 4 000 draws, which is not
  significant.
