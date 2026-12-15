# Reference generator

Computes the conformance corpus from **definitions** with mpmath at 120 digits, never from the
closed forms in `docs/NUMERICS.md` (`docs/PHASE1.md` §2, §4; `docs/decisions/0006`). Inputs are exact
binary64 values (exactly binary32 ones in the `@f32` strata below); the corpus in `../corpus/` is
committed and regenerates byte-identically.

```
just corpus         # regenerate ../corpus, deleting a stale *.jsonl   (python -m gen all --out DIR [--jobs N])
just corpus-check   # regenerate into a temp dir, compare every file byte for byte, run the tests
just corpus-test    # unit tests only (stdlib unittest)
uv run --frozen python -m gen list
```

## Files

| Path | Role |
|---|---|
| `pyproject.toml`, `uv.lock`, `.python-version` | CPython 3.12, `mpmath` pinned exactly; no numpy, no gmpy2 (`setup` refuses a non-Python backend) |
| `gen/precision.py` | the only place `mp.dps` is set (120; rechecks at 150); `to_f64`, `to_f32` |
| `gen/rng.py` | splitmix64, per-stratum streams, log-uniform, uniform on S² |
| `gen/strata.py` | the strata; `gen/registry.py` the function ids; `gen/coeff.py`, `gen/so3.py`, `gen/sen3.py`, `gen/so2.py`, `gen/se2.py` their definitions |
| `gen/series.py`, `gen/check.py`, `gen/check_sen3.py`, `gen/check_se2.py` | the exact Taylor series (`coeff_series`); the per-record cross-checks |
| `gen/cubic.py`, `gen/eig.py`, `gen/svd.py`, `gen/polar.py`, `gen/rq.py`, `gen/chol.py`, `gen/quat.py`, `gen/real.py`, `gen/dense.py`, `gen/gaussian.py` | the ids of `docs/decisions/0056`, `svd3` (`0101`), `nearest_rotation` (`0102`) and `rq3` (`0117`), each with its strata (`strata.Drawn`); n×n helpers, exact rank and rational LDLᵀ |
| `gen/check_linalg.py`, `gen/check_real.py`, `gen/check_gaussian.py` | their cross-checks |
| `gen/charts.py`, `gen/s2.py`, `gen/check_charts.py` | the chart ids (`docs/decisions/0060` decision 8, `0063`) and their cross-checks |
| `gen/sim3.py`, `gen/check_sim3.py` | the Sim(3) ids (`docs/decisions/0070`) and their cross-checks |
| `gen/inv_act.py`, `gen/check_inv_act.py` | the inverse-action ids (`docs/decisions/0103`), `se3_inv_act`'s strata, and their cross-checks |
| `gen/chordal.py`, `gen/check_chordal.py` | `so3_chordal_mean` (`docs/decisions/0122`), its strata, and its cross-checks |
| `gen/frame.py`, `gen/check_frame.py` | `so3_from_x_z` and `so3_from_x_z_jac` (`docs/decisions/0123`), their strata, and their cross-checks |
| `gen/spline.py`, `gen/check_spline.py` | the spline ids (`docs/decisions/0116`), their strata, and their cross-checks against `docs/NUMERICS.md` §21 |
| `gen/sim3coeff.py` | `sim3_series.jsonl` (`1/n!` per precision) and `sim3_ref.jsonl` (the Sim(3) coefficients on rays, for `cargo xtask thresholds`) |
| `gen/fmt.py`, `gen/corpus.py`, `gen/manifest.py` | text formats and `Mat`, assembly (parallel by stratum) and recheck, `MANIFEST.json` |

## Record schema

One JSONL file per function id, one record per line, compact JSON with sorted keys, LF newlines:

```json
{"id":832,"in":{"theta":"0x0.0p+0"},"out":{"d_branch":"-2.08333333333333333333333333333e-2","value":"5.00000000000000000000000000000e-1"},"stratum":"theta:exact0"}
```

- `id`: 0-based line number in the file. Strata are emitted in the order of their catalogue, so a
  stratum appended to the end never renumbers the rest.
- `in`: exact binary64 as `float.hex()`. `out`: decimal strings, 30 significant digits, `d.ddd…e<n>`
  (no `+`, no zero padding), rounded half-to-even from the 120-digit value in integer arithmetic.
- Vectors are arrays. A matrix (`fmt.Mat`) is its column-major flat array plus a sibling
  `"shape"` in the same `in` or `out` object: `"shape":[rows,cols]` where the object holds one,
  `"out":{"J":[…9 entries…],"shape":[3,3]}`, and an object keyed by field where it holds several
  (`0101` decision 8), `"out":{"U":[…],"V":[…],"shape":{"U":[3,3],"V":[3,3]},"sigma":[…]}`.
- `MANIFEST.json`: generator identity, Python (major.minor) and mpmath versions, `dps`, seed, recheck
  parameters, and per file the SHA-256, record count, `kind` and one check count: `rechecked`
  (records recomputed at 150 digits) for `kind: "corpus"`, the files of the schema above;
  `verified` (series equal to exact algebra) for `kind: "series"`, i.e. `coeff_series`, which has
  its own record schema below. A reader of function-id files skips every other `kind`.

## Strata (`SCALAR_THETA_STRATA`, `QUAT_STRATA`)

| Stratum | θ values (binary64) | Records |
|---|---|---|
| `theta:1e-k`, k = 12…1 | log-uniform in the decade [10⁻ᵏ, 10⁻ᵏ⁺¹) | 64 each |
| `theta:1e0` | log-uniform in [1, π − 0.1) | 64 |
| `theta:exact0` | 0 | 1 |
| `theta:subnormal` | log-uniform in [10⁻³¹⁰, 10⁻³⁰⁹), below the smallest normal | 64 |
| `theta:pi-1e-k`, k = 1…12 | the single value fl(π − 10⁻ᵏ) | 1 each |
| `theta:dense` | 10^(j/200 − 4), j = 0…800, rounded: a grid, no randomness | 801 |
| `<S>@f32`, S each of the above | S's values rounded to nearest-even binary32 (`theta:subnormal@f32`: below) | as S |

`@f32` strata (`docs/decisions/0016`) belong to the coefficient ids (`coeff_k`, `a`…`e`, `cos_half`,
`r`, `alpha`), to the ids of `docs/decisions/0056` (their own section) and to `so3_from_matrix`
(`docs/decisions/0085`, below), and follow every stratum of the ids they belong to, in the order of the strata they twin: no
id, stratum name or record of the binary64 corpus moves. Each input is exactly a binary32, so a
binary32 subject receives it by a lossless cast, and the reference is the function at that rounded
input, at 120 digits (`to_f32` is integer arithmetic, and `corpus.require_binary32` asserts every
input round-trips through the platform's binary32 at generation). Readings:

- `theta:subnormal@f32` is log-uniform in [10⁻⁴⁰, 10⁻³⁹), rounded, from its own stream: rounding
  the binary64 decade [10⁻³¹⁰, 10⁻³⁰⁹) gives 64 zeros. Each decade lies below the smallest normal
  of its type, where θ² underflows and 1/θ overflows.
- `theta:pi-1e-k@f32`: fl(π − 10⁻ᵏ) rounded, for k = 8…12 the one binary32 `0x1.921fb6p+1`, which is
  above π by 8.7·10⁻⁸ (cos(θ/2) < 0 there). The records are kept, none deduplicated: five strata of
  the same input and reference in every θ id; `coeff_r` rounds n and w, which differ.
- `theta:exact0@f32` is `theta:exact0`'s record under its own name. A decade's rounded values may
  lie half a binary32 unit outside it.
- `coeff_r`: n and w of the binary64 quaternion each rounded (`q:w0@f32`: n ∈ {1, fl32(10⁻³), 10³},
  w = +0). `theta:subnormal@f32` is the quaternion of that stratum's unrounded draw, n and w each
  rounded, not of the rounded θ the θ ids score at the same index: n is half that θ in 29 of 64
  records.

A scalar id sees each fixed-θ stratum once. A vector id (`so3_*`) gives every θ an axis
(`Stratum.samples`), uniform on S² (z uniform, then φ uniform, from the stratum's `axis` stream):
one axis per random or dense θ, 64 for a fixed θ (`theta:pi-1e-k`), and (1, 0, 0) for
`theta:exact0`, where nothing reads it. `so3_exp` and the four Jacobians take φ = fl(θ · axis)
componentwise (‖φ‖ = θ(1 + O(u))): 2466 records. The quaternion ids (`so3_log`, `so3_act`,
`so3_from_matrix`) take the unit quaternion (cos θ/2, sin θ/2 · axis) rounded componentwise, and two
strata of their own, after the θ strata (`Stratum.quaternions`):

| Stratum | Quaternions | Samples |
|---|---|---|
| `q:w0` | (+0, u), u a unit vector, an angle of exactly π (`coeff_r`'s `q:w0` is its own, below) | 64 |
| `q:nonunit` | a Haar-random unit quaternion (Shoemake), scaled to ‖q‖² − 1 = +2⁻⁴⁵ (even samples) or −2⁻⁴⁵ (odd), rounded: the norm is that to ~1e-16 | 64 |

## SO(3)

| Id | In | Out | Reference, from the definition |
|---|---|---|---|
| `so3_exp` | `phi` | `q` | Σ pⁿ/n!, p = (0, φ/2), by Hamilton products |
| `so3_jr`, `so3_jl` | `phi` | `J` (3×3) | Σ (∓W)ⁿ/(n+1)!, W = [φ]× |
| `so3_jr_inv`, `so3_jl_inv` | `phi` | `J` | `mp.inverse` of the above |
| `so3_log` | `q` | `phi` | the φ with Exp(φ) = q/‖q‖ on θ ∈ [0, π], by Newton's method on the series |
| `so3_act` | `q`, `p` | `Rp` | R(q/‖q‖) p, R(q) of `docs/NUMERICS.md` §1; p uniform on S² |
| `so3_inv_act` | `q`, `p` | `Rinv_p`, `Jr`, `Jl`, `Jp` (3×3) | x = Rᵀp; column j of the right and left Jacobians −e_j^ x and Rᵀ(−e_j^ p), the derivatives of (R Exp φ)⁻¹p and (Exp(φ) R)⁻¹p at 0; Rᵀ. `so3_act`'s records (`0103`) |
| `se3_inv_act` | `q`, `x`, `p` | `Xinv_p`, `Jr`, `Jl` (3×6), `Jp` | the same in se(3) on homogeneous points, x the translation: Rᵀ(p − x); strata `tx:<r>`, `tp:<r>`, `generic`, 6 records each, with `@f32` twins (`0103`) |
| `so3_from_matrix` | `R` (3×3) | `q` | the quaternion of the rotation nearest to R in Frobenius norm |
| `so3_chordal_mean` | `q` (4n, `w` first per sample), `w` (n) | `q`, `lambda` (3) | `mp.svd_r` of M = Σ wᵢ R(qᵢ/‖qᵢ‖), exact in rationals: q of U diag(1, 1, d) Vᵀ, d = sign det M, and λ = (dσ₃, σ₂, σ₁)/W; where the mean is not unique, q = 0 and λ₁ = −λ₂ exactly. Strata `spread:<t>`, `n:<n>`, `gap:1e-6`, `gap:0`, `det:neg`, `w:graded`, `qsign`, 12 records each, with `@f32` twins (`0122`, below) |
| `so3_from_x_z`, `so3_from_x_z_jac` | `x`, `z` | `q`, `sin`, `valid`; `Jx_r`, `Jz_r`, `Jx_l`, `Jz_l` (3×3), `sin`, `valid` | the definition on the stored inputs, x̂ = x/‖x‖, ẑ the normalized z − (z·x̂)x̂, ŷ = ẑ × x̂, `valid` in rationals (finite, x ≠ 0, z × x ≠ 0); SO.17's Jacobians, cross-checked by `mp.diff`; every output 0 where `valid` is 0. Strata `psi:*`, `scale:*`, `exact:*`, `nonfinite` (inputs `nan`, `inf`, `-inf`), 12 records each (`0123`, `gen/frame.py`'s docstring) |

- **Series** stop when two terms in a row are below 10^-(dps−10) of the partial sum, entry by entry
  (each part of the quaternion): an entry of 10⁻³¹¹ keeps its 30 digits, as at `theta:subnormal`.
  A zero component of φ (of vec q for `log`) stays exactly zero in the result: vec Exp(φ) ∥ φ.
- **`so3_log`** solves Exp(φ) = q̂ by φ += J_r(φ)⁻¹ · 2 vec(Exp(φ)* q̂) at precisions that follow
  the accuracy reached (float seed, 14 digits → 120), and stops when the residual, at the full
  precision, is below 10⁻¹¹⁰ of |vec q̂|. The series is the definition, so the float `atan2` that
  seeds it cannot bias the result, and the form of `docs/NUMERICS.md` §3.2 is never evaluated. q̂ is q/‖q‖ flipped
  to w ≥ 0 (§3.2: w < 0 negates, w = +0 stays): at w = +0, (+0, u) gives +πû and (+0, −u) gives
  −πû, the function of the quaternion, not of the rotation. Every stratum but `q:w0` holds each
  quaternion and then its negative (the half a `Log` without the flip gets wrong; `PHASE1.md` §10);
  the negative of (+0, u) has w = −0, not the +0 of `q:w0`, so that stratum has none.
- **`so3_from_x_z`** and **`so3_from_x_z_jac`** (`gen/frame.py`'s docstring has the strata): the
  only ids with non-finite inputs, spelled as `float.hex` spells them (`nan`, `inf`, `-inf`); a
  record with one declares its answer non-finite (`docs/NUMERICS.md` §11), and stores zeros as its
  reference. `require_binary32` takes a NaN as a binary32.
- **`so3_chordal_mean`** (`gen/chordal.py`'s docstring has the strata): R(q/‖q‖) = R_h(q)/‖q‖²,
  R_h the homogeneous form, so M and W of the stored samples are rationals, and `polar.unique`
  decides in them whether the mean is unique. Where it is not (`gap:0`, `det:neg`'s first four),
  svd_r's point on the circle of minimizers is not the same at every precision, so no rotation is
  stored (q = 0, which the metric weighs 0) and λ₁ = −λ₂ is set exactly; a singular value that is
  zero by M's rank is 0. `gap:0` and the half turns are sums of Hurwitz units (components 0, ±½,
  ±1), exact at both precisions. Cross-checks (`gen/check_chordal.py`): λ² against `mp.eigsy` of
  MᵀM/W², the sign of λ₁ against det M in rationals, R(q)ᵀM symmetric with eigenvalues Wλ, and q
  the top eigenvector of Σ wᵢqᵢqᵢᵀ/‖qᵢ‖² (`maths/svd3.md` PO.4(c)).
- **`so3_from_matrix`**: R is R(q) of the stratum's quaternion rounded to binary64, so not exactly
  orthogonal, and a scaled rotation for `q:nonunit`. The reference is the polar factor Q of the
  exact input (Higham's iteration X ← (X + X⁻ᵀ)/2, the nearest rotation in Frobenius norm), then q
  with R(q) = Q by q ← q(1, d/2) with d = vee skew(R(q)ᵀQ) (cubic), sign w > 0, else the first
  nonzero of x, y, z positive. A rotation by exactly π (`q:w0` rounds to a symmetric matrix) has
  w = 0 and either sign; |w| below 10⁻¹¹⁰ is that zero. `docs/NUMERICS.md` §11 scores `q`
  sign-free, so that sign is not read (`docs/decisions/0085`). After the quaternion strata,
  `matrix:exact`: the 24 signed permutation matrices of determinant +1, built from integers (R(q)
  of an mpf quaternion would leave residues that rounding keeps), whose references are exactly
  0, ±½, ±√½, ±1 to 30 digits. Then the `@f32` twin of every stratum, in the same order: the
  binary64 matrix rounded to binary32 (`theta:subnormal@f32` R(q) of its own decade's draw).

## SE_N(3)

Ids `sen3_<f>_n{1,2,3}`, one file per N. A tangent τ is the flat array `[φ; ρ₁; …; ρ_N]` (rotation
first, `docs/NUMERICS.md` §1); X is `q` (`[w, x, y, z]`) and `x = [x₁; …; x_N]`; both are hex floats.
A dense matrix is column-major in the tangent's order: column j is the image of the basis vector
e_j, m = 3 + 3N, `"shape":[m,m]`.

| Id | In | Out | Reference, from the definition |
|---|---|---|---|
| `sen3_exp` | `tau` | `q`, `x` | `mp.expm` of the (3+N)-square hat matrix [[φ^, ρ₁ … ρ_N], [0, 0]]: `x` is its translation block, `q` the quaternion series of `so3_exp` |
| `sen3_log` | `q`, `x` | `tau` | φ as `so3_log`; ρ_i solves J_l(φ) ρ_i = x_i, J_l the series of the same exponential's translation block. Each `q` is followed by −q, except w = +0 |
| `sen3_ad` | `q`, `x` | `Ad` | the images of the basis under σ ↦ (X σ^ X⁻¹)^∨, X = [[R(q/‖q‖), x], [0, I]], X⁻¹ from `mp.inverse` of R |
| `sen3_jr`, `sen3_jl` | `tau` | `J` | Σ (∓ad_τ)ⁿ/(n+1)! as dense m×m matrices; ad_τ is the images of the basis under σ ↦ [τ^, σ^]^∨ |
| `sen3_jr_inv`, `sen3_jl_inv` | `tau` | `J` | `mp.inverse` of the above, the blocks off the diagonal and the first block column exactly 0 |

- **Strata.** The θ strata at unit translation scale, minus `theta:dense` (a grid for the
  coefficients' switch points), 27; then 25 cells `rho:1e<e>/theta=<θ>`, e ∈ {−6, −3, 0, 3, 4} and
  θ ∈ {1e-8, 1e-4, 1e-1, 1, pi-1e-6} (fl(π − 10⁻⁶) as in `theta:pi-1e-k`), each with `rho_exp` e:
  52 strata. `sen3_log` and `sen3_ad`, which take a quaternion, also see `q:w0` (q = (+0, u): an
  angle of exactly π, the sign rule of `NUMERICS.md` §3.2, no −q) and `q:nonunit` (|q|² − 1 =
  ±2⁻⁴⁵) of `so3_log`, at unit translation scale: 54. `phi_of` and `quat_of` of `so3` turn
  (θ, axis) into φ and q; each ρ_i or x_i is a random direction at the stratum's scale, from the
  stream `rho<i>` of that stratum, so a file of N = 2 extends the records of N = 1. A random θ
  takes the first records of the stratum's stream; `theta:exact0` has φ = 0 and q = (1, 0, 0, 0),
  where a Log with `0/0` in it shows.
- **Samples.** `SEN3_SAMPLES` = 6 per stratum: an SE_N(3) file has 312 records; `ad` 324 and `log`
  642 (each `q` and its negative) with the two `q:*` strata. `PHASE1.md` §4.4's 64 would be 190
  MB, since each of `ad` and the four Jacobians is 5 dense matrices per record. 6 is a round
  budget trade-off, not the largest count that fits: the family is 18 of the 50 MB and about 12 of
  the 17 CPU-minutes of generation, the rest is left for the later phases' ids, and each further sample per stratum costs ~3 MB and ~2 CPU-minutes (one constant and a
  regeneration).
- **Dense inverses.** LU with pivoting leaves rounding residue in the blocks a dual matrix has no
  entry in, and the 150-digit recheck compares entrywise. `sen3.inverse` sets exactly those blocks
  to 0 (`sen3.structural_zero`, the pattern `check_sen3._dual` asserts) and keeps every other
  entry as the LU has it, down to `theta:subnormal`'s 1e-311: the 120- and 150-digit inverses
  agree on all of them.
- **Cross-checks** (`check_sen3.py`), all to 1e-100 of max(1, the largest entry): `exp`: R(q) is
  `mp.expm` of the 3×3 hat, x_i = J_l(φ) ρ_i, and Log(Exp τ) = τ. `log`: `so3_log`'s checks on φ,
  and `mp.expm` of the whole hat matrix returns X. `ad`: X Exp(t) X⁻¹ = Exp(Ad t) for one t, both
  sides `mp.expm`, X inverted whole. `jr`, `jl`: J_l = Ad_Exp(τ) J_r with Exp by `mp.expm`, against
  the other series; the inverses: J J⁻¹ = I against the series. Every dense output asserts the
  dual-matrix structure (`NUMERICS.md` §2.2): the blocks off the diagonal and the first block
  column are exactly 0, the diagonal blocks are one block. Not one check evaluates a block form of
  `NUMERICS.md` §5; `tests/test_sen3.py` compares the corpus functions to them.
- **`mp.logm`** of the (3+N)-square matrix is right to 1e-117 up to θ ≈ 2 and wrong near π (an
  imaginary part of order 1e4, 7e3 to 1.5e4 across the records of θ = π − 10⁻⁶, ρ = 10⁴), so it is
  a test cross-check only, as for `so3_log`.

## SE(3) charts (`docs/decisions/0060` decision 8)

`se3_<chart>_retract` and `se3_<chart>_local`, `<chart>` each of `screw`, `decoupled`, `world`
(`gen/charts.py`, `docs/maths/charts.md` §3): binary64 only, over `SEN3_STRATA`. A `retract` record
is `{q0, x0, tau}` with the stratum's twist and a base drawn from the stratum's own stream (a
Haar-random rotation, a unit-norm translation); `out` is the pose `{q, x}`. A `local` record is
`{q0, x0, q1, x1}`, `Y` the chart's own retract of the same twist rounded to binary64; `out` is
`{phi, rho}`, scored apart: `phi` with floor 1, `rho` with floor `‖x0‖`, since a nearby pair of poses
cancels and the answer's own size is the wrong denominator. No `mp.logm`: the rotation's `Log` is `gen.so3`'s geometric one. Cross-checks: a
`retract`'s answer goes back to its twist through the chart's `local` (and `screw`'s translation
matches `mp.expm` of the 4x4 hat), a `local`'s answer back to `Y` through the chart's `retract`.

## S² (`docs/decisions/0063`)

`s2_retract` and `s2_local` (`gen/s2.py`, `docs/maths/charts.md` CH.8–CH.9): a `retract` record is
`{n, delta}`, `out` the point `{m}`; a `local` record is `{n, m}`, `m` the reference retract of the
same `(n, delta)` rounded once, `out` the chart coordinates `{delta}`. Both read `n` normalized and
the frame of CH.8 with `ς = −1` iff the stored `n_z < 0`, so `±0` give one frame (`0063` decision
1). `local` is the minimal rotation's geometric `Log` projected on `B`, never `mp.logm` (decision 4).
Strata, 64 records each: `s2:nz0` (`n_z = +0` and `−0` alternately), `s2:near-antipode`
(`θ = π − 10^-k`, `k` in `1, 2, 3, 6, 9, 12`; `1` to `6` at binary32) and `s2:generic` (`θ`
log-uniform in `[1e-8, π − 0.1]`), then their `@f32` twins (`0067`), which round the same draws once
to binary32. Cross-checks: CH.9(a)'s closed form, `‖m‖ = 1` and the `local` round trip for a
`retract`; the `retract` round trip and decision 4's quaternion route through `gen.so3`'s `log` for a
`local`.

## Gaussians (`docs/decisions/0065`)

`gaussian_mahalanobis_se3` and `gaussian_mahalanobis_se23` (`gen/gaussian.py`,
`docs/maths/gamma-gaussian.md` GG.10–GG.13): a record is `{q0, x0, q1, x1, side, Sigma}`, the mean,
a point, `0` for a right Gaussian or `1` for a left one, and a symmetric `Sigma` of the tangent's
size; `out` is `{valid, d2}`, `valid` decided exactly as `chol`'s (an LDLᵀ in rationals) and `d2`
the residual's `δᵀ Σ⁻¹ δ` by `mp.lu_solve`, `0` where `valid` is `0`. The residual is the geometric
`Log` of `gen.sen3` (no `mp.logm`). The point is drawn from the record's own law and rounded, so
`d2` is a `χ²` draw. Strata: `gauss:right`, `gauss:left`, `gauss:corr-1e-{4,8}` (`{2,4}` at
binary32), `gauss:lever` (a left `Σ_L = Ad Σ_R Adᵀ` at `‖t‖ = 10³`, binary64 only),
`gauss:near-cut` (the residual's rotation in `[2.5, 3]`) and `gauss:indefinite`. Cross-check:
`d2` from the other side's residual and covariance (GG.10(a)), and `valid` from the eigenvalues of
the equilibrated `Sigma`.

## Splines (`docs/decisions/0116`)

Sixteen ids (`gen/spline.py`), one per output: `so3_spline_{value,vel,acc}` and their `_jac`,
`rn_spline_{value,vel,acc}` and their `_jac`, `se3_spline_{value,vel,acc}`, `rn_spline_gram`.

| Id | In | Out |
|---|---|---|
| `so3_spline_*` | `q` (4K, `w` first per control), `u`, `inv_h`; K = 4, 5, 6 | `q`; `omega` (ω h); `alpha` (ω̇ h²) |
| `so3_spline_*_jac` | as above | `jac`, 3 × 3K: `[J_0 … J_{K−1}]`, right Jacobians, column `3m + k` along `X_m Exp(ε e_k)`, scaled as the output |
| `rn_spline_*` | `p` (3K), `u`, `inv_h`; K = 2 … 6 | `p`; `v` (ṗ h); `a` (p̈ h²) |
| `rn_spline_*_jac` | as above | `k` (K): each control's `k I`, `b_m`, `ḃ_m h`, `b̈_m h²` |
| `se3_spline_*` | `q` (4K), `x` (3K), `u`, `inv_h`; K = 4, 5, 6 | `q`, `x`; `twist` (6, rotation-first body twist × h, its derivative × h²) |
| `rn_spline_gram` | `k`, `r`, `inv_h` | `g`, K × K |

- **Value**: `X_0 ∏ Exp(λ_j d_j)`, `λ_j` from Cox–de Boor's recursion in exact rationals, `d_j` the
  geometric `Log` of `gen.so3`/`gen.sen3`, never `mp.logm`; SO(3)'s `Exp` is mpmath's cosine and
  sine of the half angle, SE(3)'s `gen.sen3.exp`.
- **Derivatives** are in `u`, which is `h` (`h²`) times the time derivative: no output reads
  `inv_h`. `mp.diff` of the quaternion curve (and of `x`), formed into `2 vec(q* q')`,
  `2 vec(q* q'')`, `Rᵀx'` and `Rᵀx'' − ω × Rᵀx'`. A Jacobian is `mp.diff` in ε of the output at
  `X_m Exp(ε e_k)`. A factor whose weight vanishes at `u` to the output's order is left out, so the
  control it alone carries (the last, at `u = 0`) reads an exact 0, which the recheck can compare.
- **R^n** and **Gram** are exact rationals, rounded once.
- **Strata** (`PHASE1.md` §4.4): `inc:{generic,tiny,large,near-pi,mixed}`, `u:{0,half,1-ulp}`,
  `h:{1e-3,1e3}` (R^n: `inc:{generic,large,mixed}` and the same `u` and `h`), 6 records each with
  K cycling, 64 deep, then every `@f32` twin on the same streams. The controls are formed from the
  increments outward from an anchor and rounded at each step; an `@f32` twin with a tiny increment
  anchors it at one of `±1, ±i, ±j, ±k` (the origin for a point), where binary32 keeps it. The Gram
  strata are `h:2^-10`, `h:1`, `h:2^10`, one record per `(K, r)`, `r ≤ min(2, K − 1)`.
- **Cross-checks** (`gen/check_spline.py`), to 10⁻¹⁰⁰ of the output's size: §21's recursions
  (integer basis, Horner weights, `ω` and `ω̇`, the Jacobians' forward and backward passes) with the
  quaternion series and `atan2`'s `Log`; continuity across a knot to order `min(K − 2, 2)`; R^n's
  `Σ b_s p_s` and each `k` as an exact difference; the Gram's §21 sum exactly, symmetric rows
  summing to zero, and its 30 digits rounding to the exact value's binary64 and binary32.
- Cost: the SO(3) Jacobian files are the family's most, about 10 CPU-seconds a record.

## SO(2) and SE(2)

Ids `so2_exp`, `so2_log`, `se2_<f>`. A rotation is the unit complex `z = [c, s]`, an SO(2) tangent
the angle `theta`, an SE(2) tangent `tau = [theta; rho_x; rho_y]` (rotation first,
`docs/NUMERICS.md` §1), an element `X = (z, t)`. A dense matrix is 3×3, column-major in the
tangent's order, `"shape":[3,3]`.

| Id | In | Out | Reference, from the definition |
|---|---|---|---|
| `so2_exp` | `theta` | `z` | `mp.expm` of [[0, -θ], [θ, 0]] |
| `so2_log` | `z` | `theta` | the θ with \|θ\| ≤ π and Exp(θ) = z/\|z\|, by Newton's method on the complex series: θ += Im(conj(Exp θ) ẑ), so the error cubes |
| `se2_exp` | `tau` | `z`, `t` | `mp.expm` of the hat matrix [[0, -θ, ρ_x], [θ, 0, ρ_y], [0, 0, 0]] |
| `se2_log` | `z`, `t` | `tau` | θ as `so2_log`; ρ solves V(θ) ρ = t, V = Σ (θJ)ⁿ/(n+1)! the translation block of the same exponential (J the generator of rotations) |
| `se2_ad` | `z`, `t` | `Ad` | the images of the basis under σ ↦ (X σ^ X⁻¹)^∨, X = [[R(ẑ), t], [0, 1]], X⁻¹ from `mp.inverse` of R |
| `se2_jr`, `se2_jl` | `tau` | `J` | Σ (∓ad_τ)ⁿ/(n+1)!; ad_τ is the images of the basis under σ ↦ [τ^, σ^]^∨ |
| `se2_jr_inv`, `se2_jl_inv` | `tau` | `J` | `mp.inverse` of the above |

- **Strata.** `so2_*` see `SCALAR_THETA_STRATA`, each θ followed by its negative (0 has none): 3419
  records a file. `so2_log` takes z = (cos θ, sin θ) rounded componentwise, so |z| ≠ 1 by ~1e-16
  and the reference is that of z/|z|. `se2_*` see SE_N(3)'s 52 strata (`SE2_STRATA`, so
  `theta:dense` stays out for the same reason), `SE2_SAMPLES` = 8 records each, 416 a file: record
  i takes the i-th θ of the stratum's stream (a fixed θ repeats) with the sign (-1)ⁱ (`theta:exact0`
  stays +0), and a random direction on S¹ at the stratum's scale from the stream `rho` (`t` for
  `log` and `ad`). 8 is a budget trade-off (the nine ids are 2.3 MB), not the largest count that
  fits.
- **z = (-1, ±0), θ = π, is not sampled.** `NUMERICS.md` §6's `atan2(s, c)` gives π at s = +0 and
  -π at s = -0, and (-π, π] gives π at both, so only (-1, -0) is undecided. `so2.angle` refuses
  both: an `mpf` has no signed zero to tell them apart. No stratum reaches either (`theta:pi-1e-k`
  rounds cos θ to -1 but sin θ stays ≥ 1e-12); sampling (-1, +0) is listed as missing in
  `docs/PHASE1.md` §0.0.
- **No non-unit z.** No `q:w0` or `q:nonunit` analogue: the spec names none, and a stratum family
  is a record first. `so2_log`, `se2_log` and `se2_ad` renormalise z, but z is the rounded
  (cos θ, sin θ): `| |z|² - 1 | ≤ 1.4e-16` over their inputs, so a subject that skips the
  renormalisation errs by ~1 u and can pass.
- **Newton stops** at 1e-110 of |θ|, not of |Im z| as `so3.log_newton` does of |vec q|: near π the
  series of exp has an absolute error of 1e-120, which sin θ ≈ 1e-12 cannot bear.
- **No closed form** of `NUMERICS.md` §6 (V, α, β, `atan2`) is evaluated; it has none for the
  Jacobians yet. `tests/test_se2.py` compares Exp, Log and V⁻¹ to the closed forms and to
  `mp.atan2`, and J_r, J_l to what they mean, the derivative of `mp.expm`:
  Exp(τ + ε e_j)' = Exp(τ) (J_r e_j)^ = (J_l e_j)^ Exp(τ) (`NUMERICS.md` §1).
- **Structure**, asserted on every Jacobian and `Ad` (`check_se2._structure`): the first row is
  exactly (1, 0, 0) and the 2×2 block has the form p I + q J. `mp.inverse` leaves exactly 0 in the
  first row of all 832 series inverses in the corpus, so the SE_N(3) zeroing rule is not needed.
- **Cross-checks** (`check_se2.py`) to 1e-100 **of the size of the terms an entry sums**, not
  absolutely: at `theta:subnormal` angle-dependent entries are 1e-311 beside entries of 1, and an
  absolute 1e-100 would pass any of them. `so2_exp`: the complex series Σ (iθ)ⁿ/n! against
  `mp.expm`, |z| = 1. `so2_log`: |θ| ≤ π, `mp.expm` returns z/|z|. `se2_exp`: z as `so2_exp`,
  t = V ρ with V the series, Log(Exp τ) = τ. `se2_log`: `so2_log` on θ, `mp.expm` of the whole hat
  matrix returns t. `se2_ad`: the block is R(ẑ), X Exp(u) X⁻¹ = Exp(Ad u) for one u. `jr`, `jl`:
  J_l = Ad_Exp(τ) J_r, Exp by `mp.expm`, against the other series; the inverses: J J⁻¹ = I against
  the series.

## The routines D7 did not reach (`docs/decisions/0056`)

`solve_cubic`, `eig3`, `chol_n{3,6}`, `chol_solve_n{3,6}`, `quat_renormalize` and `real_*`: the
record's decision 1 fixes their fields and references, decision 2 their strata; `svd3`'s are
`0101` decision 8's, `nearest_rotation`'s `0102` decision 8's, `rq3`'s `0117` decision 9's and `eig_sym_n{4,9,16}`'s `0111`
decision 4's. Every one has
`@f32` strata, after all its binary64 ones, in the same order.

| Id | In | Out | Reference |
|---|---|---|---|
| `solve_cubic` | `a`, `b`, `c`, `d` | `re[3]`, `im[3]`, by (re, im) | the roots of the stored cubic (below) |
| `eig3` | `A` (3×3) | `lambda[3]` ascending, `V` (columns) | `mp.eigsy`; each column's largest component (the first of equals) positive |
| `eig_sym_n*` | `A` (n×n) | `lambda[n]`, `V`, `kappa[1]` | `eig3`'s at n; `kappa` κ₂ of the equilibrated A where A is exactly positive definite, else 0 (below) |
| `svd3` | `A` (3×3) | `U`, `sigma[3]`, `V` | `mp.svd_r`, sorted; U, V ∈ SO(3), σ₁ ≥ σ₂ ≥ \|σ₃\|, sign σ₃ = sign det A (below) |
| `rq3` | `M` (3×3) | `U` (3×3, zero below), `R`, `kappa_U`, `kappa_R` | RQ.1's construction (`docs/maths/rq3.md`), no mask (the metric reads the answer's against its own diagonal); the kappas RQ.6's norms, 0 where not unique (below) |
| `nearest_rotation` | `M` (3×3) | `R` (3×3) | U diag(1, 1, d) Vᵀ from `mp.svd_r`, d = sign det M in rationals (below) |
| `chol_n*` | `A` (n×n) | `valid[1]`, `L` | `valid` by an exact LDLᵀ; `mp.cholesky(A, tol=0)`, or zeros |
| `chol_solve_n*` | `A`, `b[n]` | `x[n]` | `mp.lu_solve` of the equilibrated system: x = D (DAD)⁻¹ D b, D = diag(A)^-1/2 |
| `quat_renormalize` | `q[4]` | `q[4]` | q/‖q‖ |
| `mat2_inverse_adj` | `A[2x2]` | `inv[2x2]`, `det` | adj(A)/det and det of the stored entries in rationals; `inv` zeros where det = 0 (`0061`) |
| `real_sqrt`, `real_cbrt`, `real_acos` | `x` | `value`, `d` | the function and its calculus derivative |
| `real_sin_cos` | `x` | `sin`, `cos`, `d_sin`, `d_cos` | the same |
| `real_atan2` | `y`, `x` | `value`, `d_y`, `d_x` | the same |
| `real_div` | `n`, `d` | `value`, `d_n`, `d_d` | the same |

| Id | Strata (binary64; `@f32`), records |
|---|---|
| `solve_cubic` | `cubic:distinct`, `double`, `triple`, `one-real`, `near-double-1e-{2,4,6,8}`, `one-real-p-small`, `coeff-scale-up`, `coeff-scale-down`, `one-real-small-root` (`0031`: x³ + x + q, |q| log-uniform in [1e-12, 1e-2], [1e-6, 1e-1] at f32); the same at f32. 64 each, 1536 |
| `eig3` | `eig:random`, `eig:gap-1e-k/bottom` k = 0…12 (0…6), then `/top`, `eig:triple`, `rank1`, `scale-up`, `scale-down`. 64, gaps 32; 1920 |
| `eig_sym_n*` | `eig:random`, `gap-1e-k/bottom` then `/top` k ∈ {1, 4, 8, 12} ({1, 3, 5}), `cluster-{2,3}`, `rank-def-{1,3}`, `graded-1e-k` k ∈ {4, 8, 16} ({4, 8}), `unit-diag-cond-1e-k` k ∈ {3, 6, 9, 12} ({2, 4}), `diagonal`, `identity-multiple`, `scale-up`, `scale-down`. 32, 16, 4 each at n = 4, 9, 16; 1376, 688, 172 |
| `svd3` | `svd:random` (32), `svd:gap-1e-k/bottom` then `/top`, k ∈ {1, 2, 4, 6, 8, 10, 12} ({1, 2, 4, 6}), `graded-1e-k` k ∈ {2, 4, 8, 12} ({2, 4, 6}), `col-graded` (32), `rank2`, `rank1`, `zero` (4), `rotation`, `near-rotation-1e-k` then `near-reflection-1e-k`, k ∈ {4, 8, 12} ({2, 4, 6}), `essential`, `ordering` (32), `scale-up`, `scale-down` (10^±70, 10^±12). 16 unless stated; 580 + 468 |
| `rq3` | `rq:random` (32), `diagonal`, `triangular`, `near-triangular-1e-k` k ∈ {4, 8, 12} ({2, 4, 6}), `near-identity-1e-3`, `parallel-1e-k` k ∈ {2, 4, 8, 12, 16} ({2, 4, 6, 7}), `row-graded`, `row-spread`, `col-graded`, `near-singular-1e-k` k ∈ {4, 8, 12} ({2, 4, 6}), `negative-det`, `rank-bottom`, `zero` (4), `rotation`, `scale-up`, `scale-down` (10^±70, 10^±12). 16 unless stated; 388 + 372 |
| `nearest_rotation` | `polar:near-1e-k` k ∈ {2, 4, 8, 12, 16} ({2, 4, 6}), `exact` (24), `scaled`, `random` (32), `reflection`, `cond-1e-k` k ∈ {4, 8, 12, 16} ({2, 4, 6, 8}), `rank2`, `non-unique`, `scale-up`, `scale-down` (10^±70, 10^±12). 16 unless stated; 296 + 264 |
| `chol_n*` | `chol:spd`, `cond-1e-{4,8,12}` (`{2,4,6}`), `diag-scale`, `indefinite`. 32 each, 384 |
| `chol_solve_n*` | the same without `indefinite`, 320 |
| `quat_renormalize` | `renorm:eta-2^-{27,30,40,52}` (`{12,16,20,23}`), `renorm:eta-edge`. 64 each, 640 |
| `mat2_inverse_adj` | `cond:1`, `cond:1e4`, `cond:1e8`, `cond:singular` (`0061`: s R(α) diag(1, 1/κ) R(β)ᵀ; [[x, 2^j x], [y, 2^j y]], exactly singular); at f32 the same without `cond:1e8` (κ > 1/u: `det` rounds to 0 on a nonsingular input), shared streams. 6 each, 42 |
| `real_sqrt`, `real_cbrt` | `x:1e{e}`, e ∈ {−300, −100, −10, −1, 0, 1, 10, 100, 300} ({−37, −10, −1, 0, 1, 10, 37}), `x:subnormal`. 64 each, 1152 |
| `real_sin_cos` | `x:tiny`, `small`, `moderate`, `large`, `near-k-pi/2`, 640 |
| `real_acos` | `x:interior`, `near+1`, `near-1`, `tiny`, 512 |
| `real_atan2` | `yx:generic`, `yx:ratio-1e-k` then `yx:ratio-1e+k`, k ∈ {8, 100, 300} ({4, 15, 30}), 896 |
| `real_div` | `nd:generic`, `nd:wide`, 256 |

- **Streams and rounding.** A `Drawn` stratum draws whole records. An `@f32` stratum whose range is
  its binary64 namesake's reads that stratum's streams and rounds the same 120-digit values once
  to binary32, never the binary64 ones; one whose range differs, or that has no namesake
  (`x:1e37@f32`), has its own. `cubic:coeff-scale-*` are `cubic:distinct`'s cubics, `eig:scale-*`
  `eig:random`'s matrices and `chol:diag-scale` `chol:spd`'s, read from those streams at both
  precisions and scaled at 120 digits before the one rounding. A symmetric matrix rounds its upper
  triangle and mirrors it.
- **Planted cubics.** A root or `a` is m·2^(e−6), 1 ≤ m ≤ 63 (six bits), e ∈ [−4, 4], the three roots
  sharing e: d = −a r₁r₂r₃ then has at most 24 bits, so every coefficient is exact at binary32 and
  the `@f32` records are the binary64 ones. `one-real` plants r, p as roots and q = m·2^(2e−8), p² < 4q. `near-double` draws |r|, |s|
  log-uniform in [2⁻⁴, 2⁴] (|s − r| ≥ max/4) and a planted `a`; at binary64 27 of the 64
  `1e-8` records round to a complex pair, at binary32 about half of `1e-4`…`1e-8`.
- **Cubic roots.** Real versus complex is the exact discriminant's sign. Zero: the rational roots in
  closed form. Otherwise `mp.polyroots(extraprec=300, maxsteps=500, error=True)`, its error
  estimate held to 16 eps (it reports eps once converged); a real root is snapped to the nearest
  fraction of denominator ≤ 2⁶⁴ and kept if it is a root in rationals (every planted root), and a
  complex pair beside a rational root comes from Vieta, exact but for one square root.
- **`eig3`.** `eig:gap` sets the pair's gap to exactly 10⁻ᵏ ‖λ‖₂ (a quadratic in the gap), the third
  eigenvalue h ∈ [¼, 1] beyond; `top` negates. `eig:triple` is c I itself (Q c I Qᵀ rounds to
  1e-121 off the diagonal). An exactly singular A has its zero eigenvalues set to 0.
- **`eig_sym_n*`.** A planted A is Q diag(λ) Qᵀ, Q n Householder reflections (`chol`'s), rounded
  once. `rank-def-r` is BBᵀ with an integer n × (n − r) B, exact at both precisions, its rank
  checked in rationals. `graded-1e-k` is D Â D, Â an equilibrated planted SPD, D geometric to
  10^(−k/2). `unit-diag-cond-1e-k` is a correlation matrix with the planted spectrum (Bendel and
  Mickey's rotations, Davies and Higham 2000). Zero eigenvalues are exact by the rank in rationals,
  and an exact null space of dimension ≥ 2 takes its rational RREF basis, orthonormalized, so the
  reference is one basis at every precision.
- **`svd3`.** A planted A is U diag(σ) Vᵀ, U and V Haar, rounded once. `svd:gap` sets the pair's
  gap to exactly 10⁻ᵏ ‖σ‖₂ (a quadratic in the gap), the pair's centre c ∈ [½, 1], the third
  c + g/2 + h beyond (h ∈ [¼, 1]) or a fraction ∈ [¼, ¾] of the pair below (`top`): every value
  positive, which a gap of ‖σ‖₂ itself cannot be, so k starts at 1. `graded` is σ = (1, 10⁻ᵏ, ½10⁻ᵏ),
  `col-graded` Gaussian B diag(1, 10⁻⁵, 10⁻¹⁰) (diag(1, 10⁻², 10⁻⁴)), `rank2` (1, σ₂ ∈ [¼, 1], 0),
  `essential` (s, s, 0), `ordering` diag(a, a, −a(1 + h)), h ∈ [¼, 4]; `near-reflection` is
  `near-rotation`'s R + 10⁻ᵏ G times diag(1, 1, −1), on its own streams. `zero` is ±0 by pattern:
  all +0, all −0, then alternating from +0 and from −0. The reference: (u₁, v₁) and (u₂, v₂) from
  `mp.svd_r`, sorted descending, each pair signed so u's largest component (the first of equals)
  is positive; u₃ = u₁ × u₂, v₃ = v₁ × v₂, σ₃ = u₃ᵀAv₃, which gives det U = det V = 1 and the sign
  of det A by construction. Singular values that are zero by the stored A's rank in rationals are
  0; at rank 1, u₂ and v₂ are u₁ and v₁ crossed with the axis of their smallest component, the
  same at every precision; at rank 0, U = V = I.
- **`nearest_rotation`.** Planted as `svd3`'s, rounded once; `polar:near` is `svd:near-rotation`'s
  draw on its own streams, `exact` `matrix:exact`'s 24 rotations (`0085`), `scaled` c R with c
  log-uniform in [10⁻³, 10³], `reflection` σ = (1, a, −ha), a ∈ [½, 1], h ∈ [⅛, ½) (det M/‖M‖³ >
  0.009, the reflect arm at both precisions), `cond` σ = (1, ½, ±10⁻ᵏ), + on even records and − on
  odd (det M/‖M‖³ = 0.36·10⁻ᵏ: k = 4 above τ = 2⁻²⁶ and 8 below; 2 above 2⁻¹² and 4 below at f32),
  `non-unique` σ = (1, a, −a), a ∈ [¼, 1]. `rank2` is X Yᵀ, X = [u₁, u₂] and Y = [v₁, v₂/2] on the
  grid 2⁻²⁶ (2⁻¹¹): its entries are exact, so the stored M is rank 2 in rationals. The reference
  sorts `mp.svd_r` descending; at det M = 0, d = det U det V, which leaves no sign of the null
  vectors in R. An M that is a rotation in rationals is R itself (svd_r leaves 1e-121 where a
  signed permutation is 0). An M whose nearest rotation is not unique (det M ≤ 0 and the two
  smallest eigenvalues of MᵀM equal, by the exact discriminant) is refused, since svd_r's point on
  the circle is not the same at every precision: `non-unique`'s rounding breaks its tie by
  1e-18…1e-16 (3e-9…4e-8), so its reference is the stored M's one nearest rotation.
- **`rq3`.** Planted as `svd3`'s, rounded once. `diagonal` and `triangular` are positive
  triangles (diagonal log-uniform in 10^±30, 10^±6 at f32), on which `rq3` is exact; `parallel`
  sets m₂ at angle 10⁻ᵏ from m₃, the last k at rounding; `rank-bottom` is m₂ = m₃/2 exactly. The
  reference is RQ.1's construction at 120 digits. Where m₂ and r₃ are dependent in rationals (or
  m₃ = 0), it completes R by `NUMERICS.md` §22's axis rule and stores both kappas 0, so the metric
  weighs the forward error 0. `kappa_U` and `kappa_R` are the 2-norms of RQ.6's 9×9 maps from
  `mp.svd_r`; they read only rows 2 and 3 of U⁻¹, so u₁₁ = 0 is no division.
- **`chol`.** Q is n Householder reflections, directions normalized Gaussians. `mp.cholesky`'s
  default refuses pivots below an absolute eps (all of `chol:diag-scale`'s, down to 1e-200), and
  `mp.lu_solve` pivots against ‖A‖₁ eps and loses cond(A) eps (1e400 eps there): hence `tol=0`,
  `valid` already being exact, and the equilibration. Every `chol_solve` A is asserted positive
  definite in rationals.
- **`quat_renormalize`.** Every stored q has |‖q‖² − 1| within `NUMERICS.md` §3.6's band, decided in
  rationals; a draw that rounding takes outside (only `eta-edge` can) is drawn again.
- **`real_*`.** `x:near-k-pi/2` is k π/2 rounded once, k = ⌊10^(5u)⌋. Signs alternate per record
  (`nd:*`: (n, d) cycles (+, +), (−, +), (+, −), (−, −); `yx:ratio-*` the quadrants). The larger of
  `yx:ratio-*`'s y, x is log-uniform in [10⁻³, 10³], so every partial is a normal number. Every
  output of these ids is finite and normal at its precision.
- **Cross-checks**, at 240 digits to 1e-100: `solve_cubic` each root's residual and Vieta's relations
  against the size of their terms, the count of real roots against the discriminant, a
  conjugate pair, multiple roots exact in rationals; `eig3` and `eig_sym_n*` ‖AV − VΛ‖ ≤ 1e-100 ‖A‖
  and ‖VᵀV − I‖ ≤ 1e-100, and `eig_sym`'s `kappa` 0 exactly off the positive definite cone, else
  `mp.eig`'s ratio to 1e-100; `svd3` ‖AV − UΣ‖ ≤ 1e-100 ‖A‖, ‖UᵀU − I‖, ‖VᵀV − I‖ and |det − 1| ≤ 1e-100,
  the ordering, and the sign of σ₃ against det A in rationals; `nearest_rotation` ‖RᵀR − I‖ and
  |det R − 1| ≤ 1e-100 and no nearer rotation among 50, 25 Haar and R turned by 10⁻ᵏ, k = 1…25;
  `rq3` ‖M − UR‖ ≤ 1e-100 ‖M‖, ‖RᵀR − I‖ and |det R − 1| ≤ 1e-100, U's structure and signs, u₁₁'s
  against det M in rationals, and where unique the kappas bounding, and RQ.6 matching to 1e-30, a
  central difference of the construction along a row-scaled random direction; `chol` `valid` against `mp.eigsy` of the equilibrated A (a congruence keeps
  the signs), L lower with a positive diagonal and ‖LLᵀ − A‖ ≤ 1e-100 ‖A‖; `chol_solve`
  ‖Ax − b‖ ≤ 1e-100 ‖A‖‖x‖; `quat_renormalize` ‖q'‖ = 1, every 2×2 minor of [q, q'], q'·q > 0.
  `real_*`: each derivative against `mp.diff` at h = 10⁻⁷⁰|x| to 60 digits, the precision raised
  until the difference's rounding is 60 digits under it; and identities to 100 digits: v² = x,
  2vd = 1; v³ = x, 3v²d = 1; sin² + cos² = 1, the Maclaurin series for |x| ≤ 1; the half-angle
  `atan2` form of `acos`, d²(1 − x²) = 1; `atan` by quadrant, y d_y + x d_x = 0,
  x d_y − y d_x = 1; vd = n, d d_n = 1, d d_d = −v.

## Coefficients

`coeff_k`, `coeff_a`…`coeff_e`, `coeff_cos_half`, `coeff_alpha` take θ; `coeff_r` takes `(n, w)`. Each is the
**raw** definition of `docs/NUMERICS.md` §4, never a rewrite (`a = (1 − cos θ)/θ²`,
`b = (θ − sin θ)/θ³`, `c = 1/θ² − (1 + cos θ)/(2θ sin θ)`, `d = (θ² + 2 cos θ − 2)/(2θ⁴)`,
`e = (2θ − 3 sin θ + θ cos θ)/(2θ⁵)`, `r = 2 atan2(n, w)/n`), extended analytically at its
removable singularity. `cos_half = cos(θ/2)`, the other half of `Exp`'s quaternion, is in no table
of `NUMERICS.md`; §3.1 has the series arm generate it alongside `k`, and `docs/decisions/0016`
item 1 names the id. It is the one of the three ids `docs/decisions/0015` (draft) P1.5 recommends
that is added first; α (`coeff_alpha`, `sin θ/θ`) follows with `docs/decisions/0062`, which makes it
public as `helicoid::sinc`. It has no committed series and no switch of its own (the kernel
evaluates it as `2k cos(θ/2)`), so it is in neither `coeff_series` nor `coeff_switch_ref`, and its
cross-check's second formulation is its own alternating series. β is not added. `out.value` is the coefficient at the exact input (binary64; binary32
in an `@f32` stratum). `out.d_branch` is its derivative with respect to the **branch variable** by
`mp.diff` at 120 digits, taken at the exact real θ² (not fl(θ·θ); the subject's own rounding of θ²
is part of what is measured), or n² at fixed w for `r`. The threshold sweep (`docs/PHASE1.md` §6)
compares `Dual<S, 1>` seeded on the branch variable against it.

Every coefficient id is 3420 records (`coeff_r` 3426): the binary64 strata, then their `@f32`
twins. `coeff_r` sees the θ strata as the unit quaternion of that angle,
`(n, w) = (sin θ/2, cos θ/2)` rounded to binary64, so n²/w² = tan²(θ/2) spans the decades θ² does (2.6e-25 … 4e24, and
2.5e-621 … 2.4e-619 in `theta:subnormal`): w > 0 throughout, w → 0 in `theta:pi-1e-k` (down to
5e-13; n is exactly 1 from k = 8, so those strata differ only in w), n = 0 in `theta:exact0`,
subnormal n in `theta:subnormal`. One stratum is its own: `q:w0`, `(n, +0)` for n = 1, 1e-3, 1e3
(PHASE1 §4.4's stratum name; θ = π exactly is no binary64 θ), where r = π/n and
d_branch = −π/(2n³): `Log` is scale-invariant (`NUMERICS.md` §3.2), so n ≠ 1 is a domain point, and
the norms exercise the 1/n and n⁻³ scalings. w < 0 is not sampled: `Log` flips it away, and
`r_inputs` and `r` refuse it.

## `coeff_series`

One record per coefficient (`k a b c d e r cos_half`, in that order), the committed Taylor series
the sweep and `helicoid::coeffs` are generated from (`docs/decisions/0004`):

```json
{"branch":"theta^2","coeff":"a","id":1,"prefactor":"1","series":["1/2","-1/24","1/720", …]}
```

Not a function-id file (`docs/PHASE1.md` §4.3): no `stratum`, `in` or `out`, and no hex-float
inputs; its manifest entry is `kind: "series"`. `value = prefactor · Σ series[j] · xʲ` in the branch
variable `x`; for `r`, `x = n²/w²`, prefactor `2/w`, and `d_branch = (2/w³) · Σ j · series[j] ·
xʲ⁻¹`. Sixteen terms, `"num/den"` strings, always with a denominator. Each series is mpmath's Taylor
expansion of the definition at 120 digits (`mp.taylor`), rationalized
(`Fraction.limit_denominator(10⁵⁰)`), reconstructed to 110 digits, and must equal an independent
exact derivation by power-series arithmetic on the Maclaurin series of sin, cos and atan
(`series.exact`), term by term; the leading four terms of `NUMERICS.md` §4 are asserted, never used
to produce data. `cos_half` (branch θ², prefactor 1) is in no table of `NUMERICS.md`: it is held to
the exact derivation alone. `verified` counts the series so verified; this file has no 150-digit
recheck.

## Cross-checks

Every `coeff_*` record is compared, at generation, to 100 digits, with (`check.py`):

- the committed rational series where the branch variable is ≤ `check.SMALL`, derived from
  `series.TERMS` (1e-8 for 16 terms) so that truncation stays 20 digits under the 100;
- a second formulation at 240 digits everywhere: `series.exact` summed (`k`, `a`…`e`, `cos_half`); a
  closed form and its calculus derivative (`r`, n > 0). An `@f32` record meets these at its rounded
  input, like any other.

Neither shares code with `mp.diff` on the definition. The 150-digit recheck still applies.

Every `so3_*` record is checked to 100 digits by a property that fixes its output without the
algorithm that produced it (`check.py`):

- `exp`, `log`: R(q) is `mp.expm` of the hat matrix, entries to 10⁻¹⁰⁰ and the skew part (which
  carries vec q) to 10⁻¹⁰⁰ of the off-diagonal size; R(q) is orthogonal with det +1; for `log`
  also the series residual (w > 0 side, to 10⁻¹⁰⁰ of |vec q|) and |φ| ≤ π.
- `act`: R(q/‖q‖) p is the sandwich q p q*. `from_matrix`: A = R(q) H with H symmetric positive
  definite, which pins the polar factor down.
- `jr`, `jl`: J_l = R J_r (`docs/NUMERICS.md` §1) against the other series; the inverses: J J⁻¹ = I
  against the series. The diagonal is held to 10⁻¹⁰⁰, the off-diagonal part to 10⁻¹⁰⁰ of the
  series' own size: at `theta:subnormal` J = I + 10⁻³¹⁰, and an absolute 10⁻¹⁰⁰ would pass any
  off-diagonal entry.
- `act` at `theta:subnormal` has no tiny part to check: Rp = p + O(10⁻³¹⁰) is p at the working
  precision (all 64 records), so 10⁻¹⁰⁰ is all its value carries.

## Decisions

- **Guard digits.** A definition that cancels is evaluated by `coeff.stable`: twice, at growing
  guard precision, until the two agree to the working precision (a result of exactly 0 counts as
  disagreement). 120 digits is the precision of the output (`PHASE1.md` §2): it absorbs the
  cancellation of θ ≥ 1e-12, while at `theta:subnormal` the definitions lose up to 4 · 310 digits
  and all five, `a`…`e`, evaluate to 0 at 120. `r` takes the same guard: the complex `atan` at the
  negative points of the `mp.diff` stencil is inexact at the working precision for small n.
  `mp.diff` and `mp.taylor` call the same evaluator at their own precision.
- **Analytic extension.** At branch value 0 the evaluator returns the definition at 2⁻²ᵖ (p the
  working precision in bits): the error is below the working precision. A stencil straddling 0 reaches
  negative x, where θ = √x is imaginary and the coefficients stay real; `r` continues `atan2(n, w)`
  as `atan(n/w)` there (w > 0).
- **Streams.** Every stratum draws from its own splitmix64 stream seeded by SHA-256 of
  `seed/stratum/purpose`; θ and axes are separate streams. Adding a function or stratum never
  reorders another's inputs. The seed is `"helicoid"` as a big-endian integer.
- **Rounding to binary64** is integer true division (correctly rounded, subnormals included), not
  `float(mpf)`.
- **Recheck.** At least 1% of every stratum, and at least one record of each, evenly spaced, is
  recomputed at 150 digits and must agree to 40 relative digits, or generation fails; the
  manifest's `rechecked` counts the records `recheck_stratum` checked.
- **Precision.** `Stratum.thetas` and `axes` draw at `precision.DPS` whatever `mp.dps` the caller
  set, so a stratum's inputs never depend on who drew it.
- **Identity.** `generator` in the manifest is a SHA-256 over the sorted (path, bytes) of
  `pyproject.toml`, `uv.lock`, `.python-version` and `gen/**/*.py`, not a git revision, which would
  change with every commit and cannot appear inside the commit it names. Any edit to those files
  changes the manifest, so the corpus is regenerated in the same PR.
- **Tests.** The unit tests regenerate a subset (`exact0`, `1e-6`, `q:w0` and their `@f32` twins,
  and one or two cheap strata of each 0056 family) serially and with two workers and compare it with the committed records: the worker count cannot change a
  byte. The whole corpus is regenerated once, and compared to the committed one byte for byte,
  manifest included, by `just corpus-check`; a second full regeneration inside the tests would
  only double its 18 CPU-minutes.
- **Parallel.** One task per (id, stratum), joined in catalogue order, so the bytes are those of a
  serial run whatever `--jobs` (`build_all`; default every core). `just corpus` is 18 CPU-minutes
  (`so3_log` and the SE_N(3) Jacobians the most, N = 3 at 80 CPU-seconds a file); the wall time
  is that over the free cores, and `just corpus-check` adds the generator's unit tests.

## Adding a function id

1. Write `evaluate(inputs) -> outputs` in a math module: exact binary64 inputs in, mpf (or lists of
   mpf) out, computed from the definition at the current `mp.dps`, with no dependence on the closed
   forms under test.
2. Add one `FunctionSpec` to `FUNCTIONS` in `gen/registry.py` with its strata and input builder;
   a new stratum family goes in `gen/strata.py` and needs a decision record first (`q:w0` and
   `q:nonunit` are `PHASE1.md` §4.4's).
3. Add a test against an independent computation and, where a second formulation exists, a
   `check` for `FunctionSpec`; run `just corpus`, and commit the result.
