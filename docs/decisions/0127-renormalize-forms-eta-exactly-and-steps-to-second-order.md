# 0127: `renormalize` forms η exactly and steps to second order

**Status:** ready
**Owner:** @NoeFontana
**Implementation:** (filled in as work lands)

## Context

`Quat::renormalize` (and `SO3`, `SEn3`, `Sim3::renormalize`, which delegate to it bit for bit) took
the first-order Newton step $q \leftarrow q\,(3 - s)/2$, $s = \lVert q\rVert^2$, $\eta = s - 1$
(`NUMERICS.md` §3.6, `docs/maths/so3.md` SO.14(a)). Its corpus id `quat_renormalize` (`0056`) has
nalgebra 0.35's `Unit::renormalize_fast` as oracle. The deep tier (`0088`, 64 records per stratum)
read helicoid's maxima above nalgebra's, though not significantly ("unresolvable"): `eta-2^-27`
1.41 against 1.01 `u`, `eta-2^-30` 1.56 against 0.98, `eta-2^-40` 1.23 against 1.15,
`eta-2^-12@f32` 1.47 against 1.23.

**The gap is one summation order.** nalgebra computes `q · (0.5 · (3 − s))`, the same step, with
$s = (x^2 + z^2) + (y^2 + w^2)$ where helicoid summed $((w^2 + x^2) + y^2) + z^2$. With nalgebra's
order the old step reproduced nalgebra on 50 000 of 50 000 draws, bit for bit.

**Protocol.** A scratch crate outside the workspace, with path dependencies on this checkout and on
`nalgebra = "=0.35.0"` (`default-features = false, features = ["std"]`), answering as
`runners/nalgebra` answers. Inputs: the generator's own `gen.quat` draws (a Haar quaternion scaled to
$\eta = \pm2^{-k}$, rounded once), 5000 per stratum under a seed of its own, all ten strata. Score:
§11's metric for this id, $\lVert\hat y - q/\lVert q\rVert\rVert_2/u$, the reference in mpmath at
60 digits from the stored input. "Floor" is $q/\lVert q\rVert$ correctly rounded componentwise, which
minimizes every component's error and so the norm: no answer in the format reads lower. Paired:
helicoid better / tie / nalgebra better, per draw.

| stratum | old step: max / p99 / mean | nalgebra: max / p99 / mean | paired | floor max |
|---|---|---|---|---|
| `eta-2^-27` | 1.553 / 1.125 / 0.478 | 1.389 / 1.075 / 0.473 | 0.026 / 0.944 / 0.030 | 0.812 |
| `eta-2^-30` | 1.647 / 1.017 / 0.450 | 1.292 / 0.972 / 0.443 | 0.025 / 0.940 / 0.035 | 0.821 |
| `eta-2^-40` | 1.693 / 1.061 / 0.451 | 1.274 / 0.965 / 0.439 | 0.020 / 0.944 / 0.036 | 0.774 |
| `eta-2^-52` | 1.633 / 1.407 / 0.694 | 1.622 / 1.382 / 0.690 | 0.083 / 0.832 / 0.084 | 0.862 |
| `eta-edge` | 2.896 / 2.072 / 0.634 | 2.635 / 2.037 / 0.637 | 0.046 / 0.916 / 0.038 | 0.783 |
| `eta-2^-12@f32` | 1.787 / 1.299 / 0.552 | 1.583 / 1.276 / 0.548 | 0.027 / 0.938 / 0.035 | 0.797 |
| `eta-2^-16@f32` | 1.388 / 1.037 / 0.450 | 1.388 / 0.978 / 0.445 | 0.024 / 0.942 / 0.034 | 0.811 |
| `eta-2^-20@f32` | 1.420 / 1.041 / 0.449 | 1.531 / 1.001 / 0.443 | 0.026 / 0.939 / 0.034 | 0.768 |
| `eta-2^-23@f32` | 1.621 / 1.385 / 0.701 | 1.566 / 1.395 / 0.707 | 0.094 / 0.824 / 0.082 | 0.845 |
| `eta-edge@f32` | 2.094 / 1.767 / 0.949 | 2.010 / 1.772 / 0.943 | 0.060 / 0.869 / 0.071 | 0.794 |

The two agree on 82–94% of draws and each wins about 3%; the maxima differ by which tail draws
each order happens to hit. Both sit 0.5 to 2 `u` above the floor.

**The four errors of the first-order step** `q · fl((3 − s)/2)`, in `u`:

1. *Truncation* $\tfrac38\eta^2$ of $\lVert q'\rVert - 1$: 0.19 at $2^{-27}$, 0.375 at
   $2^{-12}$ (`f32`), 0.50 at both edges.
2. *The sum of squares*: four rounded squares and three sums, the last near 1, where the spacing
   doubles once $s \ge 1$: $s$ errs by up to about $3u$, and $q'$ inherits half. Only this term
   differs between helicoid and nalgebra.
3. *The multiplier*: for $\eta < 0$, $k > 1$ and $3 - s \in (2, 2.5]$, both round: $k$ errs by up
   to $u$.
4. *The product*: half an ulp per component. That is the floor.

## Decision

1. **The step** (`NUMERICS.md` §3.6, `docs/maths/so3.md` SO.14(b)): $q \leftarrow q - q\,h$,
   $h = \eta\,(\tfrac12 - \tfrac38\eta)$. The multiplier $1 - h$ is the second-order Taylor
   polynomial of $(1 + \eta)^{-1/2}$, $(15 - 10s + 3s^2)/8$. $q\,h$ is subtracted, never $q$
   multiplied by a rounded $1 - h$ (error 3 goes). For every $\eta$,
   $\lVert q'\rVert^2 - 1 = \tfrac58\eta^3 - \tfrac{15}{64}\eta^4 + \tfrac9{64}\eta^5$ exactly
   (error 1 drops to $\tfrac5{16}\lvert\eta\rvert^3$).
2. **$\eta$ formed exactly** (error 2 goes). Each component $c$ is split on a fixed grid:
   $h_c = (c + \sigma) - \sigma$, $l_c = c - h_c$, with $\sigma = 3\cdot2^{26}$ (`f64`, grid
   $2^{-25}$) or $3\cdot2^{11}$ (`f32`, grid $2^{-11}$), chosen by `Real::PRECISION` through `S::lit`
   as `unit_tolerance` chooses its literal (no `Real` method is added). Both are exact for
   $\lvert c\rvert < 2^{26}$ ($2^{11}$). Then
   $\eta = \big((h_w^2 + h_x^2) + ((h_y^2 + h_z^2) - 1)\big) + \big(((c_w + h_w)l_w + (c_x + h_x)l_x) + ((c_y + h_y)l_y + (c_z + h_z)l_z)\big)$:
   the first sum is exact (integers times the grid's square, below $8$ or $4$), the second is
   $\sum(c^2 - h^2)$, at most $2^{-24}$ ($2^{-10}$) in all, so its rounding is about $2^{-22}u$
   ($2^{-8}u$) of $\eta$ (SO.15(d)). No `mul_add`; the same bits on every target (D16).
3. **The band.** $\tfrac58\lvert\eta\rvert^3 \le u$ iff $\lvert\eta\rvert \le 2^{-17.44}$ (`f64`) or
   $2^{-7.77}$ (`f32`), 8.85 and 4.02 binades wider than the first-order step's $2^{-26.29}$ and
   $2^{-11.79}$ (SO.15(a)). Inside the **drift band** (those old numbers, which stay `0058`'s carried
   domain and `0056`'s strata) the result is $q/\lVert q\rVert$ correctly rounded but where a
   component lies within about $2^{-22}u$ ($2^{-8}u$) of a midpoint.
4. **Outside the band** (§12): $1 - h \ge \tfrac56$ for every $\eta$, so $q$ is never zeroed or
   reversed. That replaces "$0$ at $\lVert q\rVert^2 = 3$, reversed beyond". Repeated steps converge
   from every $\lVert q\rVert^2 \in (0, \tfrac73)$, cubically with constant $\tfrac58$, and grow $q$
   from $\tfrac73$ on, the repelling fixed point where $1 - h = 1$ (SO.14(b)). A NaN or infinite
   component gives NaN in every component. Past the overflow of $\lVert q\rVert^2$ nothing is
   finite. The zero quaternion gives zero.
5. **`Dual`.** The lead $(c + \sigma) - \sigma$ carries $\mathrm dc$ and $l = c - h$ carries none,
   so $\mathrm d\eta = 2\sum c_i\,\mathrm dc_i$, and the lanes are the derivative of the step
   $q\,(1 - h(\eta))$, not of a constant. Test `renormalize_differentiates_the_step`
   (`Dual<f64, 4>`, `Dual<f32, 4>`, $\lvert\eta\rvert$ from $2^{-40}$ to $\tfrac12$, against
   $\partial q'_i/\partial q_j = \delta_{ij}(1 - h) - 2q_iq_jh'(\eta)$).
6. **The twin** (§14): `reference::renormalize`, $q\,(1 - h)$ with $\eta$ from `norm_sq` and
   $1 - h$ rounded; proptest `renormalize_matches_reference` (values at both precisions and the
   `Dual<f64, 4>` lanes). The step stays a primitive scored by `quat_renormalize`.
7. **`S2::renormalize` keeps the first-order step.** It has no corpus stratum to measure a change
   against (`0006`), so carrying the step over is further work. Its rustdoc and §12 row no longer
   say "the quaternion's step".

## Rationale

Three formulations were measured on the protocol above, 5000 draws per stratum. Cost is the
consumer's loop that `.claude/rules/numerics.md` asks for: a chain `q ← q · dq`, renormalized every
step (latency), and 1024 independent products, each renormalized (throughput). Each variant is one
binary (`lto = "fat"`, one codegen unit), run interleaved 11 times pinned to one core (`taskset`).
Medians in ns per step, on a shared host (load 14–16; the decided form's re-run at load 33 read the
same ratios).

| option | max, `f64` strata (`u`) | max, `f32` strata (`u`) | latency `f64` / `f32` | throughput `f64` / `f32` |
|---|---|---|---|---|
| old step | 1.55–2.90 | 1.39–2.09 | 11.60 / 11.41 | 3.82 / 3.07 |
| A. nalgebra's sum order | nalgebra's, bit for bit | nalgebra's | 1.00× (fewer dependent adds) | 1.00× |
| B. $((w^2{+}x^2){-}\tfrac12) + ((y^2{+}z^2){-}\tfrac12)$, second-order $q - qh$ | 1.08–1.21 | 1.09–1.23 | 1.12–1.13× / 1.14× | 1.16–1.17× / 1.06–1.10× |
| **C. exact $\eta$, second-order $q - qh$** (decided) | **0.774–0.862, the floor** | **0.768–0.845, the floor** | 1.35–1.39× / 1.32–1.37× | 1.59–1.66× / 1.28–1.40× |

- **A** ties nalgebra and cannot beat it.
- **B** beats nalgebra's maxima on every stratum, but by as little as 0.08 `u` (`eta-2^-30`, `f64`).
  That is a tail margin, not a bound, and B still costs 6–17%.
- **C** is $q/\lVert q\rVert$ correctly rounded on 100% of the 25 000 binary64 draws and 99.92–100% of
  the binary32 ones, so its maxima *are* the floor's. Outside the corpus, 2000 draws each, it stays
  at the floor through $\eta = 2^{-20}$ (`f64`, where the old step reads 3073 `u`) and $2^{-10}$
  (`f32`), and is within $\tfrac12u$ of it at the new band's edge.

**C is decided (owner's choice).** It reaches the format's floor on every stratum at both
precisions. It widens the accurate band by about 9 binades (`f64`) and 4 (`f32`), which matters
more than the cost: §3.6 renormalizes rarely, about once per $10^4$ products at the vouched bound, so
a consumer pays the extra $\approx 4$ ns per call, not per product. And $1 - h > 0$ for every $\eta$
removes a sign reversal: the old step zeroed $q$ at $\lVert q\rVert^2 = 3$ and reversed it beyond.

**The cost is real and is stated.** In the worst consumer, one that renormalizes after every
composition, the step costs +35–39% in the latency loop and +28–66% in the throughput loop (the
table's ranges over two equivalent arrangements). Re-measured with the shipped
`Quat::renormalize` against the old body, 15 interleaved runs: latency 12.21 → 16.56 ns (`f64`,
1.36×), 11.42 → 15.83 ns (`f32`, 1.39×); throughput 3.88 → 6.19 ns (1.59×), 3.11 → 4.31 ns (1.38×).
The latency is the chain grid split → remainder → sum → polynomial → product → subtraction, about
16 cycles longer than the old one. Writing the output as $q - (q\eta)(\tfrac12 - \tfrac38\eta)$ to
shorten it moved nothing beyond noise.

Rejected besides A and B (maxima over the ten strata): the second-order term alone on the old sum
(1.38–1.79, no better than nalgebra); $q - q\,h$ alone, any of three sum orders (1.29–2.09); exact
$\eta$ with the rounded multiplier $q\cdot\mathrm{fl}(1 - \eta/2)$ (1.13–2.01, error 3 left); widening $\eta$ to binary64 for `f32`
(not generic over `S: Real`, breaks `Dual<f32, N>`); a sqrt and a division ($q/\lVert q\rVert$ by
`from_wxyz_normalized`: two roundings, no better, and not a drift repair).

## Consequences

- **Bits change** for `Quat::renormalize` and the three methods delegating to it, so on the corpus
  only `quat_renormalize` moves: no other shipped output calls the step. Its committed rows
  (`committed_linalg`, `0056` decision 5) are re-recorded: binary64 0.593–0.715 `u` (from
  1.23–2.05), binary32 0.626–0.725 (from 0.97–1.75).
- **The drift band keeps its numbers.** $2^{-26.29}$ and $2^{-11.79}$ stay `0058`'s carried domain,
  `0056`'s strata, `S2`'s band and every statement of a band in `0027`, `0044`, `0049`, `0058` and
  `0063`. Each such statement remains true of the new step, which normalizes on a band containing
  it; their "zero at $\lVert q\rVert^2 = 3$, reversed beyond" is replaced by decision 4.
  `from_wxyz_unchecked`'s $2^{-40}$ ($2^{-16}$) is now 22.6 (8.2) binades inside the step's band.
- **Closed forms in tests**: `renormalize_converges_cubically` replaces the quadratic check,
  `renormalize_hand_case` replaces the old golden ($1.25 \mapsto 8575/8192$;
  $(\tfrac12, \tfrac12, \tfrac12, 0) \mapsto \tfrac{147}{256}$, $\eta' = -\tfrac{709}{65536}$), and
  `the_step_is_defined_for_every_input` pins decision 4. Bounds are re-measured at twice the worst:
  the `step` law 3.00 and 1.62 `u` (from 5.00 and 3.73), the derivative 7.00 and 2.98 `u`, the twin
  2.00, 2.00 and 7.00 `u` on the lanes.
- **The oracle row**: nalgebra's step is now a different formula, the first-order one (SO.14(a)).
  The runner is unchanged but for its comment.

## Implementation plan

1. `Quat::renormalize` per decisions 1–4; `reference::renormalize`; the tests of decisions 5–6 and
   of *Consequences*; `NUMERICS.md` §3.6, §8, §12, §14; `docs/maths/so3.md` SO.14–SO.15 and the
   pages citing them; `committed_linalg`'s rows. No stratum changes and the corpus is not
   regenerated. Verified by `just test`, `just lint`, `just doc`, `just msrv`,
   `just no-std`, `just wasm`, `just conformance` (and `--self-test`), `just determinism` (only
   `quat_renormalize` digests move), `just oracle-nalgebra`, `cargo xtask envelope`.

## Open questions

None.

## Further work

- `S2::renormalize` on the same step (needs a corpus stratum first, decision 7).
- Strata beyond the drift band, for example $\eta = \pm2^{-20}$ (`f64`) and $\pm2^{-9}$ (`f32`), to
  cover the widened band on the corpus. That is a generator change, so the corpus is regenerated.
  The same regeneration should reword `gen/quat.py`'s docstring, which still calls the scored step
  "the Newton step" and §3.6's band "the band". Any edit under `gen/` moves the manifest's
  `generator` hash (`just corpus-verify`), so it waits for a regeneration rather than forcing one.
- Whether `0058`'s carried domain should widen with the step's band. Its first-order error statements
  for `log`, `act`, `to_matrix` and `geodesic` were measured to $2^{-26.29}$ only.
