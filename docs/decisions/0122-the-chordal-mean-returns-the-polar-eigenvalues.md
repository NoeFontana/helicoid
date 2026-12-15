# 0122: The chordal mean returns the polar eigenvalues

**Status:** ready
**Owner:** @NoeFontana
**Implementation:** (filled in as work lands)

## Context

A calibration consumer initializes a rig from per-frame relative rotations between two cameras:
many estimates of one rotation, each with a weight, and it needs one rotation and a statement of
whether averaging them was well posed. D1 forbids it to average rotations itself, and the ways to
get this wrong are not visible in its own tests:

- **The quaternion sign.** Summing $\pm q$ is the classic bug: $q$ and $-q$ are one rotation, and a
  sum of quaternions near the half turn cancels to nothing. Summing $R(q)$ is sign-free, since
  $R(q) = R(-q)$.
- **The tangent average.** Averaging $\mathrm{Log}$ of each sample is silently wrong across the cut
  at $\theta = \pi$.
- **The conditioning without its sign.** The chordal L2 mean
  $\bar R = \arg\min_{R\in\mathrm{SO}(3)}\sum_i w_i\lVert R_i - R\rVert_F^2$ is the nearest rotation to
  $M = \sum_i w_iR_i$ (since $\lVert R_i - R\rVert_F^2 = 6 - 2\operatorname{tr}(R^\top R_i)$), unique iff
  $\sigma_2 + d\sigma_3 > 0$, $d = \operatorname{sign}\det M$, and conditioned by
  $\lVert\dot{\bar R}\rVert_F \le 2\lVert\dot M\rVert_F/(\sigma_2 + d\sigma_3)$ (`maths/svd3.md` PO.3,
  `NUMERICS.md` §11's nearest-rotation metric). A consumer that calls `svd3(M)` and reads
  $\sigma_2 + \sigma_3$ has dropped $d$. Three half turns about orthogonal axes sum to $M = -I$:
  $\sigma = (1, 1, 1)$, $d = -1$, so $\sigma_2 + d\sigma_3 = 0$ and the mean is not unique. Read
  without $d$, the same input reports the best-posed mean there is.
- **A dispersion from the fold.** The weighted chordal residual is
  $\sum_i w_i\lVert R_i - \bar R\rVert_F^2 = 6W - 2\operatorname{tr}(\bar R^\top M)$, $W = \sum_i w_i$, and
  it is tempting to read it off the sum. It cancels $\theta^2$ relative for a cluster of spread
  $\theta$. A scratch harness (binary64, 16 rotations within $\theta$ of a random centre, 20 clusters
  per row, numpy's SVD for $\bar R$, mpmath at 60 digits from the stored rotations for the exact
  residual) measured its relative error at $6.0\times10^{-14}$ ($\theta = 10^{-1}$),
  $4.8\times10^{-12}$ ($10^{-2}$), $1.1\times10^{-7}$ ($10^{-4}$), $3.1\times10^{-4}$ ($10^{-6}$)
  and $5.0$ ($10^{-8}$, every digit gone), against at most $8.5\times10^{-16}$ for a second pass
  $\sum_i w_i\lVert R_i - \bar R\rVert_F^2$ over the same samples.

`helicoid` 0.0.14 ships both halves, `SO3::to_matrix` and `nearest_rotation` (`0102`), but not
the reading of the answer. Record `0049`'s test (`API.md` §6 question 8): three of the four failure
modes above are numerical choices with plausible wrong outputs, so the operation is `helicoid`'s.

## Decision

1. **The surface**, in `pub mod so3`:

   ```rust
   /// `(R̄, λ)`: the weighted chordal L2 mean of the samples and the eigenvalues, ascending, of
   /// the symmetric polar factor of `M/W`, `M = Σ wᵢ Rᵢ`, `W = Σ wᵢ`.
   pub fn chordal_mean<S: Real>(samples: impl IntoIterator<Item = (SO3<S>, S)>) -> (SO3<S>, Vec3<S>);
   ```

   A sample is a rotation and its weight, by value. The iterator reads rotations from wherever the
   caller keeps them, the rotation part of a pose it never copies out included (D2); there is no
   slice, no `&mut` (R2), no allocation. The sum is in the iterator's order, so it is deterministic
   and no hidden reordering exists to move a bit.

2. **What it computes** (`NUMERICS.md` §19 gains these lines):
   - $M = \sum_i w_iR(q_i)$ and $W = \sum_i w_i$, each entry accumulated in the iterator's order,
     $M_{jk} \leftarrow M_{jk} + w_i\,R_{jk}$ (a multiply then an add, no `mul_add`, D16), from
     `SO3::to_matrix`.
   - $\bar R$ = `SO3::from_matrix(&nearest_rotation(&M))`, both unchanged.
   - $P = \bar R^\top M$ from the matrix `from_matrix` read (`nearest_rotation`'s output), so that
     $H = \tfrac12(P + P^\top)$ is formed on one triangle and is symmetric exactly; $\lambda$ =
     `eig3_values(&H)` divided by $W$, entry by entry, with $W$ replaced by $1$ where $W \le 0$ (the
     safe argument, `0003`).

   In exact arithmetic $\lambda = (d\sigma_3, \sigma_2, \sigma_1)/W$ (`maths/svd3.md` PO.4), so
   $\lambda_1 + \lambda_2 = (\sigma_2 + d\sigma_3)/W$ is the conditioning of decision 2's
   projection without its units: $0 \le \lambda_1 + \lambda_2 \le 2$, $2$ when every sample with
   positive weight coincides, $0$ when the mean is not unique.

3. **No mask, no threshold.** No float is compared (R4, D5). An empty or all-zero-weight input gives
   $M = 0$, for which `nearest_rotation` returns the identity, and $\lambda = 0$ says the mean means
   nothing. A non-finite sample gives a NaN rotation and NaN $\lambda$, as `nearest_rotation` and
   `eig3_values` report one. The caller compares $\lambda_1 + \lambda_2$ with its own bound.

4. **Domain** (`NUMERICS.md` §12): every $w_i$ finite and non-negative, `debug_assert!`ed per
   sample (R6, D11). A negative weight is not a mean.

5. **Not a dispersion.** The rustdoc says the residual is a second pass with `rminus` (or the
   Frobenius distance) against $\bar R$, and never $6 - 2\operatorname{tr}$ of the returned $\lambda$
   (*Context*).

6. **Verification.**
   - **Corpus id `so3_chordal_mean`** at binary64 and binary32 (`@f32`, inputs exactly binary32).
     Inputs: $n$ unit quaternions and $n$ weights. Outputs: $\bar q$ and $\lambda$. Reference:
     `mp.svd` of the exact sum of the stored samples at 120 digits, with $d$; $\lambda$ from the
     same decomposition. Strata: `spread:0`, `spread:1e-8`, `spread:1e-4`, `spread:1e-1`,
     `spread:1` (radians about a random centre); `n:1`, `n:2`, `n:8`, `n:64`; `gap:1e-6` and
     `gap:0` (planted $\sigma_2 + d\sigma_3$); `det:neg` (the three half turns, and random
     $\det M < 0$ sums); `w:graded` (weight ratios to $10^{12}$); `qsign` (half the samples'
     quaternions negated). Metric: `NUMERICS.md` §11's nearest-rotation metric on $R(\bar q)$
     against the reference $\bar R$ with $M$ the exact sum of the stored samples, and $\lambda$ by
     forward error in $u$ (each $\lambda_k \in [-1, 1]$, floor 1).
   - **Oracle:** nalgebra's `UnitQuaternion::mean_of` (`runners/nalgebra`, `=0.35.0`), the top
     eigenvector of $\sum_i q_iq_i^\top$. That is the chordal L2 mean exactly, since
     $(q\cdot p)^2 = (1 + \operatorname{tr}(R(q)^\top R(p)))/4$ (PO.4(c)); it is unweighted, so it
     answers the strata whose weights are all equal. It `assert!`s on an all-zero sum and `expect`s
     its ten-iteration eigensolver to converge, so the runner reports a panic as no answer. It
     returns no $\lambda$: only $\bar q$ is compared.
   - **Seeded defects** (`just conformance --self-test`): the conditioning read from `svd3`'s
     $(\lvert\sigma_3\rvert, \sigma_2, \sigma_1)$ without $d$, caught on `det:neg`; the quaternions
     summed and normalized, caught on `qsign`.
   - **Reference twin (§14).** The composition of public functions:
     `SO3::from_matrix(&nearest_rotation(&M))` and `eig3_values` of $\tfrac12(P + P^\top)$, over
     $W$, with $M$ and $W$ summed in the iterator's order, **to the bit** at every `S`
     (`chordal_mean_matches_reference`). `helicoid` has a `reference` module, so the twin is
     `reference::chordal_mean`.
   - **Laws** (`laws.rs`, within the measured bound): equivariance, the mean of $\{QR_iQ'\}$ is
     $Q\bar RQ'$ and $\lambda$ is unchanged; idempotence, $n$ copies of one rotation return it with
     $\lambda = (1, 1, 1)$; invariance of $\bar R$ and $\lambda$ under a common scaling of the weights
     by a power of two, within the measured bound, not bit for bit: every sum and Newton step scales
     exactly, but `nearest_rotation`'s exit test, $\lVert X_{k+1} - X_k\rVert_F^2 \le 48u^2$, is
     absolute, so where $M$ or $2^kM$ is within it of a rotation (one sample, or a tight cluster at
     $W \approx 1$) the two stop a step apart. Measured over $10^6$ cases: 0.67% (`f64`) and 0.88%
     (`f32`) not bit for bit, at most $3.46u$ and $4.02u$.
   - **Bench row** `so3/chordal_mean_64` at both precisions, in `baseline/bench` with the release.

## Rationale

- **A function, not an accumulator type.** A struct with `zero`, `add(self, …)` and `mean` would
  serve a caller that pauses and resumes a sum, and no consumer does. The function is one item, has
  no state whose invariants (a non-negative running weight) need stating, and sees the weights, so
  it can return $\lambda$ without units. An IRLS caller reweights from its second-pass residuals and
  calls it again; the weights are the hook, and the loss stays downstream (`0009`).
- **$\lambda$ from the polar factor of the answer, not a second `svd3`.** `eig3_values` of
  $\bar R^\top M$ costs one Jacobi pass where `svd3` costs more, and it carries $d$ in its smallest
  eigenvalue with no sign convention to get wrong. It is insensitive to the error in $\bar R$ to
  first order (PO.4(b)): a rotation error $\varepsilon$ in $\bar R$ moves $\lambda$ by
  $O(\varepsilon^2)\lVert M\rVert$, so $\lambda$ is accurate to $O(u)$ absolutely even where $\bar R$
  is ill-posed.
- **Divided by $W$.** A bound in absolute units changes when a caller rescales its weights. $W$ is
  free to sum, the division rounds once per entry, and the result is the same number in every unit.
- **Not the Karcher mean.** The geodesic mean minimizes squared angles and is iterative. For the
  concentrated clusters an initializer sees the two agree closely; the chordal one has a closed
  form and a certified failure signal. It seeds a solve; it does not replace one.
- **Not robust.** An L1 or M-estimated mean is IRLS over this call (above).
- **Not Markley's $4\times4$ eigenproblem.** Same objective (PO.4(c)), but an `eig_sym::<4>` where
  `nearest_rotation` and `eig3_values` already ship with twins, and ten accumulators where this
  needs nine and $W$.
- **No compensated sum.** The sum's error is at most $(n - 1)u\sum_iw_i\lvert R_i\rvert$
  componentwise, which through PO.3 moves $\bar R$ by about $(n-1)u$ for a tight cluster:
  $10^{-13}$ rad at a thousand frames. Compensated or pairwise summation buys digits no initializer
  reads.

## Consequences

- `NUMERICS.md` §19 (decision 2), §12 (decision 4), §14 (the twin row) and `API.md` §3 (the
  `so3` rows) gain their lines in step 2.
- `maths/svd3.md` gains PO.4.
- One corpus id, `so3_chordal_mean`, with a `PHASE1.md` row, a coverage entry, an envelope row,
  the nalgebra runner's answer and two seeded defects; the corpus growth is reported against
  `0110`'s cap.
- No shipped function's body changes: every existing digest of `just determinism` stays.
- `PHASE6.md` §0.0 gains a row under §4 (calibration integration).

## Implementation plan

1. Generator id `so3_chordal_mean`, its strata, the §11 metric, the two seeded defects and the
   nalgebra runner entry, failing against an empty subject (`0006`). Verified by
   `just corpus-check` and `just conformance --self-test`, which catches both defects.
2. `so3::chordal_mean`, `reference::chordal_mean`, the `NUMERICS.md` and `API.md` lines, the laws
   and the bench row. Verified by `chordal_mean_matches_reference`, the three laws,
   `just conformance`, `just no-std`, `just wasm` and `just envelope` on the new id.

The release is the one that ships `0122`, `0123` and `0124` together, cut under `0100` after
`0124`'s last step.

## Further work

- A geodesic (Karcher) refinement from this seed, if a consumer names one.
- The accumulator form, if a consumer must pause and resume a sum.
