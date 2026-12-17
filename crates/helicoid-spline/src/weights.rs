//! The cumulative weights `λ`, `λ̇`, `λ̈`, `λ⃛` at one segment parameter (`NUMERICS.md` §21).

use helicoid_linalg::{Blend, Mask, Real};

use crate::order::{Order, Tables, ValidOrder};

/// The cumulative weights of a segment at `u`, up to derivative order `D`.
///
/// `D` (0 to 3) is the highest derivative formed. Rows above it read 0 and cost nothing, and
/// every evaluation takes its `D` from its weights, so a value-only caller forms `λ` alone
/// (`0114` decision 5). A row below `D` is the same operations at every `D` (`0120`). Slot 0 is
/// `λ_0 = 1`, `λ̇_0 = λ̈_0 = λ⃛_0 = 0`, which the cumulative form never multiplies by anything.
#[derive(Clone, Copy, Debug)]
pub struct Weights<S, const K: usize, const D: usize> {
    /// `λ_j(u)`.
    pub lambda: [S; K],
    /// `λ̇_j = h⁻¹ dλ_j/du`; zero when `D < 1`.
    pub dot: [S; K],
    /// `λ̈_j = h⁻² d²λ_j/du²`; zero when `D < 2`, and at `K < 3`, where the curve is linear.
    pub ddot: [S; K],
    /// `λ⃛_j = h⁻³ d³λ_j/du³`; zero when `D < 3`, and at `K < 4`, where the curve is at most
    /// quadratic and the row is not formed (`0120`).
    pub dddot: [S; K],
    /// The `u` the weights were formed at. The control Jacobians form the non-cumulative basis
    /// from it (`0125`), so a value-only caller never pays for it.
    pub u: S,
    /// The `h⁻¹` the weights were formed at, read with `u` (`0125`).
    pub inv_h: S,
}

impl<S: Real, const K: usize, const D: usize> Blend<S> for Weights<S, K, D> {
    #[inline]
    fn blend(m: S::Mask, t: Self, f: Self) -> Self {
        Self {
            lambda: <[S; K]>::blend(m, t.lambda, f.lambda),
            dot: <[S; K]>::blend(m, t.dot, f.dot),
            ddot: <[S; K]>::blend(m, t.ddot, f.ddot),
            dddot: <[S; K]>::blend(m, t.dddot, f.dddot),
            u: S::select(m, t.u, f.u),
            inv_h: S::select(m, t.inv_h, f.inv_h),
        }
    }
}

impl<S: Real, const K: usize, const D: usize> Weights<S, K, D>
where
    Order<K>: ValidOrder,
{
    /// The weights at `u`, for a knot spacing `h = 1 / inv_h`.
    ///
    /// Each row is Horner on the exact numerators of `0115`, then one division by `(K-1)!`, then
    /// the `h⁻¹` product: the order `NUMERICS.md` §21 states.
    ///
    /// # Domain
    ///
    /// `u` is finite; outside `[0, 1]` the polynomial extrapolates (R6). `inv_h` is finite and
    /// positive, checked by `debug_assert!`; it is not read when `D = 0`.
    #[inline]
    pub fn at(u: S, inv_h: S) -> Self {
        const { assert!(D <= 3, "Weights: D is 0, 1, 2 or 3") };
        let () = Tables::<K>::EXACT;
        let rows = &Tables::<K>::ROWS;
        let f = S::lit(Tables::<K>::FACTORIAL as f64);
        let mut lambda = [S::zero(); K];
        let mut dot = [S::zero(); K];
        let mut ddot = [S::zero(); K];
        let mut dddot = [S::zero(); K];
        lambda[0] = S::one();
        for j in 1..K {
            lambda[j] = horner(u, &rows[0][j], 0) / f;
        }
        if D >= 1 {
            debug_assert!(
                finite_positive(inv_h),
                "Weights::at: inv_h is finite and positive"
            );
            for j in 1..K {
                dot[j] = inv_h * (horner(u, &rows[1][j], 1) / f);
            }
        }
        // A row that is identically zero is not formed, so an overflowing `inv_hʳ` never meets it.
        if D >= 2 && K >= 3 {
            let inv_h2 = inv_h * inv_h;
            for j in 1..K {
                ddot[j] = inv_h2 * (horner(u, &rows[2][j], 2) / f);
            }
        }
        if D >= 3 && K >= 4 {
            let inv_h3 = inv_h * inv_h * inv_h;
            for j in 1..K {
                dddot[j] = inv_h3 * (horner(u, &rows[3][j], 3) / f);
            }
        }
        Self {
            lambda,
            dot,
            ddot,
            dddot,
            u,
            inv_h,
        }
    }

    /// The non-cumulative basis and its first two derivatives in `u`, without `h⁻ʳ`:
    /// `row[r][s] = (d/du)ʳ b_s(u)` at `self.u`, `s = 0 … K−1`, for `r ≤ min(D, top)` (`0125`). A
    /// row above it reads 0, and so does `r = 2` at `K < 3`, which is not formed.
    ///
    /// Below `u = 1/2`, Horner at `u` on row `s` of `Tables::BASIS[r]`; from `1/2` on, the
    /// mirror `b_s(u) = b_{K−1−s}(1 − u)`: Horner at `1 − u` (exact on `[1/2, 2]`) on row
    /// `K − 1 − s`, negated for odd `r`. On the segment the argument is then at most `1/2`, so no
    /// row cancels as `u` nears 1. Each entry is Horner, then one division by `(K−1)!`, as
    /// [`Weights::at`]'s; the choice is `lt` and `select`, not a branch.
    #[inline(always)]
    pub(crate) fn basis_rows(&self, top: usize) -> [[S; K]; 3] {
        let () = Tables::<K>::EXACT;
        let rows = &Tables::<K>::BASIS;
        let f = S::lit(Tables::<K>::FACTORIAL as f64);
        let direct = self.u.lt(S::lit(0.5));
        let x = S::select(direct, self.u, S::one() - self.u);
        let mut b = [[S::zero(); K]; 3];
        for (r, row) in b.iter_mut().enumerate() {
            if r > D || r > top || K <= r {
                continue;
            }
            // An indexed loop, not `array::from_fn`: its closure stays out of line once two
            // kernels call this, and the rows come back through memory.
            let mut a = [S::zero(); K];
            for (s, e) in a.iter_mut().enumerate() {
                *e = horner(x, &rows[r][s], r) / f;
            }
            for s in 0..K {
                let mirrored = if r % 2 == 1 {
                    -a[K - 1 - s]
                } else {
                    a[K - 1 - s]
                };
                row[s] = S::select(direct, a[s], mirrored);
            }
        }
        b
    }

    /// `h⁻ʳ` for `r = 1, 2`, formed as [`Weights::at`] forms it: `h⁻¹`, `h⁻¹h⁻¹`.
    #[inline(always)]
    pub(crate) fn inv_h_pow(&self, r: usize) -> S {
        let h = self.inv_h;
        if r == 1 {
            h
        } else {
            h * h
        }
    }
}

/// Every lane of `x` positive and finite (`x · 0` is NaN at `±inf`): `inv_h`'s domain (`0114`
/// decision 6).
pub(crate) fn finite_positive<S: Real>(x: S) -> bool {
    S::zero().lt(x).all() && (x * S::zero()).le(S::zero()).all()
}

/// Horner on `c_{K-1}, …, c_r`: a row of `Tables::ROWS[r]` or `Tables::BASIS[r]`, whose entries
/// are integers below `2^24` (`Tables::EXACT`), so `S::lit` is exact.
#[inline]
fn horner<S: Real, const K: usize>(u: S, c: &[i64; K], r: usize) -> S {
    let mut acc = S::lit(c[K - 1] as f64);
    for k in (r..K - 1).rev() {
        acc = acc * u + S::lit(c[k] as f64);
    }
    acc
}
