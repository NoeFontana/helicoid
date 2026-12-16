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
}

impl<S: Real, const K: usize, const D: usize> Blend<S> for Weights<S, K, D> {
    #[inline]
    fn blend(m: S::Mask, t: Self, f: Self) -> Self {
        Self {
            lambda: <[S; K]>::blend(m, t.lambda, f.lambda),
            dot: <[S; K]>::blend(m, t.dot, f.dot),
            ddot: <[S; K]>::blend(m, t.ddot, f.ddot),
            dddot: <[S; K]>::blend(m, t.dddot, f.dddot),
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
        }
    }
}

/// Every lane of `x` positive and finite (`x · 0` is NaN at `±inf`): `inv_h`'s domain (`0114`
/// decision 6).
pub(crate) fn finite_positive<S: Real>(x: S) -> bool {
    S::zero().lt(x).all() && (x * S::zero()).le(S::zero()).all()
}

/// Horner on `c_{K-1}, …, c_r`: a row of `Tables::ROWS[r]`, whose entries are integers below
/// `2^24` (`Tables::EXACT`), so `S::lit` is exact.
#[inline]
fn horner<S: Real, const K: usize>(u: S, c: &[i64; K], r: usize) -> S {
    let mut acc = S::lit(c[K - 1] as f64);
    for k in (r..K - 1).rev() {
        acc = acc * u + S::lit(c[k] as f64);
    }
    acc
}
