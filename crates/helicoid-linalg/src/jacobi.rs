//! Shared Jacobi rotation helper (`docs/NUMERICS.md` §17, decisions `0081`, `0084`, `0101`,
//! `0111`).

use crate::real::Real;
use crate::scale::smallest_normal;

/// The rotation annihilating `a_pq` (`NUMERICS.md` §17): `(ta, c, s, c^2, t)`. `svd3` calls it on
/// the Gram block of two columns (`0101`).
///
/// `h = sqrt(d^2 + w2)`, `den = |d| + h`, `t = w / den`, `ta = t a_pq = sign(d) (w2 / 2) / den`,
/// `c^2 = den / 2h`, `s = c t`. `ta` is read from `w2`, the square the root saw, not from `a_pq`:
/// the diagonal then moves by exactly the block's eigenvalue shift for that root (`0084`).
/// Below the smallest normal `d^2 + w2` is `1` under the root and `c = 1` (the safe argument,
/// `0081`): that arm rotates by about `w`, a block below `2^-383 |A|` (`f64`), `2^-31 |A|` (`f32`)
/// inside the window.
#[inline(always)]
pub(crate) fn angle<S: Real>(d: S, apq: S, w2: S) -> (S, S, S, S, S) {
    let (one, two, half) = (S::one(), S::lit(2.0), S::lit(0.5));
    let tiny = smallest_normal::<S>();
    let sgn = one.copysign(d);
    let h2 = d * d + w2;
    let small = h2.lt(tiny);
    let h = S::select(small, one, h2).sqrt();
    let den = d.abs() + h;
    let t = two * apq * sgn / den;
    let c2 = den / (h + h);
    // `c2` is at least 1/2 in both arms, so its root is safe. The select sits after the root:
    // `select(..).sqrt()` here crashes rustc 1.98.1's LLVM (`0084`).
    let c = S::select(small, one, c2.sqrt());
    (
        sgn * (half * w2) / den,
        c,
        c * t,
        S::select(small, one, c2),
        t,
    )
}
