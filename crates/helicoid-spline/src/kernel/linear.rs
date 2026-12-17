//! [`Linear`]: on Rⁿ the spline is the weighted sum of its controls (`0125`, `NUMERICS.md` §21).

use helicoid::{Jac, LieGroup, Rn, RnTangent, Tangent};
use helicoid_linalg::{Blend, Real};

use super::cumulative;
use super::imp::Imp;
use super::{Cumulative, Linear};
use crate::jacobian::{ControlJacobians, SplineSide};
use crate::order::{Order, ValidOrder};
use crate::segment::Kinematics;
use crate::weights::Weights;

/// The controls' coordinates `c_s = Log(X_s)`, and the cumulative segment of their differences
/// `d_j = c_j − c_{j−1}`, both formed once per segment.
#[derive(Clone, Copy, Debug)]
pub struct Seg<S: Real, const N: usize, const K: usize> {
    c: [RnTangent<S, N>; K],
    inc: cumulative::Seg<Rn<S, N>, K>,
}

impl<S: Real, const N: usize, const K: usize> Blend<S> for Seg<S, N, K> {
    #[inline]
    fn blend(m: S::Mask, t: Self, f: Self) -> Self {
        Self {
            c: <[RnTangent<S, N>; K]>::blend(m, t.c, f.c),
            inc: cumulative::Seg::blend(m, t.inc, f.inc),
        }
    }
}

/// A Jacobian sample on Rⁿ needs nothing beyond the segment: every `Ad` and `J⁻¹` is `I`.
#[derive(Clone, Copy, Debug)]
pub struct NoExtra;

impl<S: Real> Blend<S> for NoExtra {
    #[inline]
    fn blend(_m: S::Mask, _t: Self, _f: Self) -> Self {
        NoExtra
    }
}

impl<S: Real, const N: usize, const K: usize> Seg<S, N, K> {
    /// The anchored value `Exp(c_m + Σ_{s≠m} b_s (c_s − c_m))`, `m` the control of largest weight
    /// (`(K−1)/2` at odd `K`; at even `K`, `K/2 − 1` below `u = 1/2` and `K/2` from it on, the
    /// mirror's switch), the sum ascending in `s` from its first term.
    #[inline(always)]
    fn anchored(&self, b: &[S; K], u: S) -> Rn<S, N> {
        let about = move |m: usize| {
            let first = usize::from(m == 0);
            let mut acc = self.c[first].sub(&self.c[m]).scale(b[first]);
            for s in first + 1..K {
                if s != m {
                    acc = acc.add(&self.c[s].sub(&self.c[m]).scale(b[s]));
                }
            }
            self.c[m].add(&acc)
        };
        let tau = if K % 2 == 1 {
            about((K - 1) / 2)
        } else {
            S::branch(u.lt(S::lit(0.5)), || about(K / 2 - 1), || about(K / 2))
        };
        Rn::exp(&tau)
    }

    /// The derivatives by §21's recursion on `d_j`, so the cumulative form's to the bit; the value
    /// the anchored sum on the basis row `b`.
    #[inline(always)]
    fn kinematics<const D: usize>(&self, w: &Weights<S, K, D>, b: &[S; K]) -> Kinematics<Rn<S, N>>
    where
        Order<K>: ValidOrder,
    {
        let mut k = <Cumulative as Imp<Rn<S, N>>>::kinematics(&self.inc, w);
        k.value = self.anchored(b, w.u);
        k
    }
}

impl<S: Real, const N: usize> Imp<Rn<S, N>> for Linear {
    type Seg<const K: usize> = Seg<S, N, K>;
    type Extra<const K: usize, Sd: SplineSide> = NoExtra;

    #[inline]
    fn new<const K: usize>(window: &[Rn<S, N>; K]) -> Seg<S, N, K>
    where
        Order<K>: ValidOrder,
    {
        let c: [RnTangent<S, N>; K] = core::array::from_fn(|s| window[s].log());
        let mut d = [RnTangent::zero(); K];
        for j in 1..K {
            d[j] = c[j].sub(&c[j - 1]);
        }
        Seg {
            c,
            inc: cumulative::Seg::from_increments(window[0], d),
        }
    }

    #[inline(always)]
    fn value<const K: usize, const D: usize>(seg: &Seg<S, N, K>, w: &Weights<S, K, D>) -> Rn<S, N>
    where
        Order<K>: ValidOrder,
    {
        seg.anchored(&w.basis_rows(0)[0], w.u)
    }

    #[inline(always)]
    fn kinematics<const K: usize, const D: usize>(
        seg: &Seg<S, N, K>,
        w: &Weights<S, K, D>,
    ) -> Kinematics<Rn<S, N>>
    where
        Order<K>: ValidOrder,
    {
        seg.kinematics(w, &w.basis_rows(0)[0])
    }

    #[inline]
    fn extra<const K: usize, Sd: SplineSide>(
        _window: &[Rn<S, N>; K],
        _seg: &Seg<S, N, K>,
    ) -> NoExtra
    where
        Order<K>: ValidOrder,
    {
        NoExtra
    }

    /// Control `m`'s Jacobian is `k I`, `k = h⁻ʳ (Horner / (K−1)!)` of its mirrored basis row, for
    /// `r ≤ min(D, 2)`, on either side; a row that is not formed is zero. No backward pass.
    #[inline(always)]
    fn kinematics_jacobians<const K: usize, Sd: SplineSide, const D: usize>(
        seg: &Seg<S, N, K>,
        _extra: &NoExtra,
        w: &Weights<S, K, D>,
    ) -> (Kinematics<Rn<S, N>>, ControlJacobians<Rn<S, N>, K>)
    where
        Order<K>: ValidOrder,
    {
        let b = w.basis_rows(2);
        let id = <Rn<S, N> as LieGroup>::Jac::identity();
        let zero = id.scale(S::zero());
        let mut jac = ControlJacobians {
            value: [zero; K],
            vel: [zero; K],
            acc: [zero; K],
        };
        // Indexed loops, not `array::from_fn`, whose closures stay out of line (`0125`).
        for (r, row) in [&mut jac.value, &mut jac.vel, &mut jac.acc]
            .into_iter()
            .enumerate()
        {
            if r <= D && r < K {
                let h = w.inv_h_pow(r);
                for m in 0..K {
                    row[m] = id.scale(if r == 0 { b[r][m] } else { h * b[r][m] });
                }
            }
        }
        (seg.kinematics(w, &b[0]), jac)
    }
}
