//! One segment of a uniform B-spline: value and kinematics (`NUMERICS.md` §21).

use core::fmt;

use helicoid::LieGroup;
use helicoid_linalg::{Blend, Real};

use crate::kernel::imp::Imp;
use crate::kernel::SplineGroup;
use crate::order::{Order, ValidOrder};
use crate::weights::Weights;

/// The value of a spline and its right-trivialized derivatives at one `u`.
///
/// `vel` is `(X⁻¹ dX/dt)^∨`, `acc` its time derivative and `jerk` its second: body rate, body
/// angular acceleration and its derivative on SO(3), world-frame `ṗ`, `p̈` and `p⃛` on Rⁿ, each
/// component on a product. A derivative above the weights' `D` is zero.
#[derive(Clone, Copy, Debug)]
pub struct Kinematics<G: LieGroup> {
    /// `X(u)`.
    pub value: G,
    /// `ω`, right-trivialized velocity.
    pub vel: G::Tangent,
    /// `ω̇`, its time derivative.
    pub acc: G::Tangent,
    /// `ω̈`, its second time derivative (`0120`).
    pub jerk: G::Tangent,
}

impl<G: LieGroup> Blend<G::Scalar> for Kinematics<G> {
    #[inline]
    fn blend(m: <G::Scalar as Real>::Mask, t: Self, f: Self) -> Self {
        Self {
            value: G::blend(m, t.value, f.value),
            vel: G::Tangent::blend(m, t.vel, f.vel),
            acc: G::Tangent::blend(m, t.acc, f.acc),
            jerk: G::Tangent::blend(m, t.jerk, f.jerk),
        }
    }
}

/// What every sample on one segment shares, formed once by the group's
/// [`Kernel`](crate::Kernel) (`0114` decision 5, `0125`): for [`Cumulative`](crate::Cumulative),
/// `X_0` and the increments `d_j = Log(X_{j-1}⁻¹ X_j)`; on a product, each factor's own.
pub struct Segment<G: SplineGroup, const K: usize> {
    pub(crate) inner: <G::Kernel as Imp<G>>::Seg<K>,
}

impl<G: SplineGroup, const K: usize> Clone for Segment<G, K> {
    #[inline]
    fn clone(&self) -> Self {
        *self
    }
}

impl<G: SplineGroup, const K: usize> Copy for Segment<G, K> {}

impl<G: SplineGroup, const K: usize> fmt::Debug for Segment<G, K>
where
    <G::Kernel as Imp<G>>::Seg<K>: fmt::Debug,
{
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_tuple("Segment").field(&self.inner).finish()
    }
}

impl<G: SplineGroup, const K: usize> Blend<G::Scalar> for Segment<G, K> {
    #[inline]
    fn blend(m: <G::Scalar as Real>::Mask, t: Self, f: Self) -> Self {
        Self {
            inner: <<G::Kernel as Imp<G>>::Seg<K>>::blend(m, t.inner, f.inner),
        }
    }
}

impl<G: SplineGroup, const K: usize> Segment<G, K>
where
    Order<K>: ValidOrder,
{
    /// The segment whose controls are `window`, in the caller's storage and order.
    ///
    /// # Domain
    ///
    /// Any window: `Log` is total, so near a relative rotation of π the increment follows its
    /// documented behaviour (`NUMERICS.md` §3.2, §12) and there is no failure value.
    #[inline]
    pub fn new(window: &[G; K]) -> Self {
        Self {
            inner: G::Kernel::new(window),
        }
    }

    /// The value at the weights' `u`: for [`Cumulative`](crate::Cumulative),
    /// `X(u) = X_0 Exp(λ_1 d_1) ⋯ Exp(λ_{K-1} d_{K-1})`, left to right.
    #[inline(always)]
    pub fn value<const D: usize>(&self, w: &Weights<G::Scalar, K, D>) -> G {
        G::Kernel::value(&self.inner, w)
    }

    /// The value and its derivatives up to the weights' `D`, by the forward recursion of
    /// `NUMERICS.md` §21. `D = 0` is [`value`](Self::value) with zero derivatives.
    #[inline(always)]
    pub fn kinematics<const D: usize>(&self, w: &Weights<G::Scalar, K, D>) -> Kinematics<G> {
        G::Kernel::kinematics(&self.inner, w)
    }
}
