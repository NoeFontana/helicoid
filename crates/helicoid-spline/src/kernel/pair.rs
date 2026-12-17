//! [`Pair`]: a [`Product`]'s spline is its factors' splines, side by side (`0125`).
//!
//! Every `Product` operation is componentwise and every `ProductJac` operation blockwise, so a
//! `Pair` of two [`Cumulative`](super::Cumulative) kernels performs exactly the operations the
//! cumulative kernel performs on the product, to the bit; a factor whose own kernel differs keeps it.

use core::fmt;

use helicoid::{LieGroup, Product, ProductJac};
use helicoid_linalg::{Blend, Real};

use super::imp::Imp;
use super::{Kernel, Pair};
use crate::jacobian::{ControlJacobians, SplineSide};
use crate::order::{Order, ValidOrder};
use crate::segment::Kinematics;
use crate::weights::Weights;

/// Two factors' storage.
pub struct Both<TA, TB>(TA, TB);

impl<TA: Copy, TB: Copy> Clone for Both<TA, TB> {
    #[inline]
    fn clone(&self) -> Self {
        *self
    }
}

impl<TA: Copy, TB: Copy> Copy for Both<TA, TB> {}

impl<TA: fmt::Debug, TB: fmt::Debug> fmt::Debug for Both<TA, TB> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_tuple("Both").field(&self.0).field(&self.1).finish()
    }
}

impl<S: Real, TA: Blend<S>, TB: Blend<S>> Blend<S> for Both<TA, TB> {
    #[inline]
    fn blend(m: S::Mask, t: Self, f: Self) -> Self {
        Self(TA::blend(m, t.0, f.0), TB::blend(m, t.1, f.1))
    }
}

#[inline]
fn split<A: Copy, B: Copy, const K: usize>(window: &[Product<A, B>; K]) -> ([A; K], [B; K]) {
    (
        core::array::from_fn(|m| *window[m].parts().0),
        core::array::from_fn(|m| *window[m].parts().1),
    )
}

#[inline]
fn join<A, B>(ka: Kinematics<A>, kb: Kinematics<B>) -> Kinematics<Product<A, B>>
where
    A: LieGroup,
    B: LieGroup<Scalar = A::Scalar>,
{
    Kinematics {
        value: Product::from_parts(ka.value, kb.value),
        vel: (ka.vel, kb.vel),
        acc: (ka.acc, kb.acc),
        jerk: (ka.jerk, kb.jerk),
    }
}

#[inline]
fn join_rows<JA: Copy, JB: Copy, const K: usize>(
    a: &[JA; K],
    b: &[JB; K],
) -> [ProductJac<JA, JB>; K] {
    core::array::from_fn(|m| ProductJac::from_blocks(a[m], b[m]))
}

impl<A, B, KA, KB> Imp<Product<A, B>> for Pair<KA, KB>
where
    A: LieGroup,
    B: LieGroup<Scalar = A::Scalar>,
    KA: Kernel<A>,
    KB: Kernel<B>,
{
    type Seg<const K: usize> = Both<KA::Seg<K>, KB::Seg<K>>;
    type Extra<const K: usize, Sd: SplineSide> = Both<KA::Extra<K, Sd>, KB::Extra<K, Sd>>;

    #[inline]
    fn new<const K: usize>(window: &[Product<A, B>; K]) -> Self::Seg<K>
    where
        Order<K>: ValidOrder,
    {
        let (a, b) = split(window);
        Both(KA::new(&a), KB::new(&b))
    }

    #[inline(always)]
    fn value<const K: usize, const D: usize>(
        seg: &Self::Seg<K>,
        w: &Weights<A::Scalar, K, D>,
    ) -> Product<A, B>
    where
        Order<K>: ValidOrder,
    {
        Product::from_parts(KA::value(&seg.0, w), KB::value(&seg.1, w))
    }

    #[inline(always)]
    fn kinematics<const K: usize, const D: usize>(
        seg: &Self::Seg<K>,
        w: &Weights<A::Scalar, K, D>,
    ) -> Kinematics<Product<A, B>>
    where
        Order<K>: ValidOrder,
    {
        join(KA::kinematics(&seg.0, w), KB::kinematics(&seg.1, w))
    }

    #[inline]
    fn extra<const K: usize, Sd: SplineSide>(
        window: &[Product<A, B>; K],
        seg: &Self::Seg<K>,
    ) -> Self::Extra<K, Sd>
    where
        Order<K>: ValidOrder,
    {
        let (a, b) = split(window);
        Both(
            KA::extra::<K, Sd>(&a, &seg.0),
            KB::extra::<K, Sd>(&b, &seg.1),
        )
    }

    #[inline]
    fn kinematics_jacobians<const K: usize, Sd: SplineSide, const D: usize>(
        seg: &Self::Seg<K>,
        extra: &Self::Extra<K, Sd>,
        w: &Weights<A::Scalar, K, D>,
    ) -> (
        Kinematics<Product<A, B>>,
        ControlJacobians<Product<A, B>, K>,
    )
    where
        Order<K>: ValidOrder,
    {
        let (ka, ja) = KA::kinematics_jacobians::<K, Sd, D>(&seg.0, &extra.0, w);
        let (kb, jb) = KB::kinematics_jacobians::<K, Sd, D>(&seg.1, &extra.1, w);
        let jac = ControlJacobians {
            value: join_rows(&ja.value, &jb.value),
            vel: join_rows(&ja.vel, &jb.vel),
            acc: join_rows(&ja.acc, &jb.acc),
        };
        (join(ka, kb), jac)
    }
}
