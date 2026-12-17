//! How a spline evaluates on each group: one kernel per group, chosen by type (`0125`).
//!
//! [`SplineGroup`] names a group's [`Kernel`]: [`Cumulative`] for SO(3), SE(3) and Sim(3),
//! [`Linear`] for Rⁿ. The kernels are sealed, so the algorithms stay this
//! crate's; the choice is open, so a group defined elsewhere takes the generic one in one line:
//!
//! ```text
//! impl SplineGroup for MyGroup {
//!     type Kernel = Cumulative;
//! }
//! ```
//!
//! On a [`Product`] the kernel is [`Pair`]: each factor runs its own, side by side. Every product
//! operation is componentwise, so this is the joint evaluation to the bit, and a factor with a
//! better kernel than the generic one keeps it inside the product.

pub(crate) mod cumulative;
pub(crate) mod linear;
pub(crate) mod pair;

use core::marker::PhantomData;

use helicoid::{LieGroup, Product, Rn, SEn3, Sim3, SO3};
use helicoid_linalg::Real;

/// A group a spline evaluates on, and the [`Kernel`] it evaluates with (`0125`).
///
/// Every `helicoid` group implements it. A group defined elsewhere writes
/// `impl SplineGroup for MyGroup { type Kernel = Cumulative; }`, which is `NUMERICS.md` §21's
/// recursion on any `LieGroup`.
pub trait SplineGroup: LieGroup {
    /// The evaluation this group's splines use.
    type Kernel: Kernel<Self>;
}

/// A spline evaluation for the group `G` (`0125`). Sealed: the kernels are [`Cumulative`],
/// [`Linear`] and [`Pair`], and a group chooses among them through [`SplineGroup`].
pub trait Kernel<G: LieGroup>: imp::Imp<G> {}

/// `NUMERICS.md` §21's cumulative form and Sommer et al.'s recursion, on any `LieGroup`: the value
/// `X_0 Exp(λ_1 d_1) ⋯ Exp(λ_{K−1} d_{K−1})`, the forward recursion for its derivatives and the
/// backward accumulation for its Jacobians.
#[derive(Clone, Copy, Debug)]
pub struct Cumulative;

/// On Rⁿ, the weighted sum of the controls (`0125`, `NUMERICS.md` §21): the value
/// `Exp(c_m + Σ_{s≠m} b_s (c_s − c_m))` anchored on the control of largest weight, each control
/// Jacobian the basis `h⁻ʳ b⁽ʳ⁾_m I` mirrored at `1 − u` from `u = 1/2`, with no backward pass, and
/// the derivatives by the recursion, the cumulative form's to the bit. A kernel of `Rn` only.
#[derive(Clone, Copy, Debug)]
pub struct Linear;

/// A [`Product`]'s kernel: factor `A` by `KA` and factor `B` by `KB`, side by side.
pub struct Pair<KA, KB>(PhantomData<(KA, KB)>);

impl<G: LieGroup> Kernel<G> for Cumulative {}

impl<S: Real, const N: usize> Kernel<Rn<S, N>> for Linear {}

impl<A, B, KA, KB> Kernel<Product<A, B>> for Pair<KA, KB>
where
    A: LieGroup,
    B: LieGroup<Scalar = A::Scalar>,
    KA: Kernel<A>,
    KB: Kernel<B>,
{
}

impl<S: Real> SplineGroup for SO3<S> {
    type Kernel = Cumulative;
}

impl<S: Real, const N: usize> SplineGroup for SEn3<S, N> {
    type Kernel = Cumulative;
}

impl<S: Real> SplineGroup for Sim3<S> {
    type Kernel = Cumulative;
}

impl<S: Real, const N: usize> SplineGroup for Rn<S, N> {
    type Kernel = Linear;
}

impl<A, B> SplineGroup for Product<A, B>
where
    A: SplineGroup,
    B: SplineGroup<Scalar = A::Scalar>,
{
    type Kernel = Pair<A::Kernel, B::Kernel>;
}

/// The sealed half of [`Kernel`]: its storage and its evaluations. `pub` in a private module, so
/// no other crate can name, implement or call it.
pub(crate) mod imp {
    use helicoid::LieGroup;
    use helicoid_linalg::Blend;

    use crate::jacobian::{ControlJacobians, SplineSide};
    use crate::order::{Order, ValidOrder};
    use crate::segment::Kinematics;
    use crate::weights::Weights;

    pub trait Imp<G: LieGroup>: Sized {
        /// What every sample on a segment shares.
        type Seg<const K: usize>: Copy + Blend<G::Scalar>;
        /// What every Jacobian sample on a segment shares beyond `Seg`, for side `Sd`.
        type Extra<const K: usize, Sd: SplineSide>: Copy + Blend<G::Scalar>;

        fn new<const K: usize>(window: &[G; K]) -> Self::Seg<K>
        where
            Order<K>: ValidOrder;

        fn value<const K: usize, const D: usize>(
            seg: &Self::Seg<K>,
            w: &Weights<G::Scalar, K, D>,
        ) -> G
        where
            Order<K>: ValidOrder;

        fn kinematics<const K: usize, const D: usize>(
            seg: &Self::Seg<K>,
            w: &Weights<G::Scalar, K, D>,
        ) -> Kinematics<G>
        where
            Order<K>: ValidOrder;

        fn extra<const K: usize, Sd: SplineSide>(
            window: &[G; K],
            seg: &Self::Seg<K>,
        ) -> Self::Extra<K, Sd>
        where
            Order<K>: ValidOrder;

        fn kinematics_jacobians<const K: usize, Sd: SplineSide, const D: usize>(
            seg: &Self::Seg<K>,
            extra: &Self::Extra<K, Sd>,
            w: &Weights<G::Scalar, K, D>,
        ) -> (Kinematics<G>, ControlJacobians<G, K>)
        where
            Order<K>: ValidOrder;
    }
}
