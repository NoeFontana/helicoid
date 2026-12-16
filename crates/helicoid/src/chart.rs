//! Charts: a retraction and its local inverse, frozen at a base (`docs/PHASE5.md` §1, `0012`,
//! `0060`, `0128`).
//!
//! A chart at `X` is the pair `retract: δ ↦ Y` and `local: Y ↦ δ`, with `local(retract(δ)) = δ`
//! for `δ` in `U₀ = {θ < π}` (`docs/maths/charts.md` CH.1). Its two Jacobians read the perturbed
//! point **in the chart frozen at that point**: `retract_jacobian(δ)` is
//! `∂ local_Y(retract_X(δ + η)) / ∂η` at `η = 0`, `Y = retract_X(δ)`, and `local_jacobian(Y)` is
//! `∂ local_X(retract_Y(η)) / ∂η`, so `local_jacobian(retract(δ)) = retract_jacobian(δ)⁻¹`
//! (CH.2(b)).
//!
//! Every `LieGroup` is a [`Manifold`] (`0128`). Each group has its own `Manifold` impl and there is
//! no blanket over `LieGroup`: beside [`WithChart`]'s impl a blanket is E0119, since a downstream
//! crate may implement `LieGroup` for a `WithChart` (`0060` decision 4).

use crate::{
    Jac, LieGroup, Product, ProductJac, Rn, RnTangent, SEn3, SEn3Tangent, SO3Tangent, Sim3,
    Sim3Tangent, Tangent, SO3,
};
use core::{fmt, marker::PhantomData};
use helicoid_linalg::{Blend, Real};

/// A chart of [`Point`](Chart::Point), frozen at a base by [`at`](Chart::at) (`docs/PHASE5.md`
/// §1.1, `0128`).
///
/// `retract`, `local` and their Jacobians use only what `at` froze: a chart never recomputes its
/// frame from the point it is applied to (`0012` decision 1).
pub trait Chart: Copy {
    /// The manifold point type this chart parameterizes.
    type Point;
    /// The scalar type.
    type Scalar: Real;
    /// The chart's coordinates.
    type Tangent: Tangent<Scalar = Self::Scalar>;
    /// The Jacobians of [`retract`](Chart::retract) and [`local`](Chart::local), on those
    /// coordinates.
    type Jac: Jac<Scalar = Self::Scalar, Tangent = Self::Tangent>;
    /// The chart at `base`.
    fn at(base: &Self::Point) -> Self;
    /// The base it was frozen at.
    fn base(&self) -> Self::Point;
    /// The point at coordinates `delta`.
    fn retract(&self, delta: &Self::Tangent) -> Self::Point;
    /// The coordinates of `other`.
    ///
    /// # Domain
    ///
    /// Each chart states its own; `local(retract(δ)) = δ` holds on `θ < π` (CH.2).
    fn local(&self, other: &Self::Point) -> Self::Tangent;
    /// `∂ local_Y(retract(δ + η)) / ∂η` at `η = 0`, `Y = retract(δ)` (CH.1). A formula defined for
    /// every `δ`, invertible on `θ < π`.
    fn retract_jacobian(&self, delta: &Self::Tangent) -> Self::Jac;
    /// `∂ local(retract_Y(η)) / ∂η` at `η = 0`, `Y = other` (CH.1): the inverse of
    /// `retract_jacobian(local(other))` (CH.2(b)).
    ///
    /// # Domain
    ///
    /// That of [`local`](Chart::local), and each chart states what its inverse Jacobian needs.
    fn local_jacobian(&self, other: &Self::Point) -> Self::Jac;
    /// `(local(other), local_jacobian(other))`, the pair every residual in a chart needs: a
    /// Gauss–Newton step evaluates both at each measurement.
    ///
    /// The provided body makes the two calls. Every chart in this crate overrides it so that the
    /// relative element and its `Log`, which both need and which dominate their cost, are formed
    /// once; the result is the two calls' to the bit (`0060` decision 3).
    ///
    /// # Domain
    ///
    /// That of [`local_jacobian`](Chart::local_jacobian).
    #[inline]
    fn local_with_jacobian(&self, other: &Self::Point) -> (Self::Tangent, Self::Jac) {
        (self.local(other), self.local_jacobian(other))
    }
}

/// A space a solver linearizes in its default chart (`docs/PHASE5.md` §1.1, `0128`).
///
/// Every [`LieGroup`] is a `Manifold` (`LieGroup: Manifold`). Where both traits are in scope,
/// `G::Tangent`, `G::Scalar`, and `G::DOF` resolve unambiguously to the single declaration here:
///
/// ```
/// use helicoid::{LieGroup, Manifold, SE3};
///
/// fn dims<G: LieGroup>(t: &G::Tangent) -> usize {
///     let _ = t;
///     G::DOF
/// }
/// assert_eq!(dims::<SE3<f64>>(&SE3::identity().log()), 6);
/// ```
pub trait Manifold: Copy + Blend<Self::Scalar> {
    /// The scalar type.
    type Scalar: Real;
    /// The coordinates of [`Chart`](Manifold::Chart).
    type Tangent: Tangent<Scalar = Self::Scalar>;
    /// The chart a solver linearizes in by default.
    type Chart: Chart<Point = Self, Scalar = Self::Scalar, Tangent = Self::Tangent>;
    /// The dimension, `Tangent::DOF`.
    const DOF: usize;
}

/// The right chart of a group: `retract(δ) = X Exp(δ)`, `local(Y) = Y ⊖_R X` (CH.3).
///
/// `retract_jacobian(δ) = J_r(δ)`; `local_jacobian(Y) = J_r⁻¹(Y ⊖_R X)`, with `jr_inv`'s domain.
#[derive(Clone, Copy, Debug)]
pub struct RightChart<G>(G);

/// The left chart of a group: `retract(δ) = Exp(δ) X`, `local(Y) = Y ⊖_L X` (CH.3).
///
/// `retract_jacobian(δ) = J_l(δ)`; `local_jacobian(Y) = J_l⁻¹(Y ⊖_L X)`, with `jl_inv`'s domain.
/// It is the right chart after the linear map `Ad_X` (CH.6).
#[derive(Clone, Copy, Debug)]
pub struct LeftChart<G>(G);

impl<S: Real, G: Blend<S>> Blend<S> for RightChart<G> {
    #[inline]
    fn blend(m: S::Mask, t: Self, f: Self) -> Self {
        Self(G::blend(m, t.0, f.0))
    }
}

impl<S: Real, G: Blend<S>> Blend<S> for LeftChart<G> {
    #[inline]
    fn blend(m: S::Mask, t: Self, f: Self) -> Self {
        Self(G::blend(m, t.0, f.0))
    }
}

impl<G: LieGroup> Chart for RightChart<G> {
    type Point = G;
    type Scalar = G::Scalar;
    type Tangent = G::Tangent;
    type Jac = G::Jac;
    #[inline]
    fn at(base: &G) -> Self {
        Self(*base)
    }
    #[inline]
    fn base(&self) -> G {
        self.0
    }
    #[inline]
    fn retract(&self, delta: &G::Tangent) -> G {
        self.0.rplus(delta)
    }
    #[inline]
    fn local(&self, other: &G) -> G::Tangent {
        other.rminus(&self.0)
    }
    #[inline]
    fn retract_jacobian(&self, delta: &G::Tangent) -> G::Jac {
        G::jr(delta)
    }
    #[inline]
    fn local_jacobian(&self, other: &G) -> G::Jac {
        G::jr_inv(&self.local(other))
    }
    #[inline]
    fn local_with_jacobian(&self, other: &G) -> (G::Tangent, G::Jac) {
        let tau = self.local(other);
        (tau, G::jr_inv(&tau))
    }
}

impl<G: LieGroup> Chart for LeftChart<G> {
    type Point = G;
    type Scalar = G::Scalar;
    type Tangent = G::Tangent;
    type Jac = G::Jac;
    #[inline]
    fn at(base: &G) -> Self {
        Self(*base)
    }
    #[inline]
    fn base(&self) -> G {
        self.0
    }
    #[inline]
    fn retract(&self, delta: &G::Tangent) -> G {
        self.0.lplus(delta)
    }
    #[inline]
    fn local(&self, other: &G) -> G::Tangent {
        other.lminus(&self.0)
    }
    #[inline]
    fn retract_jacobian(&self, delta: &G::Tangent) -> G::Jac {
        G::jl(delta)
    }
    #[inline]
    fn local_jacobian(&self, other: &G) -> G::Jac {
        G::jl_inv(&self.local(other))
    }
    #[inline]
    fn local_with_jacobian(&self, other: &G) -> (G::Tangent, G::Jac) {
        let tau = self.local(other);
        (tau, G::jl_inv(&tau))
    }
}

/// `M` linearized in the chart `C` instead of its default, so the choice is in the type
/// (`0012` decision 3): locus-tag's iterate is `WithChart<SE3<f64>, Decoupled<f64>>`.
#[repr(transparent)]
pub struct WithChart<M, C>(pub M, PhantomData<C>);

impl<M, C> WithChart<M, C> {
    /// `m`, linearized in `C`.
    #[inline]
    pub const fn new(m: M) -> Self {
        Self(m, PhantomData)
    }
}

// Written on `M` alone: a derive would also ask `C` for each trait, and a chart need not be `Debug`.
impl<M: Clone, C> Clone for WithChart<M, C> {
    #[inline]
    fn clone(&self) -> Self {
        Self::new(self.0.clone())
    }
}

impl<M: Copy, C> Copy for WithChart<M, C> {}

impl<M: fmt::Debug, C> fmt::Debug for WithChart<M, C> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_tuple("WithChart").field(&self.0).finish()
    }
}

impl<S: Real, M: Blend<S>, C> Blend<S> for WithChart<M, C> {
    #[inline]
    fn blend(m: S::Mask, t: Self, f: Self) -> Self {
        Self::new(M::blend(m, t.0, f.0))
    }
}

/// [`WithChart`]'s chart: `C`, wrapping and unwrapping the point.
///
/// A second `Chart` impl on `C` itself would give every concrete `retract` call two candidates
/// (`0060` decision 5); this is the only `Chart` over a `WithChart`.
#[derive(Clone, Copy, Debug)]
#[repr(transparent)]
pub struct Lifted<C>(C);

impl<S: Real, C: Blend<S>> Blend<S> for Lifted<C> {
    #[inline]
    fn blend(m: S::Mask, t: Self, f: Self) -> Self {
        Self(C::blend(m, t.0, f.0))
    }
}

impl<C: Chart> Chart for Lifted<C> {
    type Point = WithChart<C::Point, C>;
    type Scalar = C::Scalar;
    type Tangent = C::Tangent;
    type Jac = C::Jac;
    #[inline]
    fn at(base: &WithChart<C::Point, C>) -> Self {
        Self(C::at(&base.0))
    }
    #[inline]
    fn base(&self) -> WithChart<C::Point, C> {
        WithChart::new(self.0.base())
    }
    #[inline]
    fn retract(&self, delta: &C::Tangent) -> WithChart<C::Point, C> {
        WithChart::new(self.0.retract(delta))
    }
    #[inline]
    fn local(&self, other: &WithChart<C::Point, C>) -> C::Tangent {
        self.0.local(&other.0)
    }
    #[inline]
    fn retract_jacobian(&self, delta: &C::Tangent) -> C::Jac {
        self.0.retract_jacobian(delta)
    }
    #[inline]
    fn local_jacobian(&self, other: &WithChart<C::Point, C>) -> C::Jac {
        self.0.local_jacobian(&other.0)
    }
    #[inline]
    fn local_with_jacobian(&self, other: &WithChart<C::Point, C>) -> (C::Tangent, C::Jac) {
        self.0.local_with_jacobian(&other.0)
    }
}

impl<M: Copy + Blend<C::Scalar>, C: Chart<Point = M>> Manifold for WithChart<M, C> {
    type Scalar = C::Scalar;
    type Tangent = C::Tangent;
    type Chart = Lifted<C>;
    const DOF: usize = C::Tangent::DOF;
}

/// The chart of a [`Product`] built from the charts `CA` and `CB` of its two factors (`0128`).
#[derive(Clone, Copy, Debug)]
pub struct ProductChart<CA, CB>(CA, CB);

impl<S: Real, CA: Blend<S>, CB: Blend<S>> Blend<S> for ProductChart<CA, CB> {
    #[inline]
    fn blend(m: S::Mask, t: Self, f: Self) -> Self {
        Self(CA::blend(m, t.0, f.0), CB::blend(m, t.1, f.1))
    }
}

impl<CA: Chart, CB: Chart<Scalar = CA::Scalar>> Chart for ProductChart<CA, CB> {
    type Point = Product<CA::Point, CB::Point>;
    type Scalar = CA::Scalar;
    type Tangent = (CA::Tangent, CB::Tangent);
    type Jac = ProductJac<CA::Jac, CB::Jac>;

    #[inline]
    fn at(base: &Self::Point) -> Self {
        let (a, b) = base.parts();
        Self(CA::at(a), CB::at(b))
    }
    #[inline]
    fn base(&self) -> Self::Point {
        Product::from_parts(self.0.base(), self.1.base())
    }
    #[inline]
    fn retract(&self, delta: &Self::Tangent) -> Self::Point {
        Product::from_parts(self.0.retract(&delta.0), self.1.retract(&delta.1))
    }
    #[inline]
    fn local(&self, other: &Self::Point) -> Self::Tangent {
        let (a, b) = other.parts();
        (self.0.local(a), self.1.local(b))
    }
    #[inline]
    fn retract_jacobian(&self, delta: &Self::Tangent) -> Self::Jac {
        ProductJac(
            self.0.retract_jacobian(&delta.0),
            self.1.retract_jacobian(&delta.1),
        )
    }
    #[inline]
    fn local_jacobian(&self, other: &Self::Point) -> Self::Jac {
        let (a, b) = other.parts();
        ProductJac(self.0.local_jacobian(a), self.1.local_jacobian(b))
    }
    #[inline]
    fn local_with_jacobian(&self, other: &Self::Point) -> (Self::Tangent, Self::Jac) {
        let (a, b) = other.parts();
        let (ta, ja) = self.0.local_with_jacobian(a);
        let (tb, jb) = self.1.local_with_jacobian(b);
        ((ta, tb), ProductJac(ja, jb))
    }
}

// One `Manifold` impl per group, `Chart = RightChart<Self>`, written out (`0060` decision 4): see
// the module header for why there is no blanket. A group added later adds its impl here.

impl<S: Real> Manifold for SO3<S> {
    type Scalar = S;
    type Tangent = SO3Tangent<S>;
    type Chart = RightChart<Self>;
    const DOF: usize = 3;
}

impl<S: Real, const N: usize> Manifold for SEn3<S, N> {
    type Scalar = S;
    type Tangent = SEn3Tangent<S, N>;
    type Chart = RightChart<Self>;
    const DOF: usize = 3 + 3 * N;
}

impl<S: Real, const N: usize> Manifold for Rn<S, N> {
    type Scalar = S;
    type Tangent = RnTangent<S, N>;
    type Chart = RightChart<Self>;
    const DOF: usize = N;
}

impl<A: Manifold, B: Manifold<Scalar = A::Scalar>> Manifold for Product<A, B> {
    type Scalar = A::Scalar;
    type Tangent = (A::Tangent, B::Tangent);
    type Chart = ProductChart<A::Chart, B::Chart>;
    const DOF: usize = A::DOF + B::DOF;
}

impl<S: Real> Manifold for Sim3<S> {
    type Scalar = S;
    type Tangent = Sim3Tangent<S>;
    type Chart = RightChart<Self>;
    const DOF: usize = 7;
}
