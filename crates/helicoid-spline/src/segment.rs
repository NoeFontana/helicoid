//! One segment of a uniform cumulative B-spline: value and kinematics (`NUMERICS.md` §21).

use helicoid::{Jac, LieGroup, Tangent};
use helicoid_linalg::{Blend, Real};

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

/// A segment's `x0` and increments `d_j = Log(X_{j-1}⁻¹ X_j)`, formed once and shared by every
/// sample on it (`0114` decision 5). On a vector space ([`LieGroup::VECTOR_SPACE`]) it holds the
/// controls' coordinates `c_s = Log(X_s)` instead: the value is their anchored weighted sum, and
/// the derivatives run the recursion on `d_j = c_j − c_{j−1}`, formed per sample (`0125`).
#[derive(Clone, Copy, Debug)]
pub struct Segment<G: LieGroup, const K: usize> {
    pub(crate) x0: G,
    /// `d_j` in slots `1..K`, slot 0 unused (`K - 1` as an array length needs
    /// `generic_const_exprs`); on a vector space, `c_s` in every slot.
    pub(crate) d: [G::Tangent; K],
}

impl<G: LieGroup, const K: usize> Blend<G::Scalar> for Segment<G, K> {
    #[inline]
    fn blend(m: <G::Scalar as Real>::Mask, t: Self, f: Self) -> Self {
        Self {
            x0: G::blend(m, t.x0, f.x0),
            d: <[G::Tangent; K]>::blend(m, t.d, f.d),
        }
    }
}

impl<G: LieGroup, const K: usize> Segment<G, K>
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
        let mut d = [G::Tangent::zero(); K];
        if G::VECTOR_SPACE {
            for (c, x) in d.iter_mut().zip(window) {
                *c = x.log();
            }
        } else {
            for j in 1..K {
                d[j] = window[j].rminus(&window[j - 1]);
            }
        }
        Self { x0: window[0], d }
    }

    /// `X(u) = X_0 Exp(λ_1 d_1) ⋯ Exp(λ_{K-1} d_{K-1})`, left to right; on a vector space the
    /// anchored weighted sum `Exp(c_m + Σ_{s≠m} b_s (c_s − c_m))` (`0125`).
    #[inline]
    pub fn value<const D: usize>(&self, w: &Weights<G::Scalar, K, D>) -> G {
        if G::VECTOR_SPACE {
            return self.anchored(&w.basis_rows(0)[0], w.u);
        }
        let mut x = self.x0;
        for j in 1..K {
            x = x * G::exp(&self.d[j].scale(w.lambda[j]));
        }
        x
    }

    /// The value and its derivatives up to the weights' `D`, by the forward recursion of
    /// `NUMERICS.md` §21. `D = 0` is [`value`](Self::value) with zero derivatives.
    ///
    /// On a vector space the recursion runs on `d_j = c_j − c_{j−1}`, `rminus`'s operation there,
    /// so the derivatives are those of the increments' segment to the bit, and the value is
    /// [`value`](Self::value)'s anchored sum (`0125`).
    #[inline]
    pub fn kinematics<const D: usize>(&self, w: &Weights<G::Scalar, K, D>) -> Kinematics<G> {
        if G::VECTOR_SPACE {
            return self.vector_kinematics(w, &w.basis_rows(0)[0]);
        }
        recursion(&self.x0, &self.d, w)
    }

    /// `kinematics` on a vector space, with the value's basis row `b` already formed from `w`.
    #[inline]
    pub(crate) fn vector_kinematics<const D: usize>(
        &self,
        w: &Weights<G::Scalar, K, D>,
        b: &[G::Scalar; K],
    ) -> Kinematics<G> {
        let mut inc = [G::Tangent::zero(); K];
        for j in 1..K {
            inc[j] = self.d[j].sub(&self.d[j - 1]);
        }
        let mut k = recursion(&self.x0, &inc, w);
        k.value = self.anchored(b, w.u);
        k
    }

    /// `0125`'s vector-space value: with `m` the control of largest weight (`(K−1)/2` at odd `K`;
    /// at even `K`, `K/2 − 1` below `u = 1/2` and `K/2` from it on, the mirror's switch),
    /// `Exp(c_m + Σ_{s≠m} b_s (c_s − c_m))`, the sum ascending in `s` from its first term.
    #[inline]
    fn anchored(&self, b: &[G::Scalar; K], u: G::Scalar) -> G {
        let about = move |m: usize| {
            let first = usize::from(m == 0);
            let mut acc = self.d[first].sub(&self.d[m]).scale(b[first]);
            for s in first + 1..K {
                if s != m {
                    acc = acc.add(&self.d[s].sub(&self.d[m]).scale(b[s]));
                }
            }
            self.d[m].add(&acc)
        };
        let tau = if K % 2 == 1 {
            about((K - 1) / 2)
        } else {
            G::Scalar::branch(
                u.lt(G::Scalar::lit(0.5)),
                || about(K / 2 - 1),
                || about(K / 2),
            )
        };
        G::exp(&tau)
    }
}

/// `NUMERICS.md` §21's forward recursion from `x0` on the increments `d` (slot 0 unused).
#[inline]
fn recursion<G: LieGroup, const K: usize, const D: usize>(
    x0: &G,
    d: &[G::Tangent; K],
    w: &Weights<G::Scalar, K, D>,
) -> Kinematics<G>
where
    Order<K>: ValidOrder,
{
    let zero = G::Tangent::zero();
    let mut x = *x0;
    let (mut vel, mut acc, mut jerk) = (zero, zero, zero);
    for j in 1..K {
        let a = G::exp(&d[j].scale(w.lambda[j]));
        x = x * a;
        if D >= 1 {
            // `ω^(0) = ω̇^(0) = ω̈^(0) = 0`: at `j = 1`, `R_1` would act on zeros, so it is
            // never formed. The bits are the recursion's up to the sign of a zero.
            let r = (j > 1).then(|| a.inverse().adjoint());
            let carried = |x: &G::Tangent| r.as_ref().map_or(*x, |r| r.apply(x));
            vel = carried(&vel).add(&d[j].scale(w.dot[j]));
            if D >= 2 {
                // `β_j` and its scale before `R_j ω̇^(j−1)`: `D = 2`'s operations, so its bits
                // (`0120` decision 2).
                let beta = G::ad(&vel).apply(&d[j]);
                let coriolis = beta.scale(w.dot[j]);
                acc = carried(&acc).add(&d[j].scale(w.ddot[j])).add(&coriolis);
                if D >= 3 {
                    let r_jerk = carried(&jerk);
                    jerk = jerk_step::<G, K, D>(&r_jerk, &d[j], &beta, &coriolis, &acc, w, j);
                }
            }
        }
    }
    Kinematics {
        value: x,
        vel,
        acc,
        jerk,
    }
}

/// `NUMERICS.md` §21's jerk step, `R_j ω̈^(j−1)` already carried: `+ λ⃛ d + λ̈ β + λ̇ ad(d)(λ̇ β − 2ω̇)`
/// left to right, with `β = ad(ω^(j)) d`, `λ̇ β` and `ω̇ = ω̇^(j)` as the `D = 2` step formed them
/// (`0120` decision 2). Taking `λ̇ β` formed saves a scale per increment, at the same bits.
#[inline]
pub(crate) fn jerk_step<G: LieGroup, const K: usize, const D: usize>(
    carried: &G::Tangent,
    d: &G::Tangent,
    beta: &G::Tangent,
    coriolis: &G::Tangent,
    acc: &G::Tangent,
    w: &Weights<G::Scalar, K, D>,
    j: usize,
) -> G::Tangent {
    let arg = coriolis.sub(&acc.scale(G::Scalar::lit(2.0)));
    carried
        .add(&d.scale(w.dddot[j]))
        .add(&beta.scale(w.ddot[j]))
        .add(&G::ad(d).apply(&arg).scale(w.dot[j]))
}
