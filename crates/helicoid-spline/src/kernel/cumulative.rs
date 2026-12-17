//! [`Cumulative`]: `NUMERICS.md` §21 on any `LieGroup` (`0114`, `0120`, `0129`).

use core::fmt;

use helicoid::{Jac, LieGroup, Tangent};
use helicoid_linalg::{Blend, Real};

use super::imp::Imp;
use super::Cumulative;
use crate::jacobian::{ControlJacobians, SplineSide};
use crate::order::{Order, ValidOrder};
use crate::segment::Kinematics;
use crate::weights::Weights;

/// A segment's `x0` and increments `d_j = Log(X_{j-1}⁻¹ X_j)`, formed once and shared by every
/// sample on it (`0114` decision 5).
#[derive(Clone, Copy, Debug)]
pub struct Seg<G: LieGroup, const K: usize> {
    x0: G,
    /// Slot 0 is unused: `K - 1` as an array length needs `generic_const_exprs`.
    d: [G::Tangent; K],
}

impl<G: LieGroup, const K: usize> Seg<G, K> {
    /// The segment of `x0` and the increments `d` (slot 0 unused), formed elsewhere: `Linear`'s
    /// derivatives are this recursion on its own increments (`0125`).
    #[inline(always)]
    pub(crate) fn from_increments(x0: G, d: [G::Tangent; K]) -> Self {
        Self { x0, d }
    }
}

impl<G: LieGroup, const K: usize> Blend<G::Scalar> for Seg<G, K> {
    #[inline]
    fn blend(m: <G::Scalar as Real>::Mask, t: Self, f: Self) -> Self {
        Self {
            x0: G::blend(m, t.x0, f.x0),
            d: <[G::Tangent; K]>::blend(m, t.d, f.d),
        }
    }
}

/// What every Jacobian sample on a segment shares: `J_r⁻¹(d_j)`, `−J_l⁻¹(d_j)` and, for
/// `Sd = Left`, `Ad_{X_m⁻¹}`, formed once per segment (`0129`). `Right` pays neither
/// `inverse().adjoint()` nor `[G::Jac; K]` of storage for the last.
pub struct Extra<G: LieGroup, const K: usize, Sd: SplineSide> {
    jr_inv: [G::Jac; K],
    /// `−J_l⁻¹(d_j)`, negated once here rather than once per sample; the negation is exact.
    neg_jl_inv: [G::Jac; K],
    ad_inv: Sd::AdInv<G, K>,
}

impl<G: LieGroup, const K: usize, Sd: SplineSide> Clone for Extra<G, K, Sd> {
    #[inline]
    fn clone(&self) -> Self {
        *self
    }
}

impl<G: LieGroup, const K: usize, Sd: SplineSide> Copy for Extra<G, K, Sd> {}

impl<G: LieGroup, const K: usize, Sd: SplineSide> fmt::Debug for Extra<G, K, Sd>
where
    G::Jac: fmt::Debug,
{
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let mut s = f.debug_struct("Extra");
        s.field("jr_inv", &self.jr_inv)
            .field("neg_jl_inv", &self.neg_jl_inv);
        Sd::fmt_ad_inv::<G, K>(&self.ad_inv, &mut s);
        s.finish()
    }
}

impl<G: LieGroup, const K: usize, Sd: SplineSide> Blend<G::Scalar> for Extra<G, K, Sd> {
    #[inline]
    fn blend(m: <G::Scalar as Real>::Mask, t: Self, f: Self) -> Self {
        Self {
            jr_inv: <[G::Jac; K]>::blend(m, t.jr_inv, f.jr_inv),
            neg_jl_inv: <[G::Jac; K]>::blend(m, t.neg_jl_inv, f.neg_jl_inv),
            ad_inv: Sd::blend_ad_inv::<G, K>(m, t.ad_inv, f.ad_inv),
        }
    }
}

impl<G: LieGroup> Imp<G> for Cumulative {
    type Seg<const K: usize> = Seg<G, K>;
    type Extra<const K: usize, Sd: SplineSide> = Extra<G, K, Sd>;

    #[inline]
    fn new<const K: usize>(window: &[G; K]) -> Seg<G, K>
    where
        Order<K>: ValidOrder,
    {
        let mut d = [G::Tangent::zero(); K];
        for j in 1..K {
            d[j] = window[j].rminus(&window[j - 1]);
        }
        Seg { x0: window[0], d }
    }

    /// `X(u) = X_0 Exp(λ_1 d_1) ⋯ Exp(λ_{K-1} d_{K-1})`, left to right.
    #[inline(always)]
    fn value<const K: usize, const D: usize>(seg: &Seg<G, K>, w: &Weights<G::Scalar, K, D>) -> G
    where
        Order<K>: ValidOrder,
    {
        let mut x = seg.x0;
        for j in 1..K {
            x = x * G::exp(&seg.d[j].scale(w.lambda[j]));
        }
        x
    }

    /// The value and its derivatives up to the weights' `D`, by the forward recursion of
    /// `NUMERICS.md` §21.
    #[inline(always)]
    fn kinematics<const K: usize, const D: usize>(
        seg: &Seg<G, K>,
        w: &Weights<G::Scalar, K, D>,
    ) -> Kinematics<G>
    where
        Order<K>: ValidOrder,
    {
        let zero = G::Tangent::zero();
        let mut x = seg.x0;
        let (mut vel, mut acc, mut jerk) = (zero, zero, zero);
        for j in 1..K {
            let a = G::exp(&seg.d[j].scale(w.lambda[j]));
            x = x * a;
            if D >= 1 {
                // `ω^(0) = ω̇^(0) = ω̈^(0) = 0`: at `j = 1`, `R_1` would act on zeros, so it is
                // never formed. The bits are the recursion's up to the sign of a zero.
                let r = (j > 1).then(|| a.inverse().adjoint());
                let carried = |x: &G::Tangent| r.as_ref().map_or(*x, |r| r.apply(x));
                vel = carried(&vel).add(&seg.d[j].scale(w.dot[j]));
                if D >= 2 {
                    // `β_j` and its scale before `R_j ω̇^(j−1)`: `D = 2`'s operations, so its bits
                    // (`0120` decision 2).
                    let beta = G::ad(&vel).apply(&seg.d[j]);
                    let coriolis = beta.scale(w.dot[j]);
                    acc = carried(&acc).add(&seg.d[j].scale(w.ddot[j])).add(&coriolis);
                    if D >= 3 {
                        let r_jerk = carried(&jerk);
                        jerk =
                            jerk_step::<G, K, D>(&r_jerk, &seg.d[j], &beta, &coriolis, &acc, w, j);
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

    #[inline]
    fn extra<const K: usize, Sd: SplineSide>(window: &[G; K], seg: &Seg<G, K>) -> Extra<G, K, Sd>
    where
        Order<K>: ValidOrder,
    {
        let mut jr_inv = [G::Jac::identity(); K];
        let mut neg_jl_inv = [G::Jac::identity(); K];
        for j in 1..K {
            let (jri, jli) = G::jr_jl_inv(&seg.d[j]);
            jr_inv[j] = jri;
            neg_jl_inv[j] = jli.neg();
        }
        Extra {
            jr_inv,
            neg_jl_inv,
            ad_inv: Sd::init_ad_inv(window),
        }
    }

    /// For `Sd = Right`, each control is perturbed as `X_m Exp(δ_m)` and the value as
    /// `X Exp(ε)`: one forward pass keeps `R_j`, `ω^(j)`, `ω̇^(j)`, one backward pass carries `T_j`
    /// and `C_j`. For `Sd = Left`, they are derived by `Ad_X J Ad_{X_m⁻¹}` for the value and
    /// `J Ad_{X_m⁻¹}` for the velocity and acceleration, which are tangents with no output side.
    ///
    /// At `D = 3` the forward pass also forms the jerk, by `kinematics`'s operations, and no
    /// Jacobian of it (`0120`).
    fn kinematics_jacobians<const K: usize, Sd: SplineSide, const D: usize>(
        seg: &Seg<G, K>,
        extra: &Extra<G, K, Sd>,
        w: &Weights<G::Scalar, K, D>,
    ) -> (Kinematics<G>, ControlJacobians<G, K>)
    where
        Order<K>: ValidOrder,
    {
        let d = &seg.d;
        let id = G::Jac::identity();
        let zero_jac = id.scale(G::Scalar::zero());
        let zero = G::Tangent::zero();

        // Forward: the recursion of `kinematics`, keeping what the partials read.
        let mut r = [id; K];
        // `R_j ω^(j-1)` and `R_j ω̇^(j-1)`, kept for the step partials rather than re-applied.
        let mut r_vel = [zero; K];
        let mut r_acc = [zero; K];
        let mut vel_at = [zero; K];
        let mut x = seg.x0;
        let (mut vel, mut acc, mut jerk) = (zero, zero, zero);
        for j in 1..K {
            let a = G::exp(&d[j].scale(w.lambda[j]));
            x = x * a;
            // `R_j` carries the value's Jacobian too (`T_j`), so it is formed at every `D`.
            r[j] = a.inverse().adjoint();
            if D >= 1 {
                // Peeled at `j = 1` exactly as `kinematics`, so the two agree to the bit.
                let carried = |x: &G::Tangent| if j > 1 { r[j].apply(x) } else { *x };
                r_vel[j] = carried(&vel);
                vel = r_vel[j].add(&d[j].scale(w.dot[j]));
                vel_at[j] = vel;
                if D >= 2 {
                    r_acc[j] = carried(&acc);
                    // As `kinematics`: `β_j` and its scale first (`0120`).
                    let beta = G::ad(&vel).apply(&d[j]);
                    let coriolis = beta.scale(w.dot[j]);
                    acc = r_acc[j].add(&d[j].scale(w.ddot[j])).add(&coriolis);
                    if D >= 3 {
                        let r_jerk = carried(&jerk);
                        jerk = jerk_step::<G, K, D>(&r_jerk, &d[j], &beta, &coriolis, &acc, w, j);
                    }
                }
            }
        }

        // Backward: `∂/∂d_j` of each output, carried by `T_j` (and `C_j` into `ω̇`).
        let mut dx = [zero_jac; K];
        let mut dv = [zero_jac; K];
        let mut da = [zero_jac; K];
        let (mut t, mut c) = (id, zero_jac);
        for j in (1..K).rev() {
            // At `j = K − 1`, `T = I` and `C = 0`: the products by them are skipped: the same values,
            // up to the sign of a zero entry.
            let last = j == K - 1;
            let by_t = |m: &G::Jac| if last { *m } else { t.mul(m) };
            let jj = G::jr(&d[j].scale(w.lambda[j]));
            dx[j] = by_t(&jj).scale(w.lambda[j]);
            if D >= 1 {
                let pw = G::ad(&r_vel[j])
                    .mul(&jj)
                    .scale(w.lambda[j])
                    .add(&id.scale(w.dot[j]));
                dv[j] = by_t(&pw);
                if D >= 2 {
                    let ad_d = G::ad(&d[j]);
                    let pa = G::ad(&r_acc[j])
                        .mul(&jj)
                        .scale(w.lambda[j])
                        .add(&id.scale(w.ddot[j]))
                        .add(&G::ad(&vel_at[j]).scale(w.dot[j]))
                        .add(&ad_d.mul(&pw).scale(-w.dot[j]));
                    da[j] = if last {
                        pa
                    } else {
                        c.mul(&pw).add(&t.mul(&pa))
                    };
                    // `C_{j-1} = C_j R_j − λ̇_j T_j ad(d_j) R_j`, read before `T` moves.
                    let turned = by_t(&ad_d).mul(&r[j]).scale(-w.dot[j]);
                    c = if last {
                        turned
                    } else {
                        c.mul(&r[j]).add(&turned)
                    };
                }
            }
            t = by_t(&r[j]);
        }

        // Per increment: `d_j` reads control `j` by `J_r⁻¹(d_j)` and control `j − 1` by
        // `−J_l⁻¹(d_j)`. Ascending `j` sets control `j`'s term at `j` before adding its term at
        // `j + 1`, the order §21 states; control 0 starts from `T_0` for the value. Rows above `D`
        // stay zero and cost no product.
        let mut jac: ControlJacobians<G, K> = ControlJacobians {
            value: [zero_jac; K],
            vel: [zero_jac; K],
            acc: [zero_jac; K],
        };
        jac.value[0] = t;
        for j in 1..K {
            let (on_j, on_prev) = (&extra.jr_inv[j], &extra.neg_jl_inv[j]);
            jac.value[j - 1] = jac.value[j - 1].add(&dx[j].mul(on_prev));
            jac.value[j] = dx[j].mul(on_j);
            if D >= 1 {
                jac.vel[j - 1] = jac.vel[j - 1].add(&dv[j].mul(on_prev));
                jac.vel[j] = dv[j].mul(on_j);
            }
            if D >= 2 {
                jac.acc[j - 1] = jac.acc[j - 1].add(&da[j].mul(on_prev));
                jac.acc[j] = da[j].mul(on_j);
            }
        }

        Sd::apply_side::<G, K, D>(&extra.ad_inv, &x, &mut jac);
        let kin = Kinematics {
            value: x,
            vel,
            acc,
            jerk,
        };
        (kin, jac)
    }
}

/// `NUMERICS.md` §21's jerk step, `R_j ω̈^(j−1)` already carried: `+ λ⃛ d + λ̈ β + λ̇ ad(d)(λ̇ β − 2ω̇)`
/// left to right, with `β = ad(ω^(j)) d`, `λ̇ β` and `ω̇ = ω̇^(j)` as the `D = 2` step formed them
/// (`0120` decision 2). Taking `λ̇ β` formed saves a scale per increment, at the same bits.
#[inline(always)]
fn jerk_step<G: LieGroup, const K: usize, const D: usize>(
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
