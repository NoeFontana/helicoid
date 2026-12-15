//! Control Jacobians by backward accumulation, `O(K)` per sample (`NUMERICS.md` §21, `0114`,
//! `0129`).

use helicoid::{Jac, Left, LieGroup, Right, Side, Tangent};
use helicoid_linalg::{Blend, Real};

use crate::order::{Order, ValidOrder};
use crate::segment::{jerk_step, Kinematics, Segment};
use crate::weights::Weights;

mod sealed {
    use super::*;

    pub trait SplineSide: Side {
        type AdInv<G: LieGroup, const K: usize>: Copy;
        fn init_ad_inv<G: LieGroup, const K: usize>(window: &[G; K]) -> Self::AdInv<G, K>;
        fn blend_ad_inv<G: LieGroup, const K: usize>(
            m: <G::Scalar as Real>::Mask,
            t: Self::AdInv<G, K>,
            f: Self::AdInv<G, K>,
        ) -> Self::AdInv<G, K>;
        fn fmt_ad_inv<G: LieGroup, const K: usize>(
            ad: &Self::AdInv<G, K>,
            s: &mut core::fmt::DebugStruct<'_, '_>,
        ) where
            G::Jac: core::fmt::Debug;
        fn apply_side<G: LieGroup, const K: usize, const D: usize>(
            ad_inv: &Self::AdInv<G, K>,
            x: &G,
            jac: &mut ControlJacobians<G, K>,
        );
    }

    impl SplineSide for Right {
        type AdInv<G: LieGroup, const K: usize> = ();

        #[inline]
        fn init_ad_inv<G: LieGroup, const K: usize>(_window: &[G; K]) {}

        #[inline]
        fn blend_ad_inv<G: LieGroup, const K: usize>(
            _m: <G::Scalar as Real>::Mask,
            _t: (),
            _f: (),
        ) {
        }

        fn fmt_ad_inv<G: LieGroup, const K: usize>(
            _ad: &(),
            s: &mut core::fmt::DebugStruct<'_, '_>,
        ) {
            s.field("ad_inv", &());
        }

        #[inline]
        fn apply_side<G: LieGroup, const K: usize, const D: usize>(
            _ad_inv: &(),
            _x: &G,
            _jac: &mut ControlJacobians<G, K>,
        ) {
        }
    }

    impl SplineSide for Left {
        type AdInv<G: LieGroup, const K: usize> = [G::Jac; K];

        #[inline]
        fn init_ad_inv<G: LieGroup, const K: usize>(window: &[G; K]) -> [G::Jac; K] {
            core::array::from_fn(|m| window[m].inverse().adjoint())
        }

        #[inline]
        fn blend_ad_inv<G: LieGroup, const K: usize>(
            m: <G::Scalar as Real>::Mask,
            t: [G::Jac; K],
            f: [G::Jac; K],
        ) -> [G::Jac; K] {
            <[G::Jac; K]>::blend(m, t, f)
        }

        fn fmt_ad_inv<G: LieGroup, const K: usize>(
            ad: &[G::Jac; K],
            s: &mut core::fmt::DebugStruct<'_, '_>,
        ) where
            G::Jac: core::fmt::Debug,
        {
            s.field("ad_inv", ad);
        }

        #[inline]
        fn apply_side<G: LieGroup, const K: usize, const D: usize>(
            ad_inv: &[G::Jac; K],
            x: &G,
            jac: &mut ControlJacobians<G, K>,
        ) {
            let ad_x: G::Jac = x.adjoint();
            for (m, inv) in ad_inv.iter().enumerate() {
                jac.value[m] = ad_x.mul(&jac.value[m]).mul(inv);
                if D >= 1 {
                    jac.vel[m] = jac.vel[m].mul(inv);
                }
                if D >= 2 {
                    jac.acc[m] = jac.acc[m].mul(inv);
                }
            }
        }
    }
}

/// Perturbation side of a [`JacSegment`]: sealed to [`Right`] (the default) and [`Left`]
/// (`0129`).
pub trait SplineSide: Side + sealed::SplineSide {}

impl SplineSide for Right {}
impl SplineSide for Left {}

/// The Jacobians of a spline's value, velocity and acceleration with respect to each control.
///
/// Row `m` is with respect to control `m`, perturbed on the evaluation's side. A derivative above
/// the weights' `D` is zero. The jerk has no row: at `D = 3` the evaluation forms it as a value
/// only, and these rows are the `D = 2` ones to the bit (`0120` decisions 4 and 5).
#[derive(Clone, Copy, Debug)]
pub struct ControlJacobians<G: LieGroup, const K: usize> {
    /// `∂X/∂δ_m`, the value perturbed on the same side as the controls.
    pub value: [G::Jac; K],
    /// `∂ω/∂δ_m`.
    pub vel: [G::Jac; K],
    /// `∂ω̇/∂δ_m`.
    pub acc: [G::Jac; K],
}

impl<G: LieGroup, const K: usize> Blend<G::Scalar> for ControlJacobians<G, K> {
    #[inline]
    fn blend(m: <G::Scalar as Real>::Mask, t: Self, f: Self) -> Self {
        Self {
            value: <[G::Jac; K]>::blend(m, t.value, f.value),
            vel: <[G::Jac; K]>::blend(m, t.vel, f.vel),
            acc: <[G::Jac; K]>::blend(m, t.acc, f.acc),
        }
    }
}

/// A [`Segment`] plus what every Jacobian sample on it shares: `J_r⁻¹(d_j)`, `−J_l⁻¹(d_j)` and,
/// for `Sd = Left`, `Ad_{X_m⁻¹}`, formed once per segment (`0129`).
///
/// Separate from `Segment` so that value-only callers never pay for the inverse Jacobians
/// (`0114` decision 5), and specialized by `Sd` (defaulting to [`Right`]) so `Right` callers
/// pay neither `inverse().adjoint()` nor `[G::Jac; K]` stack storage.
pub struct JacSegment<G: LieGroup, const K: usize, Sd: SplineSide = Right> {
    seg: Segment<G, K>,
    jr_inv: [G::Jac; K],
    /// `−J_l⁻¹(d_j)`, negated once here rather than once per sample; the negation is exact.
    neg_jl_inv: [G::Jac; K],
    ad_inv: Sd::AdInv<G, K>,
}

impl<G: LieGroup, const K: usize, Sd: SplineSide> Clone for JacSegment<G, K, Sd> {
    #[inline]
    fn clone(&self) -> Self {
        *self
    }
}

impl<G: LieGroup, const K: usize, Sd: SplineSide> Copy for JacSegment<G, K, Sd> {}

impl<G: LieGroup, const K: usize, Sd: SplineSide> core::fmt::Debug for JacSegment<G, K, Sd>
where
    G: core::fmt::Debug,
    G::Tangent: core::fmt::Debug,
    G::Jac: core::fmt::Debug,
{
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        let mut s = f.debug_struct("JacSegment");
        s.field("seg", &self.seg)
            .field("jr_inv", &self.jr_inv)
            .field("neg_jl_inv", &self.neg_jl_inv);
        Sd::fmt_ad_inv::<G, K>(&self.ad_inv, &mut s);
        s.finish()
    }
}

impl<G: LieGroup, const K: usize, Sd: SplineSide> Blend<G::Scalar> for JacSegment<G, K, Sd> {
    #[inline]
    fn blend(m: <G::Scalar as Real>::Mask, t: Self, f: Self) -> Self {
        Self {
            seg: Segment::blend(m, t.seg, f.seg),
            jr_inv: <[G::Jac; K]>::blend(m, t.jr_inv, f.jr_inv),
            neg_jl_inv: <[G::Jac; K]>::blend(m, t.neg_jl_inv, f.neg_jl_inv),
            ad_inv: Sd::blend_ad_inv::<G, K>(m, t.ad_inv, f.ad_inv),
        }
    }
}

impl<G: LieGroup, const K: usize, Sd: SplineSide> JacSegment<G, K, Sd>
where
    Order<K>: ValidOrder,
{
    /// The segment whose controls are `window`, with its Jacobian factors for side `Sd`.
    ///
    /// # Domain
    ///
    /// As [`Segment::new`]: any window.
    #[inline]
    pub fn new(window: &[G; K]) -> Self {
        let seg = Segment::new(window);
        let mut jr_inv = [G::Jac::identity(); K];
        let mut neg_jl_inv = [G::Jac::identity(); K];
        // On a vector space every one of these is `I` or `−I` and none is read (`0125`).
        if !G::VECTOR_SPACE {
            for j in 1..K {
                let (jri, jli) = G::jr_jl_inv(&seg.d[j]);
                jr_inv[j] = jri;
                neg_jl_inv[j] = jli.neg();
            }
        }
        Self {
            seg,
            jr_inv,
            neg_jl_inv,
            ad_inv: Sd::init_ad_inv(window),
        }
    }

    /// The underlying segment, for value-only samples on the same window.
    #[inline]
    pub fn segment(&self) -> &Segment<G, K> {
        &self.seg
    }

    /// The kinematics and their Jacobians with respect to every control, on side `Sd`.
    ///
    /// For `Sd = Right`, each control is perturbed as `X_m Exp(δ_m)` and the value as
    /// `X Exp(ε)`: one forward pass keeps `R_j`, `ω^(j)`, `ω̇^(j)`, one backward pass carries `T_j`
    /// and `C_j`. For `Sd = Left`, they are derived by `Ad_X J Ad_{X_m⁻¹}` for the value and
    /// `J Ad_{X_m⁻¹}` for the velocity and acceleration, which are tangents with no output side.
    ///
    /// At `D = 3` the forward pass also forms the jerk, by `Segment::kinematics`'s operations, and
    /// no Jacobian of it (`0120`).
    ///
    /// On a vector space there is no backward pass: the kinematics are `Segment::kinematics`'s,
    /// and control `m`'s Jacobian is `b⁽ʳ⁾_m I` on either side, `b⁽ʳ⁾_m = h⁻ʳ (d/du)ʳ b_m` formed
    /// as the weights are, the basis mirrored at `1 − u` from `u = 1/2` (`0125`).
    pub fn kinematics_jacobians<const D: usize>(
        &self,
        w: &Weights<G::Scalar, K, D>,
    ) -> (Kinematics<G>, ControlJacobians<G, K>) {
        if G::VECTOR_SPACE {
            return self.vector_jacobians(w);
        }
        let d = &self.seg.d;
        let id = G::Jac::identity();
        let zero_jac = id.scale(G::Scalar::zero());
        let zero = G::Tangent::zero();

        // Forward: the recursion of `Segment::kinematics`, keeping what the partials read.
        let mut r = [id; K];
        // `R_j ω^(j-1)` and `R_j ω̇^(j-1)`, kept for the step partials rather than re-applied.
        let mut r_vel = [zero; K];
        let mut r_acc = [zero; K];
        let mut vel_at = [zero; K];
        let mut x = self.seg.x0;
        let (mut vel, mut acc, mut jerk) = (zero, zero, zero);
        for j in 1..K {
            let a = G::exp(&d[j].scale(w.lambda[j]));
            x = x * a;
            // `R_j` carries the value's Jacobian too (`T_j`), so it is formed at every `D`.
            r[j] = a.inverse().adjoint();
            if D >= 1 {
                // Peeled at `j = 1` exactly as `Segment::kinematics`, so the two agree to the bit.
                let carried = |x: &G::Tangent| if j > 1 { r[j].apply(x) } else { *x };
                r_vel[j] = carried(&vel);
                vel = r_vel[j].add(&d[j].scale(w.dot[j]));
                vel_at[j] = vel;
                if D >= 2 {
                    r_acc[j] = carried(&acc);
                    // As `Segment::kinematics`: `β_j` and its scale first (`0120`).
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
            let jj = G::jr(&d[j].scale(w.lambda[j]));
            dx[j] = t.mul(&jj).scale(w.lambda[j]);
            if D >= 1 {
                let pw = G::ad(&r_vel[j])
                    .mul(&jj)
                    .scale(w.lambda[j])
                    .add(&id.scale(w.dot[j]));
                dv[j] = t.mul(&pw);
                if D >= 2 {
                    let ad_d = G::ad(&d[j]);
                    let pa = G::ad(&r_acc[j])
                        .mul(&jj)
                        .scale(w.lambda[j])
                        .add(&id.scale(w.ddot[j]))
                        .add(&G::ad(&vel_at[j]).scale(w.dot[j]))
                        .add(&ad_d.mul(&pw).scale(-w.dot[j]));
                    da[j] = c.mul(&pw).add(&t.mul(&pa));
                    // `C_{j-1} = C_j R_j − λ̇_j T_j ad(d_j) R_j`, read before `T` moves.
                    c = c.mul(&r[j]).add(&t.mul(&ad_d).mul(&r[j]).scale(-w.dot[j]));
                }
            }
            t = t.mul(&r[j]);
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
            let (on_j, on_prev) = (&self.jr_inv[j], &self.neg_jl_inv[j]);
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

        Sd::apply_side::<G, K, D>(&self.ad_inv, &x, &mut jac);
        let kin = Kinematics {
            value: x,
            vel,
            acc,
            jerk,
        };
        (kin, jac)
    }

    /// `0125`'s vector-space Jacobians: `k I` with `k = h⁻ʳ (Horner / (K−1)!)` of control `m`'s
    /// mirrored basis row, for `r ≤ min(D, 2)`; a row that is not formed is zero. The kinematics
    /// are [`Segment::kinematics`]'s, its value on the same row.
    fn vector_jacobians<const D: usize>(
        &self,
        w: &Weights<G::Scalar, K, D>,
    ) -> (Kinematics<G>, ControlJacobians<G, K>) {
        let b = w.basis_rows(2);
        let id = G::Jac::identity();
        let row = |r: usize| -> [G::Jac; K] {
            if r <= D && r < K {
                let h = w.inv_h_pow(r);
                core::array::from_fn(|m| id.scale(if r == 0 { b[r][m] } else { h * b[r][m] }))
            } else {
                [id.scale(G::Scalar::zero()); K]
            }
        };
        let jac = ControlJacobians {
            value: row(0),
            vel: row(1),
            acc: row(2),
        };
        (self.seg.vector_kinematics(w, &b[0]), jac)
    }
}
