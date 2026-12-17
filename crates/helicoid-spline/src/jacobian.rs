//! Control Jacobians by backward accumulation, `O(K)` per sample (`NUMERICS.md` §21, `0114`,
//! `0129`).

use helicoid::{Jac, Left, LieGroup, Right, Side};
use helicoid_linalg::{Blend, Real};

use crate::kernel::imp::Imp;
use crate::kernel::SplineGroup;
use crate::order::{Order, ValidOrder};
use crate::segment::{Kinematics, Segment};
use crate::weights::Weights;

pub(crate) mod sealed {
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

/// A [`Segment`] plus what every Jacobian sample on it shares, formed once per segment by the
/// group's [`Kernel`](crate::Kernel) for side `Sd` (`0129`, `0125`). For
/// [`Cumulative`](crate::Cumulative): `J_r⁻¹(d_j)`, `−J_l⁻¹(d_j)` and, for `Sd = Left`,
/// `Ad_{X_m⁻¹}`.
///
/// Separate from `Segment` so that value-only callers never pay for the inverse Jacobians
/// (`0114` decision 5), and specialized by `Sd` (defaulting to [`Right`]) so `Right` callers
/// pay neither `inverse().adjoint()` nor `[G::Jac; K]` stack storage.
pub struct JacSegment<G: SplineGroup, const K: usize, Sd: SplineSide = Right> {
    seg: Segment<G, K>,
    extra: <G::Kernel as Imp<G>>::Extra<K, Sd>,
}

impl<G: SplineGroup, const K: usize, Sd: SplineSide> Clone for JacSegment<G, K, Sd> {
    #[inline]
    fn clone(&self) -> Self {
        *self
    }
}

impl<G: SplineGroup, const K: usize, Sd: SplineSide> Copy for JacSegment<G, K, Sd> {}

impl<G: SplineGroup, const K: usize, Sd: SplineSide> core::fmt::Debug for JacSegment<G, K, Sd>
where
    Segment<G, K>: core::fmt::Debug,
    <G::Kernel as Imp<G>>::Extra<K, Sd>: core::fmt::Debug,
{
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        f.debug_struct("JacSegment")
            .field("seg", &self.seg)
            .field("extra", &self.extra)
            .finish()
    }
}

impl<G: SplineGroup, const K: usize, Sd: SplineSide> Blend<G::Scalar> for JacSegment<G, K, Sd> {
    #[inline]
    fn blend(m: <G::Scalar as Real>::Mask, t: Self, f: Self) -> Self {
        Self {
            seg: Segment::blend(m, t.seg, f.seg),
            extra: <<G::Kernel as Imp<G>>::Extra<K, Sd>>::blend(m, t.extra, f.extra),
        }
    }
}

impl<G: SplineGroup, const K: usize, Sd: SplineSide> JacSegment<G, K, Sd>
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
        let extra = G::Kernel::extra::<K, Sd>(window, &seg.inner);
        Self { seg, extra }
    }

    /// The underlying segment, for value-only samples on the same window.
    #[inline]
    pub fn segment(&self) -> &Segment<G, K> {
        &self.seg
    }

    /// The kinematics and their Jacobians with respect to every control, on side `Sd`.
    ///
    /// For `Sd = Right`, each control is perturbed as `X_m Exp(δ_m)` and the value as
    /// `X Exp(ε)`; for [`Cumulative`](crate::Cumulative), one forward pass keeps `R_j`, `ω^(j)`,
    /// `ω̇^(j)` and one backward pass carries `T_j` and `C_j`. For `Sd = Left`, they are
    /// `Ad_X J Ad_{X_m⁻¹}` for the value and `J Ad_{X_m⁻¹}` for the velocity and acceleration,
    /// which are tangents with no output side.
    ///
    /// At `D = 3` the evaluation also forms the jerk, by [`Segment::kinematics`]'s operations, and
    /// no Jacobian of it (`0120`).
    #[inline]
    pub fn kinematics_jacobians<const D: usize>(
        &self,
        w: &Weights<G::Scalar, K, D>,
    ) -> (Kinematics<G>, ControlJacobians<G, K>) {
        G::Kernel::kinematics_jacobians::<K, Sd, D>(&self.seg.inner, &self.extra, w)
    }
}
