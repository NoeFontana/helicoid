//! SO(3): the rotation group on the unit quaternion (`docs/PHASE3.md` §4).
//!
//! `Exp` and `Log` are `NUMERICS.md` §3.1 and §3.2 over the grouped kernels of
//! `crate::coeffs`, which is what makes this the kernel's first consumer: `exp_coeffs` answers
//! `(k, cos θ/2)` in **one** `branch`, as §4's group rule asks, and `log_ratio` takes the swept
//! `r` switch on `s = n²/w²`. The conformance subject that scores those two kernels over
//! `so3_exp` and `so3_log` is `xtask`'s; this type is the shipped path it scores.
//!
//! `Jac = Mat3<S>`: SO(3)'s adjoint *is* a rotation matrix (`NUMERICS.md` §3.5,
//! `Ad_R = R`), so there is no structure to exploit below a dense `3 x 3` and `0005`'s structured
//! type is the matrix itself.
//!
//! The module is public for the integrated exponentials [`gamma1`], [`gamma2`] and
//! [`gamma_apply_jacobians`] (`docs/PHASE5.md` §4, `0064`) and the weighted chordal mean
//! [`chordal_mean`] (`0122`); the group and its tangent are also at the crate root.

mod chordal;
pub(crate) mod frame;
mod gamma;
pub use chordal::chordal_mean;
pub use gamma::{
    exp_gamma_apply, exp_gamma_apply_jacobians, gamma1, gamma2, gamma_apply_jacobians,
    GammaJacobians,
};

use crate::coeffs::{
    exp_coeffs, jr_coeffs_sinc, jr_inv_coeff, log_ratio_scale, log_ratio_short,
    log_ratio_takes_short_arm,
};
use crate::quat::Quat;
use crate::side::Side;
use crate::traits::{debug_assert_invertible, tie_dof, Jac, LieGroup, Tangent};
use core::array;
use core::ops::Mul;
use helicoid_linalg::{hat, Blend, Mask, Mat3, Matrix, Precision, Real, StridedMut, Vec3, Vector};

/// A rotation, stored as a unit quaternion (Hamilton, `w` first, active — `0002`).
///
/// The group law is `Mul`, never `Add`:
///
/// ```
/// use helicoid::{LieGroup, SO3, SO3Tangent};
/// use helicoid_linalg::Vector;
/// let r = SO3::<f64>::exp(&SO3Tangent { phi: Vector([0.0, 0.0, core::f64::consts::FRAC_PI_2]) });
/// let p = r * Vector([1.0, 0.0, 0.0]);
/// assert!((p.0[1] - 1.0).abs() < 1e-15);
/// ```
#[repr(transparent)]
#[derive(Clone, Copy, Debug)]
pub struct SO3<S>(Quat<S>);

/// A tangent vector of [`SO3`]: the rotation vector `phi`, in dense order (`0002`).
#[repr(C)]
#[derive(Clone, Copy, Debug)]
pub struct SO3Tangent<S> {
    /// The rotation vector `φ = θ n̂`; `write_dense` writes its components in index order.
    pub phi: Vec3<S>,
}

/// `x·x + y·y + z·z` left to right: `θ²` and `n²` are dot products (`NUMERICS.md` §2.1), and this
/// order is the one the kernels and the corpus were scored against.
#[inline]
pub(crate) fn norm_sq<S: Real>(v: Vec3<S>) -> S {
    let [x, y, z] = v.0;
    (x * x + y * y) + z * z
}

/// `a · φ^`, with `φ^`'s three structural zeros skipped (`NUMERICS.md` §2.1).
///
/// Every product of Barfoot's `Q` (§5.3) and every `W²` in the crate has a `hat` matrix on the
/// right, and `Matrix::mul` cannot skip its zeros: `0 · x` is not `0` for a NaN or an infinite `x`,
/// so LLVM may not fold it and D16 forbids the fast-math that would let it. Doing it here is
/// **18 multiplications and 9 additions against 27 and 18**.
///
/// **Measured** (`PHASE3.md` §11, `f64`, against this tree at `966d715`): it takes `jr` to
/// 0.14–0.44 of its time, `jr_inv` to 0.15–0.33, `adjoint` to 0.37–0.39 and `rminus_jacobians` to
/// 0.44–0.62, across SO(3), SE(3) and SE₂(3) — more than the `216 → 144` multiplications of
/// `SEn3::jr` account for, so part of it is that a chain of generic `Matrix::mul` calls generates
/// worse code than the entries written out. `se3/exp`, which reaches no matrix product, held at
/// 0.999–1.005 inside its floor.
///
/// Bit-identical to `*a * hat(v)` for finite entries: `hat`'s zero sits at `k == c`, `sum` adds
/// the three terms left to right, and `x + ±0` is `x`. It differs in two stated cases — a partial
/// sum of exactly `∓0` keeps its own sign instead of being normalized to `+0` by the dropped term,
/// and a non-finite entry of `a` no longer poisons the whole column through `0 · x` — and
/// `so3_tests::the_structured_product_is_the_generic_one_to_the_bit` is what measures that.
///
/// The operands are `Matrix::mul`'s, in its order: `a`'s entry times the entry `hat` *stores*, so
/// `-y` and not `-(a · y)`.
#[inline]
pub(crate) fn mul_hat<S: Real>(a: &Mat3<S>, v: Vec3<S>) -> Mat3<S> {
    let [x, y, z] = v.0;
    Matrix::from_rows(array::from_fn(|r| {
        let (a0, a1, a2) = (a.get(r, 0), a.get(r, 1), a.get(r, 2));
        Vector([a1 * z + a2 * -y, a0 * -z + a2 * x, a0 * y + a1 * -x])
    }))
}

/// `φ^ · b`, the mirror of [`mul_hat`]: `hat`'s zero sits at `k == r` here, and the same 18
/// multiplications and 9 additions apply. `SEn3::adjoint`'s `[x_i]_× R` is its call site.
#[inline]
pub(crate) fn hat_mul<S: Real>(v: Vec3<S>, b: &Mat3<S>) -> Mat3<S> {
    let [x, y, z] = v.0;
    let col = |c: usize| (b.get(0, c), b.get(1, c), b.get(2, c));
    Matrix::from_cols(array::from_fn(|c| {
        let (b0, b1, b2) = col(c);
        Vector([-z * b1 + y * b2, z * b0 + -x * b2, -y * b0 + x * b1])
    }))
}

/// `W²` of `W = φ^`, its six distinct entries as `mul_hat(&hat(φ), φ)` rounds them, for
/// [`HatSq::poly`]'s `s0 I + s1 W + s2 W²`: `J_r`, `J_r⁻¹` and `Γ₂` (`0066`).
///
/// Formed **before** the coefficients, by its callers: it does not depend on them, so the
/// out-of-order core can overlap it with the out-of-line coefficient `branch` instead of running
/// it after, on the result's critical path. A scheduling argument, not a measurement: no bench row
/// moved either way (`0066`).
#[derive(Clone, Copy)]
pub(crate) struct HatSq<S: Real> {
    phi: Vec3<S>,
    /// `W²ᵢᵢ`: `−(z² + y²)`, `−(z² + x²)`, `−(y² + x²)`.
    diag: [S; 3],
    /// `W²₀₁ = xy`, `W²₀₂ = xz`, `W²₁₂ = yz`, each equal to its transpose.
    off: [S; 3],
}

impl<S: Real> HatSq<S> {
    #[inline]
    pub(crate) fn of(phi: Vec3<S>) -> Self {
        let [x, y, z] = phi.0;
        Self {
            phi,
            diag: [-(z * z + y * y), -(z * z + x * x), -(y * y + x * x)],
            off: [x * y, x * z, y * z],
        }
    }

    /// `s0 I + s1 W + s2 W²`, entry by entry: **15 multiplications and 12 additions** with
    /// [`HatSq::of`], against 36 and 27 for the three-matrix sum `(I s0 + W s1) + mul_hat(W, φ) s2`,
    /// which pays for `W`'s and `I`'s structural zeros (LLVM may not fold `0 · x` or `x + 0`, D16)
    /// and for `W²`'s symmetric half twice.
    ///
    /// Each entry is that sum's to the bit for finite operands: `mul_hat`'s diagonal `(−z)z + y(−y)`
    /// is `−(z² + y²)` exactly, its off-diagonal pair `0·(−z) + yx` and `0·z + (−x)(−y)` is `xy`, and
    /// the dropped terms are exact zeros. They differ only where a dropped `±0` would have set the
    /// sign of a zero result, and where a non-finite `s1` would have reached the diagonal through
    /// `0 · s1`; `hat_poly_is_the_three_matrix_sum` pins both.
    #[inline]
    pub(crate) fn poly(&self, s0: S, s1: S, s2: S) -> Mat3<S> {
        let [x, y, z] = self.phi.0;
        let [d0, d1, d2] = self.diag;
        let (wx, wy, wz) = (s1 * x, s1 * y, s1 * z);
        let [qxy, qxz, qyz] = self.off.map(|o| s2 * o);
        Matrix::from_rows([
            Vector([s0 + s2 * d0, -wz + qxy, wy + qxz]),
            Vector([wz + qxy, s0 + s2 * d1, -wx + qyz]),
            Vector([-wy + qxz, wx + qyz, s0 + s2 * d2]),
        ])
    }

    /// [`HatSq::poly`], whose diagonal is `s0 + s2 W²ᵢᵢ`, except where `far`: there it is
    /// `t0 + s2 φᵢ²`, `W² = φφᵗ − θ²I` with `s0 − s2θ²` taken whole as `t0`, a sum of two terms of one
    /// sign where `s0 + s2 W²ᵢᵢ` cancels (`0089`). The off-diagonal is `poly`'s to the bit.
    #[inline]
    pub(crate) fn poly_far(&self, s0: S, s1: S, s2: S, t0: S, far: S::Mask) -> Mat3<S> {
        let [x, y, z] = self.phi.0;
        let [d0, d1, d2] = self.diag;
        let (wx, wy, wz) = (s1 * x, s1 * y, s1 * z);
        let [qxy, qxz, qyz] = self.off.map(|o| s2 * o);
        // The two sums are selected: blending their operands instead read 1.09-1.13x `main` near
        // the identity against 1.06-1.07x (`0089`).
        let diag = |p: S, d: S| S::select(far, t0 + s2 * (p * p), s0 + s2 * d);
        Matrix::from_rows([
            Vector([diag(x, d0), -wz + qxy, wy + qxz]),
            Vector([wz + qxy, diag(y, d1), -wx + qyz]),
            Vector([-wy + qxz, wx + qyz, diag(z, d2)]),
        ])
    }
}

/// `Exp φ = (cos(θ/2), k φ)` from its coefficients: [`SO3::exp`]'s body, which
/// `so3::exp_gamma_apply` shares so that its rotation is `exp`'s to the bit (`0119`).
///
/// Built field by field, not through `Quat::from_wxyz_unchecked`. That constructor's
/// `debug_assert!` is for a *caller* handing in a quaternion it claims is unit; `Exp`'s output is
/// unit by construction, to the rounding its own strata record, so the check has nothing to add
/// here. It would also turn a NaN tangent into a panic, where a value function owes its caller NaN
/// — which is what `laws::dual_value_is_plain_value` asks for.
#[inline]
pub(crate) fn exp_from<S: Real>(phi: Vec3<S>, k: S, cos_half: S) -> SO3<S> {
    let [x, y, z] = phi.0;
    SO3(Quat {
        w: cos_half,
        x: k * x,
        y: k * y,
        z: k * z,
    })
}

/// `m` applied to a `D`-vector, for the `sandwich` whose `D` is `3` by its own assertion. Written
/// out because a `Matrix<S, D, D>` column is not a `Vec3<S>` to the type checker, as `SEn3Jac`
/// does the same thing for the same reason; the sum is left to right, as `Mul<Vector>` forms it,
/// so every entry is bit-identical to the dense product.
#[inline]
fn apply_rows<S: Real, const D: usize>(m: &Mat3<S>, v: &Vector<S, D>) -> Vector<S, D> {
    let rows = [m.row(0).0, m.row(1).0, m.row(2).0];
    Vector(array::from_fn(|r| {
        let a = rows[r];
        (a[0] * v.0[0] + a[1] * v.0[1]) + a[2] * v.0[2]
    }))
}

impl<S: Real> SO3<S> {
    /// The rotation of `q`, moved in and checked by nothing.
    ///
    /// # Domain
    ///
    /// The drift band, `| ‖q‖² - 1 | <= 2^-26.29` (`f64`) or `2^-11.79` (`f32`), where one
    /// [`renormalize`](SO3::renormalize) step normalizes. Nothing is asserted, in debug or
    /// release, and NaN propagates. A caller who *vouches* that `q` is unit builds it with
    /// [`Quat::from_wxyz_unchecked`], which asserts the tighter `2^-40`. A caller whose chains
    /// drift by design *carries* it here from a struct literal or [`Quat::from_xyzw`]. Each
    /// operation's error on a carried `q` is its first-order term in `η = ‖q‖² - 1`, which
    /// `NUMERICS.md` §12 states (`0058`).
    #[inline]
    pub fn from_quat_unchecked(q: Quat<S>) -> Self {
        Self(q)
    }

    /// The rotation of any non-zero quaternion, normalized (`0027` decision 4).
    #[inline]
    pub fn from_quat_normalized(q: Quat<S>) -> Self {
        Self(Quat::from_wxyz_normalized(q.w, q.x, q.y, q.z))
    }

    /// The stored quaternion.
    #[inline]
    pub fn quat(&self) -> Quat<S> {
        self.0
    }

    /// `R(q)`, the rotation matrix (`NUMERICS.md` §1).
    #[inline]
    pub fn to_matrix(&self) -> Mat3<S> {
        self.0.to_matrix()
    }

    /// The rotation of a `3 x 3` matrix by Shepperd's method (`NUMERICS.md` §3.4): the largest of
    /// `{tr R, R00, R11, R22}` through nested `branch`es picks a column of `K(R) + I`, which is
    /// `4 q_j q` (SO.12(b)), and Shepperd's quotients, `½√c_j` and the column over `2√c_j`, are `q`
    /// with its pivot positive. Within `16u` of the unit sphere, where every rotation rounded to `S`
    /// lands, they are returned; otherwise the column is normalized (`0079`). An exact rotation, a
    /// signed permutation included, comes back unit to rounding (`0086`). Closed form avoids
    /// iterative convergence failures on degenerate input.
    ///
    /// The selected column's pivot entry is at least `1` (SO.12(c)), so its `sqrt` and the norm's
    /// need no safe argument (`0003` item 3).
    ///
    /// # Domain
    ///
    /// `r` is a rotation matrix. For anything else this returns the nearest quaternion its pivot
    /// admits, which is not a projection onto SO(3); §3.4 projects with
    /// `helicoid_linalg::nearest_rotation` first (`0102`). It does
    /// not panic, in debug or release: NaN propagates, and an entry large enough to overflow the
    /// selected column's squared norm, beyond about `2^511` (`f64`) or `2^63` (`f32`), gives a NaN
    /// quaternion -- garbage in, garbage out. That is why the normalization below is written out
    /// rather than taken from `Quat::from_wxyz_normalized`, whose `debug_assert!` would turn such
    /// a matrix, and an all-NaN one, into a panic. `SO3::exp` and `coeffs`'s `nonnegative` read NaN the same way.
    #[inline]
    pub fn from_matrix(r: &Mat3<S>) -> Self {
        // `get` per entry, each read once: `row(i)` builds and discards a whole `Vec3` per scalar,
        // and the diagonal is wanted four times over (the trace and the three axis candidates).
        let (d0, d1, d2) = (r.get(0, 0), r.get(1, 1), r.get(2, 2));
        let trace = (d0 + d1) + d2;
        // Each axis candidate adds its own diagonal first, as `tf_tree_math` does: measured over
        // the other order on the `θ → π` and `q:w0` strata (`0086`).
        let (c0, c1, c2, c3) = (
            S::one() + trace,
            (S::one() + d0 - d1) - d2,
            (S::one() + d1 - d0) - d2,
            (S::one() + d2 - d0) - d1,
        );
        // `lt` only: `b.lt(a)` is `a > b`, and `Real` has no `PartialOrd` (`0003`).
        let best01 = c1.lt(c0);
        let best23 = c3.lt(c2);
        let first = S::select(best23, c2, c3).lt(S::select(best01, c0, c1));
        // The three off-diagonal differences and sums: `K`'s off-diagonal entries (SO.11).
        let (m01, m10) = (r.get(0, 1), r.get(1, 0));
        let (m02, m20) = (r.get(0, 2), r.get(2, 0));
        let (m12, m21) = (r.get(1, 2), r.get(2, 1));
        let (dx, dy, dz) = (m21 - m12, m02 - m20, m10 - m01);
        let (sx, sy, sz) = (m01 + m10, m02 + m20, m12 + m21);
        // Shepperd's quotients (SO.12(a)): the pivot `½√c_j`, the other three over `2√c_j`. Each
        // arm takes `sqrt` at a safe argument (`0003` item 3): the selected candidate is at least
        // `1`, and an unselected lane reads `1`.
        let pick = [
            first.and(best01),
            first.and(best01.not()),
            first.not().and(best23),
            first.not().and(best23.not()),
        ];
        let half = S::lit(0.5);
        let root = move |i: usize, c: S| {
            let d = S::select(pick[i], c, S::one()).sqrt();
            (half * d, d + d)
        };
        let (w, x, y, z) = S::branch(
            first,
            move || {
                S::branch(
                    best01,
                    move || {
                        let (p, t) = root(0, c0);
                        (p, dx / t, dy / t, dz / t)
                    },
                    move || {
                        let (p, t) = root(1, c1);
                        (dx / t, p, sx / t, sy / t)
                    },
                )
            },
            move || {
                S::branch(
                    best23,
                    move || {
                        let (p, t) = root(2, c2);
                        (dy / t, sx / t, p, sz / t)
                    },
                    move || {
                        let (p, t) = root(3, c3);
                        (dz / t, sy / t, sz / t, p)
                    },
                )
            },
        );
        let q = Quat { w, x, y, z };
        // A rotation rounded to `S` leaves the quotients within `8u` of the sphere, so `16u` keeps
        // every in-domain input on them; a quarter turn's `½√2` and `1/√2` round apart and keep
        // `fl(‖q‖²) = 1`, where a normalization rounds both alike (`0086`). Beyond `16u` the
        // input is scaled, non-orthogonal or NaN, and the pivot's column of `K + I` is normalized
        // (`0079`); its tree must stay the quotients' (`from_matrix_falls_back_on_every_pivot`).
        let eps = S::lit(match S::PRECISION {
            Precision::F64 => 8.0 * f64::EPSILON,
            Precision::F32 => 8.0 * f64::from(f32::EPSILON),
        });
        let near = (q.norm_sq() - S::one()).abs().le(eps);
        Self(S::branch(
            near,
            move || q,
            move || {
                // Scalars, captured by `move`: arms that only select let LLVM merge their reads into
                // one load through a selected stack address, which spills every candidate (`0079`).
                let (w, x, y, z) = S::branch(
                    first,
                    move || S::branch(best01, move || (c0, dx, dy, dz), move || (dx, c1, sx, sy)),
                    move || S::branch(best23, move || (dy, sx, c2, sz), move || (dz, sy, sz, c3)),
                );
                // The same four divisions `Quat::from_wxyz_normalized` performs, in the same order and
                // on the same `norm_sq`, without its `debug_assert!`, for the reason the *Domain* note
                // gives. `n2 * 0` is `+0` for a finite `n2`, so `n` is exact, and NaN for an
                // overflowed one, where `q / n` would otherwise be a finite zero quaternion.
                let n2 = Quat { w, x, y, z }.norm_sq();
                let n = n2.sqrt() + n2 * S::zero();
                Quat {
                    w: w / n,
                    x: x / n,
                    y: y / n,
                    z: z / n,
                }
            },
        ))
    }

    /// `R v` by the quaternion sandwich (`NUMERICS.md` §3.3):
    /// `v' = v + 2w (u × v) + 2 u × (u × v)`, in that order; public as `Mul<Vec3>` (`0129`).
    ///
    /// # Domain
    ///
    /// A unit `q`. The formula equals the rotation of `q/‖q‖` only there: it expands to
    /// `(1 − 2‖u‖²)v + 2w(u×v) + 2u(u·v)`, which is [`to_matrix`](Self::to_matrix)`() * v`, one map
    /// on every `q` (`0092`). Off the unit sphere the corpus's `so3_act` reference takes the
    /// **normalized** rotation: at the `q:nonunit` stratum (`η = ‖q‖² − 1 = 2^-45`) this formula
    /// scores `510.3 u` against it, `2·2^-45/u` exactly. This method is §3.3 as written and
    /// normalizes nothing: `0076` keeps it and excepts that stratum, the gap being `0058`'s
    /// first-order drift term `Rv + η(Rv − v)`.
    #[inline]
    pub(crate) fn act(&self, v: Vec3<S>) -> Vec3<S> {
        let two = S::lit(2.0);
        let u = Vector([self.0.x, self.0.y, self.0.z]);
        let uv = u.cross(v);
        (v + uv.scale(two * self.0.w)) + u.cross(uv).scale(two)
    }

    /// `R` applied to every point in place, forming `R(q)` once (`NUMERICS.md` §3.3).
    ///
    /// Its reference twin is the per-point `R * v` (`NUMERICS.md` §14, tolerance `3 u`),
    /// compared against it by `act_many_matches_reference` as D6 requires. The two are *not*
    /// bit-identical: `R(q)` rounds the nine matrix entries before any point is touched, where
    /// `R * v` rounds the sandwich per point.
    #[inline]
    pub fn act_many(&self, pts: &mut [Vec3<S>]) {
        let r = self.to_matrix();
        for p in pts.iter_mut() {
            *p = r * *p;
        }
    }

    /// `(∂(R p)/∂R, ∂(R p)/∂p)` in the convention of `Sd` (`NUMERICS.md` §2.4): right
    /// `(−R [p]_×, R)`, left `(−[R p]_×, R)`.
    ///
    /// `API.md` §4 lists `act_jacobians` for this group and §2.4 states its rows; `PHASE3.md` §8
    /// is where both are checked against `Dual` differentiation of the action, which
    /// `so3_tests::act_jacobians_differentiate_the_action` does.
    ///
    /// The first element is `Self::Jac` here only because `DOF` is `3`: it is a dense `3 x 3` and
    /// not a structured Jacobian, as `SE3`'s is a dense `3 x 6` (`0005` permits it — the tangent of
    /// no group is its row space).
    #[inline]
    pub fn act_jacobians<Sd: Side>(&self, p: Vec3<S>) -> (Mat3<S>, Mat3<S>) {
        let r = self.to_matrix();
        let left = match Sd::IS_RIGHT {
            true => -mul_hat(&r, p),
            false => -hat(r * p),
        };
        (left, r)
    }

    /// `R⁻¹ v = Rᵀ v` (`NUMERICS.md` §3.3): `R⁻¹ * v`, bit-identical to `self.inverse() * v`
    /// since the conjugate negates `u` exactly (`0103`).
    ///
    /// # Domain
    ///
    /// A unit `q`, as `R * v`'s domain.
    #[inline]
    pub fn inv_act(&self, v: Vec3<S>) -> Vec3<S> {
        self.inverse().act(v)
    }

    /// `(∂(R⁻¹ v)/∂R, ∂(R⁻¹ v)/∂v)` in the convention of `Sd` (`NUMERICS.md` §2.4): right
    /// `([Rᵀv]_×, Rᵀ)`, left `(Rᵀ [v]_×, Rᵀ)` (`0103`).
    ///
    /// The right block is the hat of [`inv_act`](Self::inv_act)'s own sandwich, not `Rᵀ v` through
    /// the matrix: it is `hat(self.inv_act(v))` to the bit, and a caller that also asks for the
    /// value evaluates one sandwich once both are inlined. `Rᵀ` is the transpose of one `R(q)`.
    #[inline]
    pub fn inv_act_jacobians<Sd: Side>(&self, v: Vec3<S>) -> (Mat3<S>, Mat3<S>) {
        let rt = self.to_matrix().transpose();
        let block = match Sd::IS_RIGHT {
            true => hat(self.inv_act(v)),
            false => mul_hat(&rt, v),
        };
        (block, rt)
    }

    /// One step back onto the unit sphere (`NUMERICS.md` §3.6, `0127`): [`Quat::renormalize`] on
    /// the stored quaternion, bit for bit.
    ///
    /// # Domain
    ///
    /// None is asserted, as for [`Quat::renormalize`]: the step is a normalization for
    /// `|‖q‖² − 1| ≤ 2^-17.44` (`f64`) or `2^-7.77` (`f32`), which holds the drift band a
    /// composition chain accumulates, and is defined everywhere else (`NUMERICS.md` §12).
    #[inline]
    pub fn renormalize(&mut self) {
        self.0.renormalize();
    }
}

impl<S: Real> Mul for SO3<S> {
    type Output = Self;
    /// The Hamilton product: `a * b` is `R_a_x · R_x_b` (`0002`).
    #[inline]
    fn mul(self, o: Self) -> Self {
        Self(self.0 * o.0)
    }
}

impl<S: Real> Mul<Vec3<S>> for SO3<S> {
    type Output = Vec3<S>;
    /// `R v`, the active rotation of a vector (`API.md` R1, `0129`).
    #[inline]
    fn mul(self, v: Vec3<S>) -> Vec3<S> {
        self.act(v)
    }
}

impl<S: Real> Blend<S> for SO3<S> {
    #[inline]
    fn blend(m: S::Mask, t: Self, f: Self) -> Self {
        Self(Quat::blend(m, t.0, f.0))
    }
}

impl<S: Real> Blend<S> for SO3Tangent<S> {
    #[inline]
    fn blend(m: S::Mask, t: Self, f: Self) -> Self {
        Self {
            phi: Vector::blend(m, t.phi, f.phi),
        }
    }
}

impl<S: Real> Tangent for SO3Tangent<S> {
    type Scalar = S;
    const DOF: usize = 3;
    #[inline]
    fn zero() -> Self {
        Self {
            phi: Vector([S::zero(); 3]),
        }
    }
    #[inline]
    fn add(&self, o: &Self) -> Self {
        Self {
            phi: self.phi + o.phi,
        }
    }
    #[inline]
    fn sub(&self, o: &Self) -> Self {
        Self {
            phi: self.phi - o.phi,
        }
    }
    #[inline]
    fn neg(&self) -> Self {
        Self { phi: -self.phi }
    }
    #[inline]
    fn scale(&self, k: S) -> Self {
        Self {
            phi: self.phi.scale(k),
        }
    }
    #[inline]
    fn dot_acc(&self, o: &Self, acc: S) -> S {
        // `Vector::dot` would start its own sum, which is the same answer only for `acc = +0`.
        self.phi
            .0
            .iter()
            .zip(o.phi.0)
            .fold(acc, |a, (&x, y)| a + x * y)
    }
    #[inline]
    fn write_dense(&self, out: &mut [S]) {
        debug_assert!(out.len() == 3, "Tangent::write_dense: wrong length");
        match out.first_chunk_mut::<3>() {
            Some(o) => *o = self.phi.0,
            None => {
                for (o, v) in out.iter_mut().zip(self.phi.0) {
                    *o = v;
                }
            }
        }
    }
    #[inline]
    fn read_dense(src: &[S]) -> Self {
        debug_assert!(src.len() == 3, "Tangent::read_dense: wrong length");
        // A short `src` reads NaN, not `+0`: see `RnTangent::read_dense` for why (D11).
        let phi = match src.first_chunk::<3>() {
            Some(s) => Vector(*s),
            None => Vector(array::from_fn(|i| {
                src.get(i).copied().unwrap_or_else(|| S::zero() / S::zero())
            })),
        };
        Self { phi }
    }
}

impl<S: Real> Jac for Mat3<S> {
    type Scalar = S;
    type Tangent = SO3Tangent<S>;
    #[inline]
    fn identity() -> Self {
        Matrix::identity()
    }
    #[inline]
    fn mul(&self, o: &Self) -> Self {
        *self * *o
    }
    /// The algebraic inverse, by `Mat3::inverse_adj`: the adjugate over the determinant (`0005` —
    /// not a numerical inverse, and not a transpose, because `ad` and `J_r` are not orthogonal).
    ///
    /// `inverse_adj` divides by `det` itself and returns `(J⁻¹, det)`, so nothing is scaled here;
    /// scaling the first element again is a `1/det²` that `laws::jac_dense_order` catches at
    /// `1.5e14 u`.
    ///
    /// # Domain
    ///
    /// The computed `det` is nonzero and finite, checked by `debug_assert!`; `ad_φ = W` is
    /// singular for every `φ` and has no inverse. A release build divides and returns `±inf`, zero,
    /// or NaN (D11).
    ///
    /// The check reads "no lane has `det = 0` or `|det| = ∞`", so a NaN determinant returns a NaN
    /// matrix rather than panicking (`0003`, D11).
    #[inline]
    fn inverse(&self) -> Self {
        let (inv, det) = self.inverse_adj();
        debug_assert_invertible(det, "Jac::inverse: 3 x 3 det is zero or infinite");
        inv
    }
    #[inline]
    fn neg(&self) -> Self {
        -*self
    }
    #[inline]
    fn add(&self, o: &Self) -> Self {
        *self + *o
    }
    // `Matrix::scale` by path: `self.scale` on `&Self` resolves to this method.
    #[inline]
    fn scale(&self, k: S) -> Self {
        Matrix::scale(*self, k)
    }
    #[inline]
    fn apply(&self, t: &SO3Tangent<S>) -> SO3Tangent<S> {
        SO3Tangent { phi: *self * t.phi }
    }
    #[inline]
    fn apply_transpose(&self, t: &SO3Tangent<S>) -> SO3Tangent<S> {
        SO3Tangent {
            phi: self.transpose() * t.phi,
        }
    }
    #[inline]
    fn write_dense(&self, out: &mut StridedMut<'_, S>) {
        debug_assert!(
            out.rows() == 3 && out.cols() == 3,
            "Jac::write_dense: the view is not DOF x DOF"
        );
        for c in 0..3 {
            for (r, v) in self.col(c).0.iter().enumerate() {
                out.set(r, c, *v);
            }
        }
    }
    #[inline]
    fn sandwich<const D: usize>(&self, cov: &Matrix<S, D, D>) -> Matrix<S, D, D> {
        const { assert!(D == SO3Tangent::<S>::DOF) };
        // `M = J Σ` by columns, then `M Jᵀ` by rows: row `r` of `M Jᵀ` is `J` applied to row `r`
        // of `M`, so no transpose and no `D x D` scratch is formed (`SEn3Jac::sandwich`).
        let m = Matrix::from_cols(array::from_fn(|c| apply_rows::<S, D>(self, &cov.col(c))));
        Matrix::from_rows(array::from_fn(|r| apply_rows::<S, D>(self, &m.row(r))))
    }
}

/// `q₀* q₁` after `Log`'s flip, and the two masks `SO3::geodesic` dispatches on: `short`, `r`'s
/// second switch, and `fast`, `short` except at exactly `t = 1` (`0051`). Shared with the SE(3)
/// screw twin, whose rotation is [`geodesic_short`]'s or [`geodesic_long`]'s and so
/// `SO3::geodesic`'s to the bit (`0054`).
#[derive(Clone, Copy)]
pub(crate) struct GeodesicRel<S: Real> {
    pub(crate) flip: S,
    pub(crate) w: S,
    pub(crate) v: Vec3<S>,
    pub(crate) n2: S,
    pub(crate) short: S::Mask,
    pub(crate) fast: S::Mask,
}

/// [`GeodesicRel`] of `(q₀, q₁, t)`.
#[inline]
pub(crate) fn geodesic_rel<S: Real>(q0: Quat<S>, q1: Quat<S>, t: S) -> GeodesicRel<S> {
    // `Log`'s own flip, on the relative quaternion, so the arc is the short one: this is the
    // sign rule GE.14 assumes and `log` applies, read from the same quantity. The product is
    // computed once and both arms read it -- the provided body would form it again inside
    // `rminus`, so the shared prefix is the dispatch's cost and not an extra one.
    let d = q0.conjugate() * q1;
    let flip = S::one().copysign(d.w);
    let (w, x, y, z) = (flip * d.w, flip * d.x, flip * d.y, flip * d.z);
    // From `d`, not the flipped copy: the same bits, `flip` being `±1`, and one multiply fewer
    // before the division `r` waits on.
    let n2 = (d.x * d.x + d.y * d.y) + d.z * d.z;
    // The provided body below the switch, **except at exactly `t = 1`**, where only the blend
    // is exact: its right weight is `sin(1*a)/sin a`, one number over itself. `0050` shipped
    // that bit-exactness and `PHASE4.md` §0.0 records it, and giving it up at `geo:consecutive`
    // is backwards -- consecutive keyframes are exactly where a query *at* the later one
    // happens. Two `le` buy it.
    //
    // `t = 1` and not `t >= 1`: **extrapolation below the switch belongs to the provided
    // body**, whose error there is a few `u` whatever `t` is, where the blend's weights grow
    // like `t` and cancel. At `x1 = x0 Exp([1e-9, 0, 0])` the blend reads a relative `1.1e-14`
    // at `t = 1e3` and `2.6e-10` at `t = 1e6` -- about `1.2e6 u` -- against a provided body
    // that is exact to its own roundings, and the amplification has no bound as `theta -> 0`.
    // `LieGroup::geodesic` states that `t` outside `[0, 1]` extrapolates along the same curve,
    // so this is a reachable argument and not a hypothetical.
    //
    // The predicate reads `t`, which is safe here and would not be in an early return: both
    // arms are implementations of the same function, so a `Dual` takes the selected arm's
    // derivative and both are right. Returning the constant `x1` would zero it, which is what
    // `0050` warned of and this is not.
    let one = S::one();
    let at_one = one.le(t).and(t.le(one));
    let short = log_ratio_takes_short_arm(n2, w);
    GeodesicRel {
        flip,
        w,
        v: Vector([x, y, z]),
        n2,
        short,
        fast: short.and(at_one.not()),
    }
}

/// `SO3::geodesic` where `fast` holds: the provided body, `q₀ Exp(t r v)`, and its `r`.
///
/// Written out by two identities exact in `R`, so that only `r`'s and `Exp`'s series wait on each
/// other (`0059`): `θ² = ‖t r v‖² = r² (t² n²)`, and `q₀ (c, k t r v) = c q₀ + k t r (q₀ (0, v))`,
/// whose product does not wait for `r`. `θ` and the axis are `Exp`'s, so the arm is as scale-free
/// on a carried quaternion as before (`0058`).
///
/// At its own safe argument: `r`'s short arm needs `w > 0`, which `fast` asserts, and
/// `log_ratio_short` selects on `short` for a lane where it does not (`0003`).
#[inline]
pub(crate) fn geodesic_short<S: Real>(q0: Quat<S>, rel: &GeodesicRel<S>, t: S) -> (Quat<S>, S) {
    let r = log_ratio_short(rel.n2, rel.w, rel.short);
    let [x, y, z] = rel.v.0;
    let p = q0
        * Quat {
            w: S::zero(),
            x,
            y,
            z,
        };
    let (k, c) = exp_coeffs(r * r * (t * t * rel.n2));
    let tr = t * r;
    let rot = Quat {
        w: c * q0.w + k * (tr * p.w),
        x: c * q0.x + k * (tr * p.x),
        y: c * q0.y + k * (tr * p.y),
        z: c * q0.z + k * (tr * p.z),
    };
    (rot, r)
}

/// `SO3::geodesic` elsewhere: GE.14's blend (`0050`). With `COS` it also returns
/// `(sin tα, cos tα, ‖v‖)` from one `sin_cos`, which the screw twin reads; without, those are
/// zero and only `sin tα` is formed.
#[inline]
pub(crate) fn geodesic_long<S: Real, const COS: bool>(
    q0: Quat<S>,
    q1: Quat<S>,
    rel: &GeodesicRel<S>,
    t: S,
) -> (Quat<S>, S, S, S) {
    let (one, zero, flip) = (S::one(), S::zero(), rel.flip);
    let nv = rel.n2.sqrt();
    let alpha = nv.atan2(rel.w);
    let sin_alpha = alpha.sin();
    // `nv = 0` reaches this arm three ways: a `w <= 0` quaternion, which is not a rotation; two
    // bitwise equal rotations at `t = 1`; and `n2` **underflowing** while the two quaternions
    // still differ -- a vector component near `1e-170` squares to zero, and
    // `q1 = (1, 1e-170, 0, 0)` is a different quaternion from `q0`. So the arm cannot return
    // the constant `q0`: it would contradict `geodesic_at_one_is_the_right_endpoint_bit_for_bit`
    // on that third case, and under `Dual` it would zero the derivative in `x1`, the mirror of
    // the trap `geodesic_rel` rejects for `x0`.
    //
    // It returns the blend's own limit instead, `(1 - t) q0 + t q1`, which is what
    // `sin((1-t)a)/sin a` and `sin(ta)/sin a` tend to as `a -> 0`: exact at both endpoints for
    // any inputs, and the true geodesic to `O(a^2)`. The safe argument keeps the division
    // finite on the lane that is not selected (`0003`), and a `select` on each weight replaces
    // a branch.
    let point = nv.le(zero);
    let den = S::select(point, one, sin_alpha);
    let q1 = Quat {
        w: flip * q1.w,
        x: flip * q1.x,
        y: flip * q1.y,
        z: flip * q1.z,
    };
    // Three `sin`s at three arguments, not one and an angle-addition identity: the identity is
    // exact in `R` and a different rounding here, and `0050` measured this spelling.
    // `Real::sin` and not `sin_cos().0` where the cosine is discarded: the two are
    // bit-identical by `0052`'s test, so `COS` costs the rotation no bit.
    let (s1, cos_t) = if COS {
        (t * alpha).sin_cos()
    } else {
        ((t * alpha).sin(), zero)
    };
    let s0 = ((one - t) * alpha).sin();
    let (a, b) = (
        S::select(point, one - t, s0 / den),
        S::select(point, t, s1 / den),
    );
    let rot = Quat {
        w: a * q0.w + b * q1.w,
        x: a * q0.x + b * q1.x,
        y: a * q0.y + b * q1.y,
        z: a * q0.z + b * q1.z,
    };
    (rot, s1, cos_t, nv)
}

impl<S: Real> LieGroup for SO3<S> {
    type Jac = Mat3<S>;

    #[inline]
    fn identity() -> Self {
        const { tie_dof::<Self>() };
        Self(Quat::from_wxyz_unchecked(
            S::one(),
            S::zero(),
            S::zero(),
            S::zero(),
        ))
    }
    /// The conjugate: `R⁻¹ = Rᵀ` and `q⁻¹ = q*` for a unit `q`.
    #[inline]
    fn inverse(&self) -> Self {
        Self(self.0.conjugate())
    }
    /// `q = (cos(θ/2), k(θ) φ)` (`NUMERICS.md` §3.1), both coefficients from one grouped
    /// `branch` of `exp_coeffs`.
    #[inline]
    fn exp(tau: &SO3Tangent<S>) -> Self {
        let (k, cos_half) = exp_coeffs(norm_sq(tau.phi));
        exp_from(tau.phi, k, cos_half)
    }
    /// `NUMERICS.md` §3.2: the `copysign` flip, then `φ = r(n², w) u`.
    ///
    /// Exactly scale-invariant in `q`, as `atan2` and `u/n` are, so a `q` that is unit only within
    /// rounding returns the `Log` of its normalization. At `w = +0` nothing flips, so `Log` is a
    /// function of the **quaternion**, not of the rotation: `q` and `-q` return `±π n̂`.
    #[inline]
    fn log(&self) -> SO3Tangent<S> {
        let flip = S::one().copysign(self.0.w);
        let (x, y, z) = (self.0.x, self.0.y, self.0.z);
        // `r u` of the flipped `q`, the flip applied inside `r`'s arms (`0090`); the `n²` that
        // `log_ratio_scale` forms needs none.
        let (px, py, pz) = log_ratio_scale(flip * self.0.w, flip, (x, y, z));
        SO3Tangent {
            phi: Vector([px, py, pz]),
        }
    }

    /// Two arms of the one function GE.14 equates, dispatched on `log_ratio`'s own **second**
    /// generated switch (`0051`): the provided body below it, GE.14's blend above.
    ///
    /// Why two. `0050` measured the blend **1.56x slower** at `f64` on the bench's
    /// `near-identity-7.5e-8` row and 1.18x / 1.10x faster on `generic-1` / `near-pi`, because the
    /// provided body's `log_ratio` and `exp_coeffs` take their *series* arms near identity —
    /// polynomials, no transcendental — where the blend pays `atan2` and three `sin` whatever the
    /// angle. Those are `benches/groups.rs` rows at one `θ` each, not the 180-record `geo:*`
    /// conformance strata the accuracy figures below come from; the two vocabularies are kept apart
    /// here because they are different fixtures.
    ///
    /// Which switch, measured. The provided body stays the *faster* arm up to `r`'s series/exact
    /// boundary (`θ ≈ 0.58`) but stops being the more *accurate* one almost immediately above
    /// identity, so the two crossovers are decades apart and the accuracy one binds (`0006`).
    /// Dispatching on the series/exact switch reads `2.5019 u` at the `geo:generic` stratum and
    /// **loses** it; `r`'s second switch, `0047`'s short arm, is four decades of `s` lower and read
    /// the best cell of every stratum — 1.5721 / 1.7382 / 1.6417 `u` over `geo:consecutive` /
    /// `geo:generic` / `geo:near-pi` — while keeping the faster arm on every bench row. Every
    /// smaller threshold reads identically, so the choice has decades of slack;
    /// `measure_geodesic`'s scan is the table and its test is the guard. `0059` writes the arm
    /// below out, and `geo:consecutive` reads 0.9929 `u`.
    ///
    /// No switch of its own: `0004` forbids typing one, and this needs none.
    ///
    /// # Arms
    ///
    /// Below: `q₀ Exp(t Log(q₀* q₁))`, the provided body, written out so that `r`'s and `Exp`'s
    /// series do not wait on its products (`0059`); [`reference::geodesic`](crate::reference::geodesic)
    /// computes it as written.
    ///
    /// Above: GE.14's blend, `[sin((1−t)α) q₀ + sin(tα) q₁] / sin α` (`0050`).
    ///
    /// The same function: GE.14 proves this equal to `q₀ Exp(t Log(q₀* q₁))`, which is what
    /// [`reference::geodesic`](crate::reference::geodesic) and the provided body compute, so the
    /// `twin` leg of `laws::geodesic` now compares two genuinely different expressions.
    ///
    /// **The denominator is `sin α` recomputed from `α`, never `‖v‖`**, although the two are the
    /// same number for a unit quaternion. That one token is the whole of `0050`'s measurement: at
    /// `t = 0` the left weight is `sin α / den`, which is exactly one only when `den` *is* that
    /// same `sin α`, and at `t = 1` the mirror — so this form reproduces **both** endpoints bit
    /// for bit where the provided body reproduces only `t = 0`, and every maximum the `‖v‖`
    /// spelling scored sat on or beside an endpoint. Measured over `so3_geodesic`: 1.644 / 1.738 /
    /// 1.642 `u` at `geo:consecutive` / `geo:generic` / `geo:near-pi`, against the provided body's
    /// 1.572 / 2.721 / 2.429 and `tf_tree_math::slerp`'s 2.187 / 1.834 / 1.642 — oracle #1
    /// dominated on all three where it won two, for 1.046x at `geo:consecutive`.
    ///
    /// The `-0.0` exception is the provided body's and for the same reason: a weight of exactly
    /// zero times a `-0.0` component is added to it, and `-0.0 + 0.0` is `+0.0`.
    ///
    /// # Domain
    ///
    /// None. `‖v‖ = 0` is the two rotations being equal, where the arc is a point and the answer is
    /// `q₀` — both of its endpoints — taken through `S::branch` with `0003`'s safe argument in the
    /// division, so the exact arm never divides by that zero.
    #[inline]
    fn geodesic(x0: &Self, x1: &Self, t: S) -> Self {
        let rel = geodesic_rel(x0.0, x1.0, t);
        Self(S::branch(
            rel.fast,
            || geodesic_short(x0.0, &rel, t).0,
            || geodesic_long::<S, false>(x0.0, x1.0, &rel, t).0,
        ))
    }
    /// `Ad_R = R` (`NUMERICS.md` §3.5).
    #[inline]
    fn adjoint(&self) -> Mat3<S> {
        self.to_matrix()
    }
    /// `ad_φ = W = [φ]_×` (`NUMERICS.md` §3.5).
    #[inline]
    fn ad(tau: &SO3Tangent<S>) -> Mat3<S> {
        hat(tau.phi)
    }
    /// `J_r = I − aW + bW²` (`NUMERICS.md` §3.5), `(a, b)` from one grouped `branch`.
    ///
    /// `jl` is **not** overridden: `J_l(φ) = J_r(−φ)` is the trait's provided body, and it is
    /// `I + aW + bW²` to the bit — `a` and `b` are functions of `θ²`, and `(−W)² = W²` entry by
    /// entry in the same products and the same order. One code path, and §14's twin stays the
    /// provided one.
    #[inline]
    fn jr(tau: &SO3Tangent<S>) -> Mat3<S> {
        let w2 = HatSq::of(tau.phi);
        let (a, b, sinc, far) = jr_coeffs_sinc(norm_sq(tau.phi));
        // Where `b` is on its closed arm, `1 + bW²ᵢᵢ` is `sin θ/θ + bφᵢ²` with the `sin θ/θ` that arm
        // formed `b` from, two non-negative terms where the first cancels to `nᵢ²` near `π`; below
        // it the identity's `1` dominates and one rounding is the better reading (`0089`).
        w2.poly_far(S::one(), -a, b, sinc, far)
    }
    /// `J_r⁻¹ = I + W/2 + cW²` (`NUMERICS.md` §3.5).
    ///
    /// # Domain
    ///
    /// `θ < 2π` (`NUMERICS.md` §12): `J_r` is singular at `2π` and `c` has a pole there. Nothing
    /// is asserted — `θ` is not a stored field and the check would cost a norm on every call.
    #[inline]
    fn jr_inv(tau: &SO3Tangent<S>) -> Mat3<S> {
        let w2 = HatSq::of(tau.phi);
        w2.poly(S::one(), S::lit(0.5), jr_inv_coeff(norm_sq(tau.phi)))
    }
    /// `(J_r⁻¹(φ), J_l⁻¹(φ))` from one `jr_inv` and a transpose, bit-identical to separate
    /// `(jr_inv(φ), jl_inv(φ))` calls (`so3_tests::jl_is_jr_transposed_to_the_bit`, `0129`).
    #[inline]
    fn jr_jl_inv(tau: &SO3Tangent<S>) -> (Mat3<S>, Mat3<S>) {
        let jri = Self::jr_inv(tau);
        (jri, jri.transpose())
    }
    /// `(Ad_Exp(τ)⁻¹, J_r(τ))` (`NUMERICS.md` §2.3). `Ad` is a rotation here, so its inverse is
    /// the transpose, not `Jac::inverse`'s adjugate.
    #[inline]
    fn rplus_jacobians(&self, tau: &SO3Tangent<S>) -> (Mat3<S>, Mat3<S>) {
        (Self::exp(tau).to_matrix().transpose(), Self::jr(tau))
    }
    /// `(Ad_Exp(τ), J_l(τ))` (`NUMERICS.md` §2.3).
    #[inline]
    fn lplus_jacobians(&self, tau: &SO3Tangent<S>) -> (Mat3<S>, Mat3<S>) {
        (Self::exp(tau).to_matrix(), Self::jl(tau))
    }
    /// `(J_r⁻¹(τ), −J_l⁻¹(τ))` at `τ = self ⊖_R base` (`NUMERICS.md` §2.3), from **one**
    /// `jr_inv` and a transpose.
    ///
    /// `J_l(φ) = J_r(φ)ᵗ` and `J_l⁻¹(φ) = J_r⁻¹(φ)ᵗ` **bit for bit**, not just mathematically:
    /// `J_r = I − aW + bW²` with `Wᵗ = −W` gives `J_rᵗ = I + aW + bW²`, and in floating point
    /// `hat(−φ)` is exactly `hat(φ)ᵗ`, `a` and `b` are functions of `θ²` alone, and `W²` as
    /// `Matrix::mul` forms it is exactly symmetric (its `(i, j)` and `(j, i)` sums are the same
    /// products in the same index order). Pinned by `jl_is_jr_transposed_to_the_bit`.
    ///
    /// This row and `lminus_jacobians` are the crate's hottest Jacobian path — one per residual
    /// per solver iteration — and computing both inverses independently paid a second `norm_sq`,
    /// a second grouped coefficient `branch` (two `sqrt` and two `sin_cos` on the exact arm), a
    /// second `hat` and a second 27-multiply `3 x 3` product for a matrix a transpose already has.
    #[inline]
    fn rminus_jacobians(&self, base: &Self) -> (Mat3<S>, Mat3<S>) {
        let jri = Self::jr_inv(&self.rminus(base));
        (jri, -jri.transpose())
    }
    /// `(J_l⁻¹(τ), −J_r⁻¹(τ))` at `τ = self ⊖_L base` (`NUMERICS.md` §2.3), from one `jr_inv`
    /// and a transpose; see [`rminus_jacobians`](SO3::rminus_jacobians) for why that is exact.
    #[inline]
    fn lminus_jacobians(&self, base: &Self) -> (Mat3<S>, Mat3<S>) {
        let jri = Self::jr_inv(&self.lminus(base));
        (jri.transpose(), -jri)
    }
    /// Right `(Ad_Y⁻¹, I)`, left `(I, Ad_X)` (`NUMERICS.md` §2.3), selected by `Sd::IS_RIGHT` at
    /// compile time.
    #[inline]
    fn compose_jacobians<Sd: Side>(&self, rhs: &Self) -> (Mat3<S>, Mat3<S>) {
        match Sd::IS_RIGHT {
            true => (rhs.to_matrix().transpose(), Matrix::identity()),
            false => (Matrix::identity(), self.to_matrix()),
        }
    }
    /// Right `−Ad_X`, left `−Ad_X⁻¹` (`NUMERICS.md` §2.3).
    #[inline]
    fn inverse_jacobian<Sd: Side>(&self) -> Mat3<S> {
        match Sd::IS_RIGHT {
            true => -self.to_matrix(),
            false => -self.to_matrix().transpose(),
        }
    }
}
