//! The quaternion `Quat` (`docs/PHASE3.md` §4): Hamilton, `w` first, active (`0002`).

use core::ops::Mul;
use helicoid_linalg::{Blend, Mask, Mat3, Precision, Real, Vector};

/// A quaternion `w + x i + y j + z k`, Hamilton (`i² = j² = k² = ijk = -1`), stored `w` first.
///
/// Active: a unit `q` rotates `v` to `q v q*` ([`to_matrix`](Quat::to_matrix), `NUMERICS.md` §1).
/// `Quat` is a value with no invariant: the unit-norm contract belongs to the group type built on
/// it, and each constructor states what it does about it. Composition is the Hamilton product,
/// spelled `p * q` (`docs/API.md` R1), and never normalizes (`NUMERICS.md` §3.6); there is no
/// `Add` or `Sub`, and no `PartialEq` — neither of these compiles:
///
/// ```compile_fail,E0369
/// use helicoid::Quat;
/// let q = Quat { w: 1.0_f64, x: 0.0, y: 0.0, z: 0.0 };
/// let _ = q + q;
/// ```
///
/// ```compile_fail,E0369
/// use helicoid::Quat;
/// let q = Quat { w: 1.0_f64, x: 0.0, y: 0.0, z: 0.0 };
/// let _ = q == q;
/// ```
///
/// Positive control: composition is `Mul`.
///
/// ```
/// use helicoid::Quat;
/// let q = Quat { w: 0.0_f64, x: 1.0, y: 0.0, z: 0.0 };
/// assert_eq!((q * q).w, -1.0);
/// ```
///
/// Other component orders enter and leave only through named converters (R3): [`from_xyzw`],
/// [`to_xyzw`] and [`from_jpl`].
///
/// [`from_xyzw`]: Quat::from_xyzw
/// [`to_xyzw`]: Quat::to_xyzw
/// [`from_jpl`]: Quat::from_jpl
#[repr(C)]
#[derive(Clone, Copy, Debug)]
pub struct Quat<S> {
    /// The scalar part.
    pub w: S,
    /// The coefficient of `i`.
    pub x: S,
    /// The coefficient of `j`.
    pub y: S,
    /// The coefficient of `k`.
    pub z: S,
}

/// `2^-40` (`f64`) or `2^-16` (`f32`): the bound of `NUMERICS.md` §3.6 on `| ‖q‖² - 1 |`.
///
/// Both are exactly representable, so `lit` is exact; the division is exact too.
pub(crate) fn unit_tolerance<S: Real>() -> S {
    match S::PRECISION {
        Precision::F64 => S::lit(1.0 / 1_099_511_627_776.0),
        Precision::F32 => S::lit(1.0 / 65_536.0),
    }
}

impl<S: Real> Quat<S> {
    /// The quaternion `(w, x, y, z)`, taken as it is.
    ///
    /// # Domain
    ///
    /// `| ‖q‖² - 1 | <= 2^-40` (`f64`, `Dual<f64, N>`) or `2^-16` (`f32`) (`NUMERICS.md` §3.6,
    /// §12), checked by `debug_assert!` (a NaN fails it); the bound is chosen by
    /// [`Real::PRECISION`]. Release builds check nothing and return the four values, so a
    /// quaternion outside the domain is garbage in, garbage out. One [`renormalize`] step repairs
    /// a quaternion inside it to rounding level (`docs/maths/so3.md` SO.15).
    ///
    /// The bound is a claim the caller makes, that `q` is unit. A caller whose chains drift by
    /// design is not making that claim. It uses a struct literal moved into
    /// [`SO3::from_quat_unchecked`](crate::SO3::from_quat_unchecked), whose domain is the wider
    /// drift band (`0058`).
    ///
    /// [`renormalize`]: Quat::renormalize
    #[inline]
    pub fn from_wxyz_unchecked(w: S, x: S, y: S, z: S) -> Self {
        let q = Self { w, x, y, z };
        debug_assert!(
            (q.norm_sq() - S::one())
                .abs()
                .le(unit_tolerance::<S>())
                .all(),
            "Quat::from_wxyz_unchecked: | |q|^2 - 1 | exceeds 2^-40 (f64) or 2^-16 (f32)"
        );
        q
    }

    /// The quaternion `(w, x, y, z)` divided by `‖q‖`: a normalization, for external data whose
    /// norm the caller cannot vouch for (`NUMERICS.md` §3.6, `0027`).
    ///
    /// One `sqrt` and one division per component, so the result is unit for every `q` in the
    /// domain — which is what this constructor is for, and why it is not
    /// [`renormalize`](Quat::renormalize): that step costs no `sqrt` but is a normalization only
    /// within `| ‖q‖² - 1 | <= 2^-17.44` (`f64`) or `2^-7.77` (`f32`), and grows `q` beyond
    /// `‖q‖² = 7/3` (`docs/maths/so3.md` SO.14). Use that one to repair the drift of a quaternion
    /// already near unit norm, and this one for anything else.
    ///
    /// # Domain
    ///
    /// `‖q‖²` normal: nonzero, and the components within about `10^±154` (`f64`) or `10^±19`
    /// (`f32`). The `debug_assert!` is on the result, which is unit to the tolerance
    /// [`from_wxyz_unchecked`](Quat::from_wxyz_unchecked) accepts for every input in the domain
    /// (measured `6 u` for `f64` and `5.50 u` for `f32` against a bound of `2^13 u` and `2^8 u`).
    /// Release builds check nothing (D11): at `q = 0` every component is `0/0`, a NaN that reaches
    /// whatever the caller computes, and above the overflow the result is zero.
    #[inline]
    pub fn from_wxyz_normalized(w: S, x: S, y: S, z: S) -> Self {
        let n = Self { w, x, y, z }.norm_sq().sqrt();
        let q = Self {
            w: w / n,
            x: x / n,
            y: y / n,
            z: z / n,
        };
        debug_assert!(
            (q.norm_sq() - S::one())
                .abs()
                .le(unit_tolerance::<S>())
                .all(),
            "Quat::from_wxyz_normalized: ‖q‖² is zero, not finite, or NaN"
        );
        q
    }

    /// The quaternion of a `[x, y, z, w]` array (Eigen, nalgebra's `coords`, ROS): a permutation,
    /// nothing else. The norm is not checked, as for a struct literal.
    #[inline]
    pub fn from_xyzw(a: [S; 4]) -> Self {
        Self {
            w: a[3],
            x: a[0],
            y: a[1],
            z: a[2],
        }
    }

    /// The components as `[x, y, z, w]`, the inverse of [`from_xyzw`](Quat::from_xyzw).
    #[inline]
    pub fn to_xyzw(&self) -> [S; 4] {
        [self.x, self.y, self.z, self.w]
    }

    /// The Hamilton quaternion `(w, -x, -y, -z)` of a JPL quaternion given as `[x, y, z, w]`.
    ///
    /// JPL quaternions (Trawny and Roumeliotis 2005) multiply in the opposite order and their
    /// rotation matrix, for a unit `q`, is `C(q) = (2w² - 1) I - 2w [u]× + 2 u uᵀ`, the transpose
    /// of the Hamilton `R` of the same four numbers. The conjugate has exactly that matrix:
    /// [`to_matrix`] of the result is `C(q)` for a unit `q` (Sommer et al. 2018) and `Rᵀ` for
    /// every `q`. Which frame the matrix maps from and to stays the caller's: this is a change of
    /// representation, and no transposition is applied on top.
    ///
    /// [`to_matrix`]: Quat::to_matrix
    #[inline]
    pub fn from_jpl(a: [S; 4]) -> Self {
        Self {
            w: a[3],
            x: -a[0],
            y: -a[1],
            z: -a[2],
        }
    }

    /// The conjugate `(w, -x, -y, -z)`; the inverse of a unit quaternion.
    #[inline]
    pub fn conjugate(&self) -> Self {
        Self {
            w: self.w,
            x: -self.x,
            y: -self.y,
            z: -self.z,
        }
    }

    /// `‖q‖² = w² + x² + y² + z²`, summed in that order. No `sqrt`.
    #[inline]
    pub fn norm_sq(&self) -> S {
        self.w * self.w + self.x * self.x + self.y * self.y + self.z * self.z
    }

    /// The matrix `R(q) = (1 - 2‖u‖²) I + 2 u uᵀ + 2w [u]×` of `NUMERICS.md` §1, `u = (x, y, z)`: its
    /// diagonal is Eigen's `1 - 2(u_j² + u_k²)` (`0092`, draft).
    ///
    /// For a unit `q` it is the rotation `v ↦ q v q*`, orthogonal with determinant `+1`. For any
    /// other `q` it is `‖q‖² R(q / ‖q‖) − (‖q‖² − 1) I`: with `‖q‖² = 1 + η`, `(1 + η)R − ηI`,
    /// which applied to `v` is [`SO3::act`](crate::SO3::act)'s `Rv + η(Rv − v)`. On a rounded unit
    /// `q` it errs from `R(q/‖q‖)` by `η(R − I)`, nothing at the identity, where the homogeneous
    /// `(w² - ‖u‖²) I + …` errs by `ηR` at every angle.
    ///
    /// # Domain
    ///
    /// None is asserted. The rotation reading needs `q` unit to the tolerance of
    /// [`from_wxyz_unchecked`](Quat::from_wxyz_unchecked): the matrix errs by `η(Rv − v)` when
    /// applied to `v`, at most `2|η| ‖v‖`, nothing on the axis.
    #[inline]
    pub fn to_matrix(&self) -> Mat3<S> {
        let (w, x, y, z) = (self.w, self.x, self.y, self.z);
        let two = S::lit(2.0);
        let (tw, tx, ty, tz) = (two * w, two * x, two * y, two * z);
        // The unit-norm diagonal `1 − 2(u_j² + u_k²)` (`0092`, draft).
        let one = S::one();
        // Nine distinct products, bound once each: the six off-diagonal ones appear in two entries
        // apiece, so spelling them twice doubles the sign sites to keep in step and, for `Dual`,
        // the `1 + 2N` multiplies each one costs. Each sum below is grouped as written (D16).
        let (xx, yy, zz) = (tx * x, ty * y, tz * z);
        let (xy, xz, yz) = (tx * y, tx * z, ty * z);
        let (wx, wy, wz) = (tw * x, tw * y, tw * z);
        // Column-major: `col(c)[r]`; `[u]×` is `[[0, -z, y], [z, 0, -x], [-y, x, 0]]`.
        Mat3::from_cols([
            Vector([one - (yy + zz), xy + wz, xz - wy]),
            Vector([xy - wz, one - (xx + zz), yz + wx]),
            Vector([xz + wy, yz - wx, one - (xx + yy)]),
        ])
    }

    /// One second-order step back onto the unit sphere, `q ← q - q h` with `η = ‖q‖² - 1` and
    /// `h = η (1/2 - 3η/8)` (`NUMERICS.md` §3.6, `0127`), in place. It is the only `&mut self`
    /// numeric method (`docs/API.md` R2).
    ///
    /// The multiplier `1 - h` is the second-order Taylor polynomial of `(1 + η)^(-1/2)`, so the
    /// step gives `‖q'‖² - 1 = 5η³/8 - 15η⁴/64 + 9η⁵/64` exactly (`docs/maths/so3.md` SO.14). The
    /// truncation term `5η³/8` is at most `u` for `|η| <= 2^-17.44` (`f64`) or `2^-7.77` (`f32`).
    /// `η` is formed without rounding error worth a bit (each component split on a fixed grid, so
    /// the squares of the leading parts sum exactly), and `q h` is subtracted rather than `q`
    /// multiplied by a rounded `1 - h`: inside that band the result is the correctly rounded
    /// `q / ‖q‖` but for near-ties (SO.15). Beyond it the step is only a better guess. The
    /// multiplier is positive for every `η` (at least `5/6`), so `q` keeps its direction; repeated
    /// steps converge, cubically, from every `‖q‖²` in `(0, 7/3)`, and grow `q` beyond. For a
    /// quaternion that is not already near unit norm, use
    /// [`from_wxyz_normalized`](Quat::from_wxyz_normalized), which divides by `‖q‖`.
    ///
    /// # Domain
    ///
    /// None is asserted (`NUMERICS.md` §3.6 and §12 state none), so the step is defined for every
    /// input, as `docs/maths/so3.md` SO.14 reads it; only its accuracy has a domain, above. A NaN
    /// or infinite component gives NaN in every component, and the zero quaternion gives zero.
    #[inline]
    pub fn renormalize(&mut self) {
        // `h_i = c_i` rounded to a multiple of `2^-25` (`f64`) or `2^-11` (`f32`), `l_i = c_i - h_i`,
        // both exact for `|c_i| < 2^26` (`2^11`). The `h_i²` are integers times the grid's square,
        // so their sum less one is exact while it stays below `8` (`4`); `c² - h² = (c + h) l` is
        // the remainder, at most `2^-24` (`2^-10`) in all, so its rounding is about `2^-22 u`
        // (`2^-8 u`) of `η` (SO.15).
        let sigma = match S::PRECISION {
            Precision::F64 => S::lit(201_326_592.0),
            Precision::F32 => S::lit(6_144.0),
        };
        let split = |c: S| {
            let h = (c + sigma) - sigma;
            (h, c - h)
        };
        let Self { w, x, y, z } = *self;
        let (hw, lw) = split(w);
        let (hx, lx) = split(x);
        let (hy, ly) = split(y);
        let (hz, lz) = split(z);
        let lead = (hw * hw + hx * hx) + ((hy * hy + hz * hz) - S::one());
        let rest = ((w + hw) * lw + (x + hx) * lx) + ((y + hy) * ly + (z + hz) * lz);
        let eta = lead + rest;
        let h = eta * (S::lit(0.5) - S::lit(0.375) * eta);
        *self = Self {
            w: w - w * h,
            x: x - x * h,
            y: y - y * h,
            z: z - z * h,
        };
    }

    // The signed sums live here so that clippy's `suspicious_arithmetic_impl` does not read the
    // `-` in `Mul::mul` as a typo (as in `Rn`). Each component is a left-to-right sum of four
    // products (`NUMERICS.md` §1: `(w,u)(w',u') = (ww' - u·u', wu' + w'u + u×u')`).
    #[inline]
    fn hamilton(self, o: Self) -> Self {
        Self {
            w: self.w * o.w - self.x * o.x - self.y * o.y - self.z * o.z,
            x: self.w * o.x + self.x * o.w + self.y * o.z - self.z * o.y,
            y: self.w * o.y - self.x * o.z + self.y * o.w + self.z * o.x,
            z: self.w * o.z + self.x * o.y - self.y * o.x + self.z * o.w,
        }
    }
}

/// The Hamilton product: `a * b` is `T_a_x · T_x_b` on unit quaternions (`0002`).
///
/// It does not normalize; the norm drifts by at most `~16u` per product
/// (`docs/maths/so3.md` SO.15).
impl<S: Real> Mul for Quat<S> {
    type Output = Self;
    #[inline]
    fn mul(self, o: Self) -> Self {
        self.hamilton(o)
    }
}

impl<S: Real> Blend<S> for Quat<S> {
    #[inline]
    fn blend(m: S::Mask, t: Self, f: Self) -> Self {
        Self {
            w: S::select(m, t.w, f.w),
            x: S::select(m, t.x, f.x),
            y: S::select(m, t.y, f.y),
            z: S::select(m, t.z, f.z),
        }
    }
}
