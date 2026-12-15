//! A rotation from an exact axis and a hint (`NUMERICS.md` §23, `docs/maths/so3.md` SO.16–SO.17,
//! `0123`).

use helicoid_linalg::{Blend, Mask, Mat3, Real, Vec3, Vector};

use super::SO3;
use crate::s2::basis;

/// The largest `|v_i|`, by `lt` and `select`: the first of equals.
#[inline]
fn max_abs<S: Real>(v: Vec3<S>) -> S {
    let [a, b, c] = v.0.map(S::abs);
    let m = S::select(a.lt(b), b, a);
    S::select(m.lt(c), c, m)
}

/// `v / d`, three divisions: not a reciprocal and three products, which would round `1/d` first
/// and lose SO.16(a)'s exactness on parallel inputs.
#[inline]
fn over<S: Real>(v: Vec3<S>, d: S) -> Vec3<S> {
    Vector(v.0.map(|e| e / d))
}

/// What [`SO3::from_x_axis_z_hint`] computes once for both public functions: the frame's columns,
/// `sin ψ` and the mask.
#[derive(Clone, Copy)]
pub(crate) struct Frame<S: Real> {
    /// `[x̂ ŷ ẑ]`, before `SO3::from_matrix`.
    pub(crate) cols: [Vec3<S>; 3],
    pub(crate) sin: S,
    pub(crate) valid: S::Mask,
}

/// `0123` decisions 2 and 3 on `(x, z)`.
#[inline]
pub(crate) fn frame<S: Real>(x: Vec3<S>, z: Vec3<S>) -> Frame<S> {
    let (zero, one) = (S::zero(), S::one());
    // `v · 0` is `±0` for a finite `v` and NaN otherwise, and a sum of `±0`s is `±0`: one
    // comparison reads all six.
    let poison =
        x.0.iter()
            .chain(z.0.iter())
            .fold(zero, |a, &v| a + v * zero);
    let finite = poison.le(zero);
    let (mx, mz) = (max_abs(x), max_abs(z));
    let (xpos, zpos) = (zero.lt(mx), zero.lt(mz));
    let xs = over(x, S::select(xpos, mx, one));
    let zs = over(z, S::select(zpos, mz, one));
    // Exactly `0` on every exactly parallel stored pair (SO.16(a)).
    let c = zs.cross(xs);
    let mc = max_abs(c);
    let cpos = zero.lt(mc);
    let valid = finite.and(xpos).and(cpos);
    let (cols, sin) = S::branch(
        valid,
        move || {
            let nx = xs.norm();
            let xh = over(xs, nx);
            let cs = over(c, S::select(cpos, mc, one));
            let nc = cs.norm();
            let y0 = over(cs, S::select(cpos, nc, one));
            // `y0` is orthogonal to `xh` only to `u / sin ψ`; these two cross products take it to a
            // few `u` of their own length at every `ψ` (SO.16(c)).
            let w = xh.cross(y0);
            let zh = over(w, w.norm());
            let yh = zh.cross(xh);
            let sin = (mc * nc) / (zs.norm() * nx);
            ([xh, yh, zh], sin)
        },
        move || {
            let [x0, x1, x2] = xs.0;
            degenerate(x0, x1, x2, finite, xpos)
        },
    );
    Frame { cols, sin, valid }
}

/// The clear mask's frame (`0123` decision 3), on `x' = x / m(x)`: NaN where an input is not
/// finite; the identity where `x = 0`; else `x̂` and `S2Chart`'s oriented basis at it. `sin ψ` is
/// `0`, or NaN.
#[cold]
#[inline(never)]
fn degenerate<S: Real>(x0: S, x1: S, x2: S, finite: S::Mask, xpos: S::Mask) -> ([Vec3<S>; 3], S) {
    let (zero, one) = (S::zero(), S::one());
    let nan = S::zero() / S::zero();
    let xs = Vector([x0, x1, x2]);
    let xh = over(xs, S::select(xpos, xs.norm(), one));
    let (b1, b2) = basis(xh);
    let e = |i: usize| Vector(core::array::from_fn(|k| if k == i { one } else { zero }));
    let cols = <[Vec3<S>; 3]>::blend(xpos, [xh, b1, b2], [e(0), e(1), e(2)]);
    let cols = <[Vec3<S>; 3]>::blend(finite, cols, [Vector([nan; 3]); 3]);
    (cols, S::select(finite, zero, nan))
}

impl<S: Real> SO3<S> {
    /// `(R, sin ψ, valid)`: `R = [x̂ ŷ ẑ]`, `x̂` along `x` exactly, `ẑ` the hint `z` made orthogonal
    /// to it, `ŷ = ẑ × x̂` (`NUMERICS.md` §23, `0123`).
    ///
    /// `x` is the trusted direction: `R e_x` is `x / ‖x‖` to rounding. `z` is a hint: `R e_z` is the
    /// unit vector nearest it in the plane orthogonal to `x`, and only its component off `x`
    /// matters. `R` is the frame's orientation in the inputs' frame: `R v` takes coordinates in the
    /// frame to the inputs'. The frame is right-handed, `x̂ × ŷ = ẑ`, and orthonormal to a few `u`
    /// at every `ψ` the mask passes (SO.16(c)); neither input need be unit, and every finite scale
    /// is reached without overflow (each is divided by its largest entry first).
    ///
    /// `sin ψ`, `ψ` the angle between `x` and `z`, is the map's conditioning: `R`'s sensitivity to
    /// `z` is `1/(‖z‖ sin ψ)` (SO.17), so `R`'s forward error is `u / sin ψ`. A hint at
    /// `ψ = 1e-12` is valid and its `ẑ` is noise at the `1e-4` level. No tolerance is typed here
    /// (D5): the caller owns the bound, and compares `sin ψ` with it.
    ///
    /// `valid` is set iff all six inputs are finite, `x ≠ 0` and `ẑ` is defined to working
    /// precision: the computed cross product of the scaled inputs is not zero. By SO.16 it is clear
    /// on every `z` exactly parallel to `x` (or zero), and on a finite `x ≠ 0` it is clear only there,
    /// at `sin ψ ≤ (2 + √2) u` to first order, or where a product of the scaled entries fell below
    /// the normal range. Where it is clear:
    ///
    /// - a non-finite input gives a NaN rotation and sine, never a plausible rotation;
    /// - `x = 0` gives the identity and `sin ψ = 0`;
    /// - `x ≠ 0` keeps `x̂` and takes `(ŷ, ẑ)` from [`S2Chart`](crate::S2Chart)'s oriented basis at
    ///   `x̂`, `sin ψ = 0`.
    ///
    /// Every input is accepted and nothing is asserted (`NUMERICS.md` §12).
    ///
    /// ```
    /// use helicoid::SO3;
    /// use helicoid_linalg::{Mask, Vector};
    /// // A baseline along `e_y`, a forward hint tilted off `e_z`.
    /// let (r, sin, valid) = SO3::<f64>::from_x_axis_z_hint(
    ///     Vector([0.0, 0.2, 0.0]),
    ///     Vector([0.0, 0.5, 2.0]),
    /// );
    /// assert!(valid.all() && sin > 0.97);
    /// let m = r.to_matrix();
    /// assert!((m.get(1, 0) - 1.0).abs() < 1e-15 && (m.get(2, 2) - 1.0).abs() < 1e-15);
    /// let (_, _, parallel) =
    ///     SO3::<f64>::from_x_axis_z_hint(Vector([1.0, 2.0, 3.0]), Vector([3.0, 6.0, 9.0]));
    /// assert!(!parallel.any());
    /// ```
    #[inline]
    pub fn from_x_axis_z_hint(x: Vec3<S>, z: Vec3<S>) -> (Self, S, S::Mask) {
        let f = frame(x, z);
        (Self::from_matrix(&Mat3::from_cols(f.cols)), f.sin, f.valid)
    }
}
