//! A rotation from an exact axis and a hint (`NUMERICS.md` §23, `docs/maths/so3.md` SO.16–SO.17,
//! `0123`).

use helicoid_linalg::{Blend, Mask, Mat3, Real, Vec3, Vector};

use super::SO3;
use crate::coeffs::{halves, product_error, square_error, sum_error};
use crate::quat::Quat;
use crate::s2::basis;
use crate::side::Side;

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

/// What [`SO3::from_x_axis_z_hint`] and its Jacobians compute once for both: the frame's columns,
/// `sin ψ`, the mask, and the three scalars of SO.17 from the scaled quantities (`0123` decision 5).
#[derive(Clone, Copy)]
pub(crate) struct Frame<S: Real> {
    /// `[x̂ ŷ ẑ]`, before [`frame_quat`].
    pub(crate) cols: [Vec3<S>; 3],
    pub(crate) sin: S,
    pub(crate) valid: S::Mask,
    /// `1/‖x‖ = 1/(m(x) n_x)`.
    pub(crate) inv_x: S,
    /// `1/(‖z‖ sin ψ) = n_x/(m(z) m(c) n_c)`.
    pub(crate) inv_z_sin: S,
    /// `cot ψ = (z'·x')/(m(c) n_c)`.
    pub(crate) cot: S,
}

/// `0123` decisions 2 and 3 on `(x, z)`.
#[inline]
pub(crate) fn frame<S: Real>(x: Vec3<S>, z: Vec3<S>) -> Frame<S> {
    let (zero, one) = (S::zero(), S::one());
    // `v · 0` is `±0` for a finite `v` and NaN otherwise, and a sum of `±0`s is `±0`: one
    // comparison reads all six.
    let poison = |v: Vec3<S>| (v.0[0] * zero + v.0[1] * zero) + v.0[2] * zero;
    let finite = (poison(x) + poison(z)).le(zero);
    let (mx, mz) = (max_abs(x), max_abs(z));
    let (xpos, zpos) = (zero.lt(mx), zero.lt(mz));
    let xs = over(x, S::select(xpos, mx, one));
    let zs = over(z, S::select(zpos, mz, one));
    // Exactly `0` on every exactly parallel stored pair (SO.16(a)).
    let c = zs.cross(xs);
    let mc = max_abs(c);
    let cpos = zero.lt(mc);
    let valid = finite.and(xpos).and(cpos);
    let (cols, sin, inv_x, inv_z_sin, cot) = S::branch(
        valid,
        move || {
            let nx = xs.norm();
            let xh = over(xs, nx);
            let cs = over(c, S::select(cpos, mc, one));
            let nc = cs.norm();
            // `c'` is orthogonal to `xh` only to `u / sin ψ` of its length; these two cross
            // products take the frame to a few `u` of orthonormal at every `ψ` (SO.16(c)).
            let w = xh.cross(cs);
            let zh = over(w, w.norm());
            let yh = zh.cross(xh);
            // `μ = ‖c‖` and `d = z'·x'`, so `sin ψ = μ/hypot(μ, d)` (Lagrange's identity): the
            // smaller over the larger, `r ≤ 1`, and `1` or `r` over `√(1 + r²)`.
            let mcn = mc * nc;
            let d = zs.dot(xs);
            let a = d.abs();
            let le = a.le(mcn);
            let r = S::select(le, a, mcn) / S::select(le, mcn, a);
            let sin = S::select(le, one, r) / (one + r * r).sqrt();
            let inv_x = one / (mx * nx);
            let inv_z_sin = nx / (mz * mcn);
            let cot = d / mcn;
            ([xh, yh, zh], sin, inv_x, inv_z_sin, cot)
        },
        move || {
            let [x0, x1, x2] = xs.0;
            degenerate(x0, x1, x2, finite, xpos)
        },
    );
    Frame {
        cols,
        sin,
        valid,
        inv_x,
        inv_z_sin,
        cot,
    }
}

/// The clear mask's frame (`0123` decision 3), on `x' = x / m(x)`: NaN where an input is not
/// finite; the identity where `x = 0`; else `x̂` and `S2Chart`'s oriented basis at it. `sin ψ` and
/// the Jacobians' three scalars are `0`, or NaN, so the Jacobians are zero, or NaN.
#[cold]
#[inline(never)]
fn degenerate<S: Real>(
    x0: S,
    x1: S,
    x2: S,
    finite: S::Mask,
    xpos: S::Mask,
) -> ([Vec3<S>; 3], S, S, S, S) {
    let (zero, one) = (S::zero(), S::one());
    let nan = S::zero() / S::zero();
    let xs = Vector([x0, x1, x2]);
    let xh = over(xs, S::select(xpos, xs.norm(), one));
    let (b1, b2) = basis(xh);
    let e = |i: usize| Vector(core::array::from_fn(|k| if k == i { one } else { zero }));
    let cols = <[Vec3<S>; 3]>::blend(xpos, [xh, b1, b2], [e(0), e(1), e(2)]);
    let cols = <[Vec3<S>; 3]>::blend(finite, cols, [Vector([nan; 3]); 3]);
    let s = S::select(finite, zero, nan);
    (cols, s, s, s, s)
}

/// `a + b` and its rounding error (Knuth's two-sum).
#[inline]
fn two_sum<S: Real>(a: S, b: S) -> (S, S) {
    let s = a + b;
    (s, sum_error(a, b, s))
}

/// The unit quaternion of the frame `[x̂ ŷ ẑ]` (`NUMERICS.md` §23, `0123` decision 2, SO.16(d)):
/// Shepperd's column of `K + I` at `SO3::from_matrix`'s pivot, `4 q_j q`, exactly in two words
/// (sums and differences of the entries, Knuth's two-sum), divided by its own norm to `u²`
/// (Dekker's products, no fused multiply-add), each component rounded once. The pivot is positive.
/// `SO3::from_matrix`'s quotients round the column and its scale apart, and read `|‖q‖² − 1|` up
/// to `3 u` and `R e_x` up to `3.7 u` off `x` on this frame.
#[inline]
fn frame_quat<S: Real>([xh, yh, zh]: [Vec3<S>; 3]) -> Quat<S> {
    let one = S::one();
    let ([m00, m10, m20], [m01, m11, m21], [m02, m12, m22]) = (xh.0, yh.0, zh.0);
    // `SO3::from_matrix`'s candidates and choice, to the bit.
    let trace = (m00 + m11) + m22;
    let (c0, c1, c2, c3) = (
        one + trace,
        (one + m00 - m11) - m22,
        (one + m11 - m00) - m22,
        (one + m22 - m00) - m11,
    );
    let best01 = c1.lt(c0);
    let best23 = c3.lt(c2);
    let first = S::select(best23, c2, c3).lt(S::select(best01, c0, c1));
    // The pivot's candidate and signed diagonal, and the other three entries' summands in
    // `(w, x, y, z)` order.
    let ((cp, t0, t1, t2), (a1, b1, a2, b2, a3, b3)) = S::branch(
        first,
        move || {
            S::branch(
                best01,
                move || ((c0, m00, m11, m22), (m21, -m12, m02, -m20, m10, -m01)),
                move || ((c1, m00, -m11, -m22), (m21, -m12, m01, m10, m02, m20)),
            )
        },
        move || {
            S::branch(
                best23,
                move || ((c2, -m00, m11, -m22), (m02, -m20, m01, m10, m12, m21)),
                move || ((c3, -m00, -m11, m22), (m10, -m01, m02, m20, m12, m21)),
            )
        },
    );
    let (s0, e0) = two_sum(t0, t1);
    let (s1, e1) = two_sum(s0, t2);
    let (p, e2) = two_sum(one, s1);
    let col = [
        (p, (e0 + e1) + e2),
        two_sum(a1, b1),
        two_sum(a2, b2),
        two_sum(a3, b3),
    ];
    // `y = 1/(2√c_j)`, Shepperd's own scale, is `1/‖col‖` to a few `u`: `col y = v + t` to `u²`,
    // `v` rounded and `t` its error, exactly through Dekker's halves.
    let y = S::lit(0.5) / cp.sqrt();
    let ys = halves(y);
    let vt = col.map(|(h, l)| {
        let v = h * y;
        (v, product_error(halves(h), ys, v) + l * y)
    });
    // `e = 1 − ‖v + t‖²` to `u²`, a few `u`: `Σ v²` exactly through the halves of each `v`, and
    // one Newton step on `1/√`, `q = (v + t)(1 + e/2)`, leaves `‖q‖² − 1 = O(e²)`.
    let sq = vt.map(|(v, _)| v * v);
    let (n01, n012) = (sq[0] + sq[1], (sq[0] + sq[1]) + sq[2]);
    let n2 = n012 + sq[3];
    let sq_lo = vt.map(|(v, _)| square_error(halves(v), v * v));
    let n2_lo = ((sum_error(sq[0], sq[1], n01) + sum_error(n01, sq[2], n012))
        + sum_error(n012, sq[3], n2))
        + ((sq_lo[0] + sq_lo[1]) + (sq_lo[2] + sq_lo[3]))
        + S::lit(2.0)
            * ((vt[0].0 * vt[0].1 + vt[1].0 * vt[1].1) + (vt[2].0 * vt[2].1 + vt[3].0 * vt[3].1));
    let half_e = S::lit(0.5) * ((one - n2) - n2_lo);
    let q = |(v, t): (S, S)| v + (t + v * half_e);
    let (qp, q1, q2, q3) = (q(vt[0]), q(vt[1]), q(vt[2]), q(vt[3]));
    let (w, x, y, z) = S::branch(
        first,
        move || S::branch(best01, move || (qp, q1, q2, q3), move || (q1, qp, q2, q3)),
        move || S::branch(best23, move || (q1, q2, qp, q3), move || (q1, q2, q3, qp)),
    );
    Quat { w, x, y, z }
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
    /// is reached without overflow (each is divided by its largest entry first). Its quaternion is
    /// Shepperd's column of the frame carried in two words and normalized in them, each component
    /// rounded once (SO.16(d)): `|‖q‖² − 1|` is about `1.5 u`, and `R e_x` is within about `3 u`
    /// of `x` (measured), not `SO3::from_matrix`'s bits.
    ///
    /// `sin ψ`, `ψ` the angle between `x` and `z`, is the map's conditioning: `R`'s sensitivity to
    /// `z` is `1/(‖z‖ sin ψ)` (SO.17), so `R`'s forward error is `u / sin ψ`. A hint at
    /// `ψ = 1e-12` is valid and its `ẑ` is noise at the `1e-4` level. No tolerance is typed here
    /// (D5): the caller owns the bound, and compares `sin ψ` with it. It is
    /// `‖c‖ / hypot(‖c‖, d)` with `c = z' × x'` and `d = z'·x'` of the scaled inputs (Lagrange's
    /// identity): within about `2 u` at every `ψ` and `u` below `ψ = 0.1` (measured), exactly `1`
    /// where the computed `|cot ψ|` is below `√u`, and never above `1`.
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
        (Self(frame_quat(f.cols)), f.sin, f.valid)
    }

    /// `(R, ∂δ/∂x, ∂δ/∂z, sin ψ, valid)`, `δ` the perturbation of `R` on side `Sd`
    /// (`NUMERICS.md` §23, SO.17, `0123`). `R`, `sin ψ` and `valid` are
    /// [`from_x_axis_z_hint`](Self::from_x_axis_z_hint)'s to the bit: one kernel serves both.
    ///
    /// Right, `R ← R Exp(δ)` with `δ` in the frame's own axes:
    ///
    /// ```text
    /// ∂δ/∂x = [cot ψ ŷᵀ; −ẑᵀ; ŷᵀ] / ‖x‖        ∂δ/∂z = −[ŷᵀ; 0; 0] / (‖z‖ sin ψ)
    /// ```
    ///
    /// Left, `R ← Exp(δ) R`: `R` times these (`Ad_R = R`), formed as the outer products
    /// `(cot ψ x̂ŷᵀ − ŷẑᵀ + ẑŷᵀ)/‖x‖` and `−x̂ŷᵀ/(‖z‖ sin ψ)`. `x̂`, `ŷ`, `ẑ` are the frame `R` is made
    /// from, and `1/‖x‖`, `1/(‖z‖ sin ψ)` and `cot ψ` come from the scaled quantities, so every
    /// finite scale is reached as the value's is.
    ///
    /// `∂δ/∂z` has rank one (the hint only turns the frame about `x̂`) and norm `1/(‖z‖ sin ψ)`;
    /// `∂δ/∂x` annihilates `x`, and its norm is `1/(‖x‖ sin ψ)`. Both are unbounded as `sin ψ → 0`,
    /// which is why the sine is returned.
    ///
    /// Where the mask is clear the Jacobians are zero for a finite input and NaN for a non-finite
    /// one; nothing is asserted (`NUMERICS.md` §12).
    #[inline]
    pub fn from_x_axis_z_hint_jacobians<Sd: Side>(
        x: Vec3<S>,
        z: Vec3<S>,
    ) -> (Self, Mat3<S>, Mat3<S>, S, S::Mask) {
        let f = frame(x, z);
        let [xh, yh, zh] = f.cols;
        let (ix, iz) = (f.inv_x, f.inv_z_sin);
        // `+0` for a finite input, whose `sin ψ` is finite and not negative, and NaN for a
        // non-finite one, whose `sin ψ` is NaN.
        let zero = Vector([f.sin * S::zero(); 3]);
        let (jx, jz) = match Sd::IS_RIGHT {
            true => (
                Mat3::from_rows([yh.scale(f.cot * ix), zh.scale(-ix), yh.scale(ix)]),
                Mat3::from_rows([yh.scale(-iz), zero, zero]),
            ),
            false => {
                let (a, b, c) = (xh.scale(f.cot * ix), yh.scale(ix), zh.scale(ix));
                let d = xh.scale(-iz);
                (
                    Mat3::from_rows(core::array::from_fn(|i| {
                        Vector(core::array::from_fn(|j| {
                            (a.0[i] * yh.0[j] - b.0[i] * zh.0[j]) + c.0[i] * yh.0[j]
                        }))
                    })),
                    Mat3::from_rows(core::array::from_fn(|i| {
                        Vector(core::array::from_fn(|j| d.0[i] * yh.0[j]))
                    })),
                )
            }
        };
        (Self(frame_quat(f.cols)), jx, jz, f.sin, f.valid)
    }
}
