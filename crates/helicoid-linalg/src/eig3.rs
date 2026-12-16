//! Eigendecomposition of a symmetric 3x3 matrix (`docs/PHASE2.md` §6, `docs/NUMERICS.md` §17,
//! decisions `0081`, `0084`).
//!
//! Cyclic Jacobi with a deterministic exit, generic over `S: Real`: every decision is a mask, every
//! square root and division has a safe argument, and the only operations are `+ - * /`, `sqrt`,
//! `abs` and `copysign`.

use crate::jacobi::angle;
use crate::matrix::Mat3;
use crate::real::{pow2, Blend, Mask, Precision, Real};
use crate::scale::{into_window, unit, window};
use crate::vector::{Vec3, Vector};

/// At most twelve rotations, four sweeps: they leave every off-diagonal entry below `3e-4 u |A|` at
/// `f64` and `3e-13 u |A|` at `f32`, and three sweeps up to `3e-5 |A|` (`0081`).
const ROTATIONS: usize = 12;

/// The state before a rotation, in the frame of its roles `(p, q, r)`: the diagonal `[a_pp, a_qq,
/// a_rr]`, `d = a_qq - a_pp`, the pair's entry `a_pq`, `w2 = (2 a_pq)^2` and `y = a_rq`, `a_rp`
/// being zero (the previous rotation annihilated it); then the columns `[v_p, v_q, v_r]`.
type Roles<S> = ([S; 7], [Vec3<S>; 3]);

/// Three `(eigenvalue, column)` pairs.
type Pairs<S> = [(S, Vec3<S>); 3];

/// One rotation, `x = a_rp` (`FIRST` only; zero after it): the state of the next rotation, whose
/// roles are `(q, r, p)`. The next pair's entry `c z`, `z = t x + y`, reaches the next rotation as
/// `w2 = 4 z^2 c^2`, `c^2` a square root earlier than `c` (`0084`); `d` is recomputed from
/// the stored diagonal. Without `FRAME` the columns are not rotated.
#[inline(always)]
fn turn<S: Real, const FIRST: bool, const FRAME: bool>(
    ([dp, dq, dr, d, apq, w2, y], [vp, vq, vr]): Roles<S>,
    x: S,
) -> Roles<S> {
    let four = S::lit(4.0);
    let (ta, c, s, c2, t) = angle(d, apq, w2);
    let (z, rp) = if FIRST {
        (t * x + y, c * x - s * y)
    } else {
        (y, -(s * y))
    };
    (
        [
            dq + ta,
            dr,
            dp - ta,
            dr - (dq + ta),
            c * z,
            four * (z * z) * c2,
            rp,
        ],
        if FRAME {
            [vp.scale(s) + vq.scale(c), vr, vp.scale(c) - vq.scale(s)]
        } else {
            [vp, vq, vr]
        },
    )
}

/// The last step, from a state whose entries are at most `u |A|`: the rotations of `(p, q)` and
/// `(q, r)`, both computed from that state, in index order (`0084`). Their values move by at
/// most the entries; their `Dual` lanes annihilate the entries' lanes to first order, which no
/// value test can see.
///
/// The index order is that of an exit after the first rotation, whose roles are `(1, 2, 0)`: a
/// multiple of the identity and a diagonal matrix keep their axes in order. A later exit leaves the
/// three in another cyclic order, which the sort makes ascending; it decides only between equal
/// eigenvalues. Without `FRAME` the columns are not rotated.
#[inline(always)]
fn polish<S: Real, const FRAME: bool>(
    ([dp, dq, dr, d, apq, w2, y], [vp, vq, vr]): Roles<S>,
) -> Pairs<S> {
    let wb = S::lit(2.0) * y;
    let (ta, ca, sa, _, _) = angle(d, apq, w2);
    let (tb, cb, sb, _, _) = angle(dr - dq, y, wb * wb);
    let (vp, vq, vr) = if FRAME {
        let (vp, vq) = (vp.scale(ca) - vq.scale(sa), vp.scale(sa) + vq.scale(ca));
        let (vq, vr) = (vq.scale(cb) - vr.scale(sb), vq.scale(sb) + vr.scale(cb));
        (vp, vq, vr)
    } else {
        (vp, vq, vr)
    };
    [(dr + tb, vr), (dp - ta, vp), ((dq + ta) - tb, vq)]
}

/// The rotations of [`eig3`], the frame only with `FRAME`: the polished `(value, column)` pairs in
/// the exit's cyclic order and `into_window`'s `back`.
#[inline(always)]
fn jacobi<S: Real, const FRAME: bool>(a: &Mat3<S>) -> (Pairs<S>, S) {
    let (zero, one) = (S::zero(), S::one());
    let e = [
        a.get(0, 0),
        a.get(1, 1),
        a.get(2, 2),
        a.get(1, 0),
        a.get(2, 0),
        a.get(2, 1),
    ];
    // A non-finite entry iterates on the zero matrix and reports through the eigenvalues.
    let ([d0, d1, d2, o01, o02, o12], _, m, back) = into_window(e, window::<S>());

    let two = S::lit(2.0);
    let ident = [
        Vector([one, zero, zero]),
        Vector([zero, one, zero]),
        Vector([zero, zero, one]),
    ];
    // The first rotation, of `(0, 1)`, is general: `a_rp = a_02` is not yet zero.
    let w = two * o01;
    let mut st = turn::<S, true, FRAME>(([d0, d1, d2, d1 - d0, o01, w * w, o12], ident), o02);
    // The exit (`0084`): both entries left at most `u |A|`, `|A|` the largest entry.
    let th = S::lit(match S::PRECISION {
        Precision::F64 => const { pow2(-53) },
        Precision::F32 => const { pow2(-24) },
    }) * m;
    let mut k = 1;
    while k < ROTATIONS {
        let calm = st.0[4].abs().le(th).and(st.0[6].abs().le(th));
        st = S::branch(calm, || st, || turn::<S, false, FRAME>(st, zero));
        // A scalar leaves at its exit; lanes run on, each one held by the branch above.
        k = calm.decide(|| ROTATIONS, || k + 1, |_, _, next| next);
    }
    (polish::<S, FRAME>(st), back)
}

/// The compare-exchange network that sorts [`eig3`]'s values ascending, and its three exchanges'
/// masks in the order taken, `(0, 1)`, `(1, 2)`, `(0, 1)`: the one sort of `eig3` and
/// `eig3_values`, so their values cannot part.
#[inline(always)]
fn ascending<S: Real>([d0, d1, d2]: [S; 3]) -> ([S; 3], [S::Mask; 3]) {
    let exchange = |x: S, y: S| {
        let swap = y.lt(x);
        (swap, S::select(swap, y, x), S::select(swap, x, y))
    };
    let (s0, p0, p1) = exchange(d0, d1);
    let (s1, p1, p2) = exchange(p1, d2);
    let (s2, p0, p1) = exchange(p0, p1);
    ([p0, p1, p2], [s0, s1, s2])
}

/// The eigenvalues, ascending, and an orthonormal basis of eigenvectors of the symmetric matrix `a`.
///
/// Returns `(values, vectors)`: `values.0[0] <= values.0[1] <= values.0[2]`, column `k` of `vectors`
/// an eigenvector of `values.0[k]`, `vectors` orthonormal with `det = +1`. The sign of a column is
/// what the rotations produce; only the parity of the three is fixed.
///
/// Cyclic Jacobi with a deterministic exit (`docs/NUMERICS.md` §17, `0081`, `0084`):
/// rotations of `(0, 1)`, `(1, 2)`, `(2, 0)`, ... each annihilating its entry, until both entries
/// left are at most `u |A|` or twelve have run; then one step that rotates the two remaining pairs,
/// which moves the values by at most those entries and gives a `Dual` its first-order lanes. The
/// eigenvalues are the diagonal that is left and the vectors the product of the rotations, sorted
/// ascending by a compare-exchange network whose exchanges flip the first column's sign to keep
/// `det = +1`, each column normalised once at the end by a Newton step. The exit compares values
/// that every target computes to the bit (D16). The matrix is first scaled by an exact power of two
/// into a window (`[2^-128, 2^128)` at `f64`, `[2^-32, 2^32)` at `f32`), and the eigenvalues scaled
/// back.
///
/// # Accuracy
///
/// Backward stable: the eigenvalues are within a few `u |A|` of the exact ones and column `k` within
/// a few `u |A| / gap_k` radians, `gap_k` its distance to the nearest other eigenvalue, at every
/// gap, ties and a multiple of the identity included. The corpus id `eig3` reads at most 3.06 `u`
/// (`f64`) and 2.67 `u` (`f32`) over every stratum (`0084`); the bounds `eig3_tests`
/// asserts are its header's.
///
/// # Domain
///
/// Every input is legal and nothing is asserted (`docs/API.md` R6, `0081`): only the lower triangle
/// is read, and the caller owns symmetry. For every finite input the eigenvalues are finite unless
/// one exceeds the largest finite number, and the frame is orthonormal to a few `u`. A matrix whose
/// largest entry is subnormal keeps only the digits it has. A non-finite entry gives `NaN`
/// eigenvalues, never a plausible number, and the identity frame.
///
/// A `Dual` result differentiates the rotations taken, the last step's included: the exit reads
/// values only, and that step annihilates the lanes of the entries it leaves (a diagonal input with
/// an off-diagonal lane gets its vectors' derivative there). Where the eigenvalues are simple that
/// is first-order perturbation theory, to the convergence of the exit. At a repeated eigenvalue
/// the eigenvalues are not differentiable, and the lanes are finite but in general no directional
/// derivative: at a multiple of the identity, a diagonal lane gives each eigenvalue one diagonal
/// entry's derivative, and an off-diagonal lane gives the eigenvalues none and the vectors a
/// rotation.
///
/// # Example
///
/// ```
/// use helicoid_linalg::{eig3, Mat3, Vector};
///
/// // [[2, 1, 0], [1, 2, 0], [0, 0, 5]] has the eigenvalues 1, 3, 5.
/// let a = Mat3::from_rows([
///     Vector([2.0_f64, 1.0, 0.0]),
///     Vector([1.0, 2.0, 0.0]),
///     Vector([0.0, 0.0, 5.0]),
/// ]);
/// let (values, vectors) = eig3(&a);
/// assert!(values.0.iter().zip([1.0, 3.0, 5.0]).all(|(l, w)| (l - w).abs() < 1e-12));
/// assert!((vectors.get(2, 2).abs() - 1.0).abs() < 1e-12); // the largest: the z axis
/// ```
#[inline]
pub fn eig3<S: Real>(a: &Mat3<S>) -> (Vec3<S>, Mat3<S>) {
    let ([(d0, v0), (d1, v1), (d2, v2)], back) = jacobi::<S, true>(a);
    let (l, [s0, s1, s2]) = ascending([d0, d1, d2]);
    let mut sign = S::one();
    let mut exchange = |swap: S::Mask, vx: Vec3<S>, vy: Vec3<S>| {
        sign = S::select(swap, -sign, sign);
        (Vec3::blend(swap, vy, vx), Vec3::blend(swap, vx, vy))
    };
    let (v0, v1) = exchange(s0, v0, v1);
    let (v1, v2) = exchange(s1, v1, v2);
    let (v0, v1) = exchange(s2, v0, v1);
    // Each column is within about `17 u` of unit length (measured), so one Newton step normalises
    // it to rounding.
    (
        Vector(l.map(|l| l * back)),
        Mat3::from_cols([unit(v0.scale(sign)), unit(v1), unit(v2)]),
    )
}

/// The eigenvalues of the symmetric 3x3 `a`, ascending: [`eig3`]`(a).0`, bit for bit at every
/// `S: Real` (a `NaN` is one value; `eig3_values_matches_reference`), the same rotations with the
/// frame not accumulated (`0104`).
///
/// # Accuracy
///
/// [`eig3`]'s, including its `Dual` paragraph: at a repeated eigenvalue, as in the example below,
/// the lanes are finite but in general no directional derivative.
///
/// # Domain
///
/// [`eig3`]'s: every input is legal and nothing is asserted; only the lower triangle is read, and
/// a non-finite entry gives `NaN` eigenvalues.
///
/// # Example
///
/// ```
/// use helicoid_linalg::{eig3_values, Mat3, Vector};
///
/// // A covariance block's largest eigenvalue: [[2, 1, 0], [1, 2, 0], [0, 0, 1]] has 1, 1, 3.
/// let a = Mat3::from_rows([
///     Vector([2.0_f64, 1.0, 0.0]),
///     Vector([1.0, 2.0, 0.0]),
///     Vector([0.0, 0.0, 1.0]),
/// ]);
/// let largest = eig3_values(&a).0[2];
/// assert!((largest - 3.0).abs() < 1e-12);
/// ```
#[inline]
pub fn eig3_values<S: Real>(a: &Mat3<S>) -> Vec3<S> {
    let ([(d0, _), (d1, _), (d2, _)], back) = jacobi::<S, false>(a);
    Vector(ascending([d0, d1, d2]).0.map(|l| l * back))
}
