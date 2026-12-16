//! Dekker/Knuth error-free transformations without fused multiply-add (D16).
//!
//! Shared by `coeffs::kernel` (`log_ratio_scale`, `0106`) and `so3::frame` (`0123`).

use helicoid_linalg::{Precision, Real};

/// `a² − p` exactly, for `p` the rounded `a²` and `a` given as [`halves`] (Dekker, squared).
#[inline]
pub(crate) fn square_error<S: Real>((ah, al): (S, S), p: S) -> S {
    ((ah * ah - p) + (ah + ah) * al) + al * al
}

/// Veltkamp's halves, `a = h + l` exactly with each half at most half `S`'s significand, so the
/// product of two halves is exact without a fused multiply-add (D16). The splitter
/// `2^⌈p/2⌉ + 1` is the format's, not a fitted value.
#[inline]
pub(crate) fn halves<S: Real>(a: S) -> (S, S) {
    let split = match S::PRECISION {
        Precision::F64 => S::lit(134_217_729.0),
        Precision::F32 => S::lit(4_097.0),
    };
    let c = split * a;
    let h = c - (c - a);
    (h, a - h)
}

/// `a b − p` exactly, for `p` the rounded `a b` and `a`, `b` given as [`halves`] (Dekker).
#[inline]
pub(crate) fn product_error<S: Real>((ah, al): (S, S), (bh, bl): (S, S), p: S) -> S {
    (((ah * bh - p) + ah * bl) + al * bh) + al * bl
}

/// `a + b − s` exactly, for `s` the rounded `a + b`, in either order (Knuth).
#[inline]
pub(crate) fn sum_error<S: Real>(a: S, b: S, s: S) -> S {
    let bb = s - a;
    (a - (s - bb)) + (b - bb)
}
