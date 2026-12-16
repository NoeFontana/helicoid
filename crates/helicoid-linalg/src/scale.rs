//! Power-of-two scaling windows and normalisation helpers shared by the 3x3 and `N x N`
//! decompositions (`docs/PHASE2.md` §6, decisions `0081`, `0101`, `0111`, `0117`).

use crate::real::{is_finite, pow2, pow2_step, Blend, Mask, Precision, Real};
use crate::vector::Vector;

/// The window `[lo, hi)` of the largest `|entry|` inside which the matrix is not scaled, and the
/// two-sided power-of-two steps that bring any other finite matrix into it (`0081` decision 3).
/// Inside it `d^2 + 4 a_pq^2` cannot overflow and every square that matters is normal.
pub(crate) const WINDOW_F64: Window = Window {
    lo: pow2(-128),
    hi: pow2(128),
    steps: &[pow2(512), pow2(256), pow2(128), pow2(64)],
};
pub(crate) const WINDOW_F32: Window = Window {
    lo: pow2(-32),
    hi: pow2(32),
    steps: &[pow2(64), pow2(32), pow2(16), pow2(8)],
};
const _: () = assert!(WINDOW_F64.reaches(Precision::F64) && WINDOW_F32.reaches(Precision::F32));

/// The window of the precision: [`WINDOW_F64`] or [`WINDOW_F32`].
#[inline(always)]
pub(crate) fn window<S: Real>() -> &'static Window {
    match S::PRECISION {
        Precision::F64 => &WINDOW_F64,
        Precision::F32 => &WINDOW_F32,
    }
}

/// A scaling window `[lo, hi)` of the largest `|entry|` and the steps of its [`ladder`].
pub(crate) struct Window {
    pub(crate) lo: f64,
    pub(crate) hi: f64,
    pub(crate) steps: &'static [f64],
}

impl Window {
    /// Whether [`ladder`] brings a largest `|entry|` in every binade of the precision, subnormal
    /// ones included, into the window, with both of its factors and the power of two that undoes
    /// them representable: what [`into_window`] relies on, checked at compile time for every
    /// window.
    pub(crate) const fn reaches(&self, p: Precision) -> bool {
        // The binade of a power of two, and whether `2^e` is representable at `p`.
        const fn exponent(x: f64) -> i32 {
            ((x.to_bits() >> 52) & 0x7ff) as i32 - 1023
        }
        const fn fits(e: i32, p: Precision) -> bool {
            match p {
                Precision::F64 => -1074 <= e && e <= 1023,
                Precision::F32 => -149 <= e && e <= 127,
            }
        }
        let (lo, hi) = (exponent(self.lo), exponent(self.hi));
        let mut e = match p {
            Precision::F64 => -1074,
            Precision::F32 => -149,
        };
        while fits(e, p) {
            // `m` in `[2^e, 2^(e+1))`; the factors `2^first` and `2^rest`.
            let (mut x, mut first, mut rest) = (e, 0, 0);
            if x < lo || x >= hi {
                let mut i = 0;
                while i < self.steps.len() {
                    // `real::pow2_step` at `2^k`: down where `m >= 2^k`, up where `m < 2^(1-k)`.
                    let k = exponent(self.steps[i]);
                    if !(fits(k, p) && fits(-k, p)) {
                        return false;
                    }
                    let s = if x >= k {
                        -k
                    } else if x <= -k {
                        k
                    } else {
                        0
                    };
                    x += s;
                    if i == 0 {
                        first = s;
                    } else {
                        rest += s;
                    }
                    if !(fits(rest, p) && fits(-rest, p) && fits(-first - rest, p)) {
                        return false;
                    }
                    i += 1;
                }
            }
            if x < lo || x >= hi {
                return false;
            }
            e += 1;
        }
        true
    }
}

/// The scaling steps of [`into_window`], out of line: rarely taken, as `cubic`'s ladders. At `2^k`
/// the scale is divided by it where the largest `|entry|` `m` is at least `2^k` and multiplied
/// where `m` is below `2^(1-k)` (`real::pow2_step`). Only scalars cross the call: the first step's
/// factor and the product of the others, two factors because one `f32` cannot carry the smallest
/// subnormal to `svd3`'s window ([`Window::reaches`]).
#[cold]
#[inline(never)]
pub(crate) fn ladder<S: Real>(steps: &[f64], m: S) -> (S, S) {
    let one = S::one();
    let Some((&k, steps)) = steps.split_first() else {
        return (one, one);
    };
    let (first, _) = pow2_step(k, m);
    let (_, rest) = steps.iter().fold((m * first, one), |(m, rest), &k| {
        let (f, _) = pow2_step(k, m);
        (m * f, rest * f)
    });
    (first, rest)
}

/// The one scaling rule of [`into_window`] and `eig_sym`: `inside` where the largest `|entry|` `m`
/// is in the window `w` or zero, else `scale` of the exact powers of two `f`, `g` that bring it
/// there, which only that arm runs; and `back = (1 / f) (1 / g)`, which undoes them, `NaN` where
/// an entry is not `finite`, so one product per value both scales back and reports.
#[inline(always)]
pub(crate) fn window_scale<S: Real, T: Blend<S>>(
    m: S,
    finite: S::Mask,
    w: &Window,
    inside: T,
    scale: impl FnOnce(S, S) -> T,
) -> (T, S) {
    let (zero, one) = (S::zero(), S::one());
    let within = S::lit(w.lo).le(m).and(m.lt(S::lit(w.hi))).or(m.le(zero));
    let (t, back) = S::branch(
        within,
        move || (inside, one),
        move || {
            let (f, g) = ladder(w.steps, m);
            (scale(f, g), (one / f) * (one / g))
        },
    );
    (t, S::select(finite, back, S::zero() / S::zero()))
}

/// The entries, all zero where one is not finite (the safe argument), scaled by [`window_scale`]:
/// `(entries, finite, m, back)`, `m` their largest `|entry|`. The largest entry stays normal, so
/// it scales exactly; an entry that falls below the smallest normal rounds, at most twice by less
/// than `2^-1074` of `2^k`, far below `u |A|`.
#[inline(always)]
pub(crate) fn into_window<S: Real, const N: usize>(
    e: [S; N],
    w: &Window,
) -> ([S; N], S::Mask, S, S) {
    let zero = S::zero();
    let finite = e[1..]
        .iter()
        .fold(is_finite(e[0]), |ok, &x| ok.and(is_finite(x)));
    let e = e.map(|x| S::select(finite, x, zero));
    let m = largest(&e);
    let ((e, m), back) = window_scale(m, finite, w, (e, m), move |f, g| {
        (e.map(|x| x * f * g), m * f * g)
    });
    (e, finite, m, back)
}

/// One Newton step on `1 / |v|`, `v (3 - |v|^2) / 2`: the normalisation, with no root and no
/// division, of a column within a few `u` of unit length (`0084`); `eig_sym`'s at every `N`.
#[inline(always)]
pub(crate) fn unit<S: Real, const N: usize>(v: Vector<S, N>) -> Vector<S, N> {
    v.scale(S::lit(1.5) - S::lit(0.5) * v.norm_sq())
}

/// The smallest normal number, below which `angle` takes its safe arm.
#[inline(always)]
pub(crate) fn smallest_normal<S: Real>() -> S {
    S::lit(match S::PRECISION {
        Precision::F64 => const { pow2(-1022) },
        Precision::F32 => const { pow2(-126) },
    })
}

/// The largest `|entry|`.
#[inline]
pub(crate) fn largest<S: Real, const N: usize>(e: &[S; N]) -> S {
    e.iter().fold(S::zero(), |m, &x| {
        let x = x.abs();
        S::select(m.lt(x), x, m)
    })
}
