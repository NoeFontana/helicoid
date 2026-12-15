//! The seeded frame (`0123` decision 6): `NUMERICS.md` §23 written out on `helicoid-linalg`'s
//! vectors, the clean subject the record's three seeded defects are measured against, and those
//! defects. Only the set mask's arm is written out: where the mask is clear the answer is the
//! shipped `SO3::from_x_axis_z_hint`'s, the degenerate arm no defect reaches.
//!
//! - **`ŷ = x̂ × ẑ`**, a left-handed frame, which the frame's quaternion turns into some rotation:
//!   caught by the forward error at every `psi:*` and `scale:*` stratum.
//! - **The single projection**, `ẑ` the normalized `z' − (z'·x̂)x̂` and `ŷ = ẑ × x̂`, the definition
//!   evaluated as written: orthonormal only to `u / sin ψ`, which the frame's quaternion spreads
//!   over every axis, caught at `psi:1e-8` (`psi:1e-6@f32`) by the exact axis `R e_x`.
//! - **`c = z × x̂`** in place of `z' × x'`: `x̂` is rounded, so `c` is not zero on an exactly
//!   parallel pair and the mask is set there, caught at `exact:parallel` by the mask.

use helicoid::{Quat, SO3};
use helicoid_linalg::{Precision, Real, Vec3, Vector};

use crate::conformance::corpus::Record;
use crate::conformance::subject::{Output, Registered, Subject};
use crate::shipped::frame::{frame_inputs, value_out, IDS};

/// A seeded defect of `0123` decision 6.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Planted {
    LeftHanded,
    SingleProjection,
    UnscaledCross,
}

impl Planted {
    pub(crate) const ALL: [Planted; 3] = [
        Planted::LeftHanded,
        Planted::SingleProjection,
        Planted::UnscaledCross,
    ];

    pub(crate) fn name(self) -> &'static str {
        match self {
            Planted::LeftHanded => "seeded:frame-left-handed",
            Planted::SingleProjection => "seeded:frame-single-projection",
            Planted::UnscaledCross => "seeded:frame-unscaled-cross",
        }
    }

    /// Whether the defect must be caught on `stratum` (its name without `@f32`, or with it).
    pub(crate) fn judged(self, stratum: &str) -> bool {
        match self {
            Planted::LeftHanded => stratum.starts_with("psi:") || stratum.starts_with("scale:"),
            Planted::SingleProjection => matches!(stratum, "psi:1e-8" | "psi:1e-6@f32"),
            Planted::UnscaledCross => stratum.trim_end_matches("@f32") == "exact:parallel",
        }
    }
}

/// The largest `|v_i|`, the first of equals, as §23's `m(v)`.
fn max_abs<S: Real>(v: Vec3<S>) -> S {
    let [a, b, c] = v.0.map(S::abs);
    let m = S::select(a.lt(b), b, a);
    S::select(m.lt(c), c, m)
}

/// `v / d`, three divisions.
fn over<S: Real>(v: Vec3<S>, d: S) -> Vec3<S> {
    Vector(v.0.map(|e| e / d))
}

/// Veltkamp's halves, `a = h + l` exactly, each half at most half the significand.
fn halves<S: Real>(a: S) -> (S, S) {
    let split = match S::PRECISION {
        Precision::F64 => S::lit(134_217_729.0),
        Precision::F32 => S::lit(4_097.0),
    };
    let c = split * a;
    let h = c - (c - a);
    (h, a - h)
}

/// `a b − p` exactly, for `p` the rounded `a b` (Dekker).
fn product_error<S: Real>((ah, al): (S, S), (bh, bl): (S, S), p: S) -> S {
    (((ah * bh - p) + ah * bl) + al * bh) + al * bl
}

/// `a + b − s` exactly, for `s` the rounded `a + b` (Knuth).
fn sum_error<S: Real>(a: S, b: S, s: S) -> S {
    let bb = s - a;
    (a - (s - bb)) + (b - bb)
}

fn two_sum<S: Real>(a: S, b: S) -> (S, S) {
    let s = a + b;
    (s, sum_error(a, b, s))
}

/// §23's quaternion of the frame `[x̂ ŷ ẑ]`: Shepperd's column at `SO3::from_matrix`'s pivot in two
/// words, times `y = 1/(2√c_j)` with each product's error, and one Newton step on its norm.
fn frame_quat<S: Real<Mask = bool>>([xh, yh, zh]: [Vec3<S>; 3]) -> Quat<S> {
    let one = S::one();
    let ([m00, m10, m20], [m01, m11, m21], [m02, m12, m22]) = (xh.0, yh.0, zh.0);
    let trace = (m00 + m11) + m22;
    let c = [
        one + trace,
        (one + m00 - m11) - m22,
        (one + m11 - m00) - m22,
        (one + m22 - m00) - m11,
    ];
    let (best01, best23) = (c[1].lt(c[0]), c[3].lt(c[2]));
    let first = S::select(best23, c[2], c[3]).lt(S::select(best01, c[0], c[1]));
    let j = match (first, best01, best23) {
        (true, true, _) => 0,
        (true, false, _) => 1,
        (false, _, true) => 2,
        (false, _, false) => 3,
    };
    let (t, o) = match j {
        0 => ([m00, m11, m22], [m21, -m12, m02, -m20, m10, -m01]),
        1 => ([m00, -m11, -m22], [m21, -m12, m01, m10, m02, m20]),
        2 => ([-m00, m11, -m22], [m02, -m20, m01, m10, m12, m21]),
        _ => ([-m00, -m11, m22], [m10, -m01, m02, m20, m12, m21]),
    };
    let (s0, e0) = two_sum(t[0], t[1]);
    let (s1, e1) = two_sum(s0, t[2]);
    let (p, e2) = two_sum(one, s1);
    let col = [
        (p, (e0 + e1) + e2),
        two_sum(o[0], o[1]),
        two_sum(o[2], o[3]),
        two_sum(o[4], o[5]),
    ];
    let y = S::lit(0.5) / c[j].sqrt();
    let ys = halves(y);
    let vt = col.map(|(h, l)| {
        let v = h * y;
        (v, product_error(halves(h), ys, v) + l * y)
    });
    let sq = vt.map(|(v, _)| v * v);
    let (n01, n012) = (sq[0] + sq[1], (sq[0] + sq[1]) + sq[2]);
    let n2 = n012 + sq[3];
    let sq_lo = vt.map(|(v, _)| {
        let (vh, vl) = halves(v);
        ((vh * vh - v * v) + (vh + vh) * vl) + vl * vl
    });
    let n2_lo = ((sum_error(sq[0], sq[1], n01) + sum_error(n01, sq[2], n012))
        + sum_error(n012, sq[3], n2))
        + ((sq_lo[0] + sq_lo[1]) + (sq_lo[2] + sq_lo[3]))
        + S::lit(2.0)
            * ((vt[0].0 * vt[0].1 + vt[1].0 * vt[1].1) + (vt[2].0 * vt[2].1 + vt[3].0 * vt[3].1));
    let half_e = S::lit(0.5) * ((one - n2) - n2_lo);
    let mut q = vt.map(|(v, t)| v + (t + v * half_e));
    // The pivot's entry comes first in `col`; it belongs at `j`.
    q[..=j].rotate_left(1);
    let [w, x, y, z] = q;
    Quat { w, x, y, z }
}

/// `(R, sin ψ, valid)` of §23 with `planted` in it.
pub(crate) fn evaluate<S: Real<Mask = bool>>(
    x: Vec3<S>,
    z: Vec3<S>,
    planted: Option<Planted>,
) -> (SO3<S>, S, bool) {
    let (zero, one) = (S::zero(), S::one());
    let poison = |v: Vec3<S>| (v.0[0] * zero + v.0[1] * zero) + v.0[2] * zero;
    let finite = (poison(x) + poison(z)).le(zero);
    let (mx, mz) = (max_abs(x), max_abs(z));
    let (xpos, zpos) = (zero.lt(mx), zero.lt(mz));
    let xs = over(x, S::select(xpos, mx, one));
    let zs = over(z, S::select(zpos, mz, one));
    let c = match planted {
        Some(Planted::UnscaledCross) => z.cross(over(xs, xs.norm())),
        _ => zs.cross(xs),
    };
    let mc = max_abs(c);
    let valid = finite && xpos && zero.lt(mc);
    if !valid {
        let (r, sin, _) = SO3::from_x_axis_z_hint(x, z);
        return (r, sin, false);
    }
    let nx = xs.norm();
    let xh = over(xs, nx);
    let cs = over(c, mc);
    let nc = cs.norm();
    let (yh, zh) = match planted {
        Some(Planted::SingleProjection) => {
            let v = zs - xh.scale(zs.dot(xh));
            let zh = over(v, v.norm());
            (zh.cross(xh), zh)
        }
        Some(Planted::LeftHanded) => {
            let w = xh.cross(cs);
            let zh = over(w, w.norm());
            (xh.cross(zh), zh)
        }
        _ => {
            let w = xh.cross(cs);
            let zh = over(w, w.norm());
            (zh.cross(xh), zh)
        }
    };
    let mcn = mc * nc;
    let a = zs.dot(xs).abs();
    let le = a.le(mcn);
    let r = S::select(le, a, mcn) / S::select(le, mcn, a);
    let sin = S::select(le, one, r) / (one + r * r).sqrt();
    (
        SO3::from_quat_unchecked(frame_quat([xh, yh, zh])),
        sin,
        valid,
    )
}

fn answer<S: Real<Mask = bool> + Into<f64>>(record: &Record, planted: Option<Planted>) -> Output {
    let Some((x, z)) = frame_inputs::<S>(record) else {
        return Output::new();
    };
    let (r, sin, valid) = evaluate(x, z, planted);
    value_out(&r, sin, valid)
}

/// The clean evaluator, or one planted defect, over `so3_from_x_z`.
pub(crate) struct Frame(pub(crate) Option<Planted>);

impl Subject for Frame {
    fn name(&self) -> &str {
        self.0.map_or("seeded:frame", Planted::name)
    }

    fn supports(&self, fn_id: &str) -> bool {
        fn_id == IDS[0]
    }

    fn eval(&self, fn_id: &str, record: &Record, precision: Precision) -> Output {
        if !self.supports(fn_id) {
            return Output::new();
        }
        match precision {
            Precision::F64 => answer::<f64>(record, self.0),
            Precision::F32 => answer::<f32>(record, self.0),
        }
    }
}

/// The clean evaluator as a subject a run names (`--subject seeded:frame`), never a plain run's.
pub(crate) fn registered() -> Registered {
    Registered {
        version: "0123".to_string(),
        version_f32: "0123".to_string(),
        no_f32: None,
        subject: Box::new(Frame(None)),
        planted: true,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::conformance::subject::Subject;
    use crate::conformance::{corpus, corpus_dir};
    use crate::shipped::Helicoid;

    /// The clean evaluator is the shipped function, bit for bit, on every record of the corpus at
    /// both precisions, so a defect's reading is the defect's alone.
    #[test]
    fn the_clean_frame_is_the_shipped_one_on_the_corpus() -> Result<(), String> {
        let dir = corpus_dir()?;
        let entry = corpus::manifest(&dir)?
            .into_iter()
            .find(|e| e.fn_id == IDS[0])
            .ok_or("no so3_from_x_z file")?;
        for r in &corpus::read(&dir, &entry)? {
            let precision = match r.is_f32_stratum() {
                true => Precision::F32,
                false => Precision::F64,
            };
            let (got, want) = (
                Frame(None).eval(IDS[0], r, precision),
                Helicoid.eval(IDS[0], r, precision),
            );
            for (k, v) in &want {
                let bits = |x: &Vec<f64>| x.iter().map(|x| x.to_bits()).collect::<Vec<_>>();
                assert_eq!(bits(&got[k]), bits(v), "record {} {k}", r.id);
            }
        }
        Ok(())
    }

    /// `x = e_x`, `z = e_z`: the identity, clean; the left-handed frame `[e_x, −e_y, e_z]` is no
    /// rotation and comes back as another; `z = 3x` sets the mask only with `c = z × x̂`.
    #[test]
    fn each_defect_moves_what_it_should() {
        let (ex, ez) = (Vector([1.0, 0.0, 0.0]), Vector([0.0, 0.0, 2.0]));
        let q = |r: SO3<f64>| {
            let q = r.quat();
            [q.w, q.x, q.y, q.z]
        };
        assert_eq!(q(evaluate(ex, ez, None).0), [1.0, 0.0, 0.0, 0.0]);
        assert_ne!(
            q(evaluate(ex, ez, Some(Planted::LeftHanded)).0),
            [1.0, 0.0, 0.0, 0.0]
        );
        let (x, z) = (Vector([3.0, 5.0, 7.0]), Vector([9.0, 15.0, 21.0]));
        assert!(!evaluate(x, z, None).2);
        assert!(evaluate(x, z, Some(Planted::UnscaledCross)).2);
    }
}
