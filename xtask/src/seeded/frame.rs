//! The seeded frame (`0123` decision 6): `NUMERICS.md` §23 written out on `helicoid-linalg`'s
//! vectors, the clean subject the record's three seeded defects are measured against, and those
//! defects. Only the set mask's arm is written out: where the mask is clear the answer is the
//! shipped `SO3::from_x_axis_z_hint`'s, the degenerate arm no defect reaches.
//!
//! - **`ŷ = x̂ × ẑ`**, a left-handed frame, which `SO3::from_matrix` turns into some rotation:
//!   caught by the forward error at every `psi:*` and `scale:*` stratum.
//! - **The single projection**, `ẑ` the normalized `z' − (z'·x̂)x̂` and `ŷ = ẑ × x̂`, the definition
//!   evaluated as written: orthonormal only to `u / sin ψ`, which `SO3::from_matrix` spreads over
//!   every axis, caught at `psi:1e-8` (`psi:1e-6@f32`) by the exact axis `R e_x`.
//! - **`c = z × x̂`** in place of `z' × x'`: `x̂` is rounded, so `c` is not zero on an exactly
//!   parallel pair and the mask is set there, caught at `exact:parallel` by the mask.

use helicoid::SO3;
use helicoid_linalg::{Mat3, Precision, Real, Vec3, Vector};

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
    let y0 = over(cs, nc);
    let (yh, zh) = match planted {
        Some(Planted::SingleProjection) => {
            let v = zs - xh.scale(zs.dot(xh));
            let zh = over(v, v.norm());
            (zh.cross(xh), zh)
        }
        Some(Planted::LeftHanded) => {
            let w = xh.cross(y0);
            let zh = over(w, w.norm());
            (xh.cross(zh), zh)
        }
        _ => {
            let w = xh.cross(y0);
            let zh = over(w, w.norm());
            (zh.cross(xh), zh)
        }
    };
    let mcn = mc * nc;
    let sin = mcn / (zs.norm() * nx);
    (SO3::from_matrix(&Mat3::from_cols([xh, yh, zh])), sin, valid)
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
