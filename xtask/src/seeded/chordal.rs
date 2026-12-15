//! The seeded chordal mean (`0122` decision 6): the composition of public functions that is
//! `NUMERICS.md` §14's twin of `so3::chordal_mean`, the clean subject the record's two seeded
//! defects are measured against, and those defects.
//!
//! - **Clean**: `M = Σ wᵢ Rᵢ` and `W = Σ wᵢ` in the samples' order from `SO3::to_matrix`, each entry
//!   a multiply then an add; `R̄ = nearest_rotation(M)` and `SO3::from_matrix(R̄)`;
//!   `P = R̄ᵀM`, `H = ½(P + Pᵀ)` formed on its lower triangle and mirrored, and `λ =
//!   eig3_values(H)` over `W` (`1` where `W ≤ 0`).
//! - **The conditioning without its sign**: `λ = (|σ₃|, σ₂, σ₁)/W` from `svd3(M)`, the mean clean:
//!   what a consumer that reads `svd3` without `d` reports (`0122` *Context*), caught on `det:neg`.
//! - **The quaternions summed**: `q̄ = Σ wᵢqᵢ / ‖Σ wᵢqᵢ‖`, `λ` clean: `q` and `−q` are one rotation,
//!   and a sum of both cancels, caught on `qsign`.

use helicoid::{Quat, SO3};
use helicoid_linalg::{eig3_values, nearest_rotation, svd3, Mat3, Matrix, Precision, Real, Vector};

use crate::conformance::corpus::Record;
use crate::conformance::subject::{Output, Registered, Subject};
use crate::shipped::{chordal_inputs, chordal_out};

/// The id the evaluator answers.
pub(crate) const ID: &str = "so3_chordal_mean";

/// A seeded defect of `0122` decision 6.
#[derive(Clone, Copy, Debug)]
pub(crate) enum Planted {
    /// `λ` from `svd3`'s `(|σ₃|, σ₂, σ₁)`, without `d`.
    NoSign,
    /// `q̄` the normalized weighted sum of the quaternions.
    SummedQuaternions,
}

impl Planted {
    pub(crate) const ALL: [Planted; 2] = [Planted::NoSign, Planted::SummedQuaternions];

    pub(crate) fn name(self) -> &'static str {
        match self {
            Planted::NoSign => "seeded:chordal-no-sign",
            Planted::SummedQuaternions => "seeded:chordal-summed-quaternions",
        }
    }

    /// The stratum the defect must be caught on, at both precisions.
    pub(crate) fn site(self) -> &'static str {
        match self {
            Planted::NoSign => "det:neg",
            Planted::SummedQuaternions => "qsign",
        }
    }
}

/// `(R̄, λ)` of the samples, the twin's composition, with `planted` in it.
pub(crate) fn mean<S: Real>(samples: &[(SO3<S>, S)], planted: Option<Planted>) -> (SO3<S>, [S; 3]) {
    let mut m = Matrix::from_cols([Vector([S::zero(); 3]); 3]);
    let mut w = S::zero();
    for (r, wi) in samples {
        let rm = r.to_matrix();
        for c in 0..3 {
            for k in 0..3 {
                m.set(k, c, m.get(k, c) + *wi * rm.get(k, c));
            }
        }
        w = w + *wi;
    }
    let rbar = nearest_rotation(&m);
    let p = rbar.transpose() * m;
    let half = S::lit(0.5);
    let mut h: Mat3<S> = Matrix::from_cols([Vector([S::zero(); 3]); 3]);
    for c in 0..3 {
        for k in c..3 {
            let x = (p.get(k, c) + p.get(c, k)) * half;
            h.set(k, c, x);
            h.set(c, k, x);
        }
    }
    let scale = S::select(w.le(S::zero()), S::one(), w);
    let lambda = match planted {
        Some(Planted::NoSign) => {
            let (_, sigma, _) = svd3(&m);
            [sigma.0[2].abs(), sigma.0[1], sigma.0[0]]
        }
        _ => eig3_values(&h).0,
    }
    .map(|l| l / scale);
    let mean = match planted {
        Some(Planted::SummedQuaternions) => {
            let mut sum = [S::zero(); 4];
            for (r, wi) in samples {
                let q = r.quat();
                for (s, x) in sum.iter_mut().zip([q.w, q.x, q.y, q.z]) {
                    *s = *s + *wi * x;
                }
            }
            let n =
                ((sum[0] * sum[0] + sum[1] * sum[1]) + (sum[2] * sum[2] + sum[3] * sum[3])).sqrt();
            SO3::from_quat_unchecked(Quat {
                w: sum[0] / n,
                x: sum[1] / n,
                y: sum[2] / n,
                z: sum[3] / n,
            })
        }
        _ => SO3::from_matrix(&rbar),
    };
    (mean, lambda)
}

fn answer<S: Real + Into<f64>>(record: &Record, planted: Option<Planted>) -> Output {
    let Some(samples) = chordal_inputs::<S>(record) else {
        return Output::new();
    };
    let (r, lambda) = mean(&samples, planted);
    chordal_out(&r, Vector(lambda))
}

/// The clean evaluator, or one planted defect.
pub(crate) struct Chordal(pub(crate) Option<Planted>);

impl Subject for Chordal {
    fn name(&self) -> &str {
        self.0.map_or("seeded:chordal", Planted::name)
    }

    fn supports(&self, fn_id: &str) -> bool {
        fn_id == ID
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

/// The clean evaluator as a subject a run names (`--subject seeded:chordal`), never a plain run's.
pub(crate) fn registered() -> Registered {
    Registered {
        version: "0122".to_string(),
        version_f32: "0122".to_string(),
        no_f32: None,
        subject: Box::new(Chordal(None)),
        planted: true,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::conformance::testkit::record;

    /// Three half turns sum to `−I`: the mean is one of the half turns, `λ = (−1, 1, 1)/3` clean
    /// and `(1, 1, 1)/3` without `d`; one sample is its own mean with `λ = (1, 1, 1)`. Both
    /// precisions, every value exact.
    #[test]
    fn the_half_turns_read_d_and_one_sample_reads_one() -> Result<(), String> {
        let half_turns = record(
            &[
                (
                    "q",
                    &[0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 1.0],
                ),
                ("w", &[1.0, 1.0, 1.0]),
            ],
            &[],
        )?;
        let one = record(&[("q", &[0.5, -0.5, 0.5, 0.5]), ("w", &[3.0])], &[])?;
        for precision in [Precision::F64, Precision::F32] {
            let third = match precision {
                Precision::F64 => 1.0 / 3.0,
                Precision::F32 => f64::from(1.0f32 / 3.0),
            };
            let clean = Chordal(None).eval(ID, &half_turns, precision);
            assert_eq!(clean["lambda"], [-third, third, third]);
            let blind = Chordal(Some(Planted::NoSign)).eval(ID, &half_turns, precision);
            assert_eq!(blind["lambda"], [third, third, third]);
            let out = Chordal(None).eval(ID, &one, precision);
            assert_eq!(out["lambda"], [1.0, 1.0, 1.0]);
            assert_eq!(out["q"], [0.5, -0.5, 0.5, 0.5]);
        }
        // A quaternion and its negative: the sum cancels to NaN, the clean mean is the rotation.
        let both = record(
            &[
                ("q", &[0.6, 0.8, 0.0, 0.0, -0.6, -0.8, 0.0, 0.0]),
                ("w", &[1.0, 1.0]),
            ],
            &[],
        )?;
        let summed = Chordal(Some(Planted::SummedQuaternions)).eval(ID, &both, Precision::F64);
        assert!(summed["q"].iter().all(|x| x.is_nan()));
        let clean = Chordal(None).eval(ID, &both, Precision::F64);
        assert!(
            (clean["q"][0].abs() - 0.6).abs() < 1e-15,
            "{:?}",
            clean["q"]
        );
        Ok(())
    }
}
