//! S² chart ids (`0063`, `0067`: `s2_retract`, `s2_local`).

use helicoid::{Chart, RnTangent, S2Chart, Tangent, S2};
use helicoid_linalg::{Real, Vector};

use super::{lookup, scalars};
use crate::conformance::corpus::Record;
use crate::conformance::subject::Output;

/// `s2_retract` and `s2_local` (`0063`, `0067`), with `@f32` strata, so answered at both
/// precisions: the chart at `n`, then `retract(δ)` as `m` or `local(m)` as `delta`, every input
/// read exactly at `S`.
#[derive(Clone, Copy)]
pub(crate) enum Sphere {
    Retract,
    Local,
}

impl Sphere {
    const ALL: [(&'static str, Sphere); 2] =
        [("s2_retract", Sphere::Retract), ("s2_local", Sphere::Local)];

    pub(crate) fn of_fn(fn_id: &str) -> Option<Self> {
        lookup(&Self::ALL, fn_id)
    }

    pub(super) fn answer<S: Real + Into<f64>>(self, record: &Record) -> Output {
        let Some(chart) = s2_of::<S>(record, "n").map(|n| S2Chart::at(&n)) else {
            return Output::new();
        };
        self.answer_with(&chart, record)
    }

    /// The answer in a given chart, which `selftest_s2`'s sign-bit planting supplies: one parser
    /// and one output shape for the clean and the planted subjects.
    pub(crate) fn answer_with<S: Real + Into<f64>>(
        self,
        chart: &S2Chart<S>,
        record: &Record,
    ) -> Output {
        match self {
            Sphere::Retract => {
                let Some(d) = scalars::<S>(record, "delta").filter(|d| d.len() == 2) else {
                    return Output::new();
                };
                let m = chart.retract(&RnTangent::read_dense(&d));
                Output::from([("m".to_string(), m.vec().0.map(Into::into).to_vec())])
            }
            Sphere::Local => {
                let Some(m) = s2_of::<S>(record, "m") else {
                    return Output::new();
                };
                let d = chart.local(&m).rho.0;
                Output::from([("delta".to_string(), d.map(Into::into).to_vec())])
            }
        }
    }
}

/// The point `key` of a record, exactly at `S`: a corpus point is a rounded unit vector, inside
/// what `S2::from_vec_unchecked` vouches for at either precision.
pub(crate) fn s2_of<S: Real>(record: &Record, key: &str) -> Option<S2<S>> {
    let v = scalars::<S>(record, key)?;
    let v: [S; 3] = v.try_into().ok()?;
    Some(S2::from_vec_unchecked(Vector(v)))
}
