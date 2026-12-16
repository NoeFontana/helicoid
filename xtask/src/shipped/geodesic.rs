//! Geodesic ids (`so3_geodesic`, `se3_geodesic`, `PHASE4.md` §4).

use helicoid::{LieGroup, SEn3, SO3};
use helicoid_linalg::Real;

use super::{lookup, quat_of, quat_out, scalars, sen3_of};
use crate::conformance::corpus::Record;
use crate::conformance::subject::Output;

/// A geodesic id this subject answers (`PHASE4.md` §4).
///
/// An enum with an exhaustive `answer`, for the reason `So3` gives: a `_` arm once scored a
/// committed row under the wrong id's name.
#[derive(Clone, Copy)]
pub(super) enum Geodesic {
    So3,
    Se3,
}

impl Geodesic {
    const ALL: [(&'static str, Geodesic); 2] = [
        ("so3_geodesic", Geodesic::So3),
        ("se3_geodesic", Geodesic::Se3),
    ];

    pub(super) fn of_fn(fn_id: &str) -> Option<Self> {
        lookup(&Self::ALL, fn_id)
    }

    /// The shipped answer at `S`; nothing when the record holds no usable input.
    ///
    /// The poses reach the group as the corpus holds them, through `from_quat_unchecked`: the
    /// reference is the geodesic between the two rotations the records *denote*, so it normalizes
    /// both, and a program carrying the stored quaternion reads about half an `u` of `‖q‖² − 1`
    /// for it. That difference is the shipped behaviour and is what the row measures.
    pub(super) fn answer<S: Real + Into<f64>>(self, record: &Record) -> Output {
        let Some(&[t]) = scalars::<S>(record, "t")
            .as_deref()
            .and_then(|v| v.first_chunk::<1>())
        else {
            return Output::new();
        };
        match self {
            Geodesic::So3 => {
                let (Some(q0), Some(q1)) = (quat_of::<S>(record, "q0"), quat_of::<S>(record, "q1"))
                else {
                    return Output::new();
                };
                let (x0, x1) = (SO3::from_quat_unchecked(q0), SO3::from_quat_unchecked(q1));
                quat_out(&SO3::geodesic(&x0, &x1, t).quat())
            }
            Geodesic::Se3 => {
                let (Some(x0), Some(x1)) = (
                    sen3_of::<S, 1>(record, "q0", "x0"),
                    sen3_of::<S, 1>(record, "q1", "x1"),
                ) else {
                    return Output::new();
                };
                let (r, cols) = SEn3::<S, 1>::geodesic(&x0, &x1, t).parts();
                let mut out = quat_out(&r.quat());
                out.insert("x".to_string(), cols[0].0.map(Into::into).to_vec());
                out
            }
        }
    }
}
