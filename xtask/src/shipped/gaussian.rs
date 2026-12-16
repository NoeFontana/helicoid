//! Gaussian Mahalanobis distance ids (`0065`: `gaussian_mahalanobis_se{3,23}`).

use helicoid::{Gaussian, Left, Right, SEn3};
use helicoid_linalg::Real;

use super::linalg::matrix;
use super::{lookup, sen3_of};
use crate::conformance::corpus::Record;
use crate::conformance::subject::Output;

/// A `Gaussian` id of `0065` this subject answers, at both precisions: `mahalanobis_sq` of a
/// right or a left Gaussian on SE(3) or SE_2(3), as a consumer's gate calls it.
#[derive(Clone, Copy)]
pub(super) enum GaussianId {
    Se3,
    Se23,
}

impl GaussianId {
    pub(super) const ALL: [(&'static str, GaussianId); 2] = [
        ("gaussian_mahalanobis_se3", GaussianId::Se3),
        ("gaussian_mahalanobis_se23", GaussianId::Se23),
    ];

    pub(super) fn of_fn(fn_id: &str) -> Option<Self> {
        lookup(&Self::ALL, fn_id)
    }

    /// The shipped answer at `S`; nothing when the record holds no usable input (an `@f32` record
    /// whose input is not exactly a binary32 included).
    pub(super) fn answer<S: Real<Mask = bool> + Into<f64>>(self, record: &Record) -> Output {
        match self {
            GaussianId::Se3 => mahalanobis_answer::<S, 1, 6>(record),
            GaussianId::Se23 => mahalanobis_answer::<S, 2, 9>(record),
        }
    }
}

fn mahalanobis_answer<S: Real<Mask = bool> + Into<f64>, const N: usize, const D: usize>(
    record: &Record,
) -> Output {
    let (Some(mean), Some(x), Some(cov), Some(&[side])) = (
        sen3_of::<S, N>(record, "q0", "x0"),
        sen3_of::<S, N>(record, "q1", "x1"),
        matrix::<S, D>(record, "Sigma"),
        record.input("side"),
    ) else {
        return Output::new();
    };
    let (d2, ok) = if side == 0.0 {
        Gaussian::<S, SEn3<S, N>, Right, D>::new(mean, cov).mahalanobis_sq(&x)
    } else {
        Gaussian::<S, SEn3<S, N>, Left, D>::new(mean, cov).mahalanobis_sq(&x)
    };
    Output::from([
        ("d2".to_string(), vec![d2.into()]),
        ("valid".to_string(), vec![if ok { 1.0 } else { 0.0 }]),
    ])
}
