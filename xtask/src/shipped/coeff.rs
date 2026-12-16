//! Coefficient kernel ids (`coeff_*`): the swept groups of `helicoid::coeffs` (`Swept`) and the
//! unswept `coeff_alpha` (`0062`).

use helicoid::__sweep as k;
use helicoid_linalg::{Dual, Real};

use super::lookup;
use crate::conformance::corpus::Record;
use crate::conformance::subject::Output;
use crate::seeded::{exact_input, input, Coeff, Input, Swept};

/// The group of `id` at `x`, as the shipped kernel evaluates it.
pub(crate) fn shipped<S: Real>(id: Swept, x: Input<Dual<S, 1>>) -> Dual<S, 1> {
    match id {
        Swept::Coeff(Coeff::K) => k::exp_coeffs(x.z).0,
        Swept::CosHalf => k::exp_coeffs(x.z).1,
        Swept::Coeff(Coeff::A) => k::jr_coeffs(x.z).0,
        Swept::Coeff(Coeff::B) => k::jr_coeffs(x.z).1,
        Swept::Coeff(Coeff::C) => k::jr_inv_coeff(x.z),
        Swept::Coeff(Coeff::D) => k::q_coeffs(x.z).1,
        Swept::Coeff(Coeff::E) => k::q_coeffs(x.z).2,
        Swept::R => k::log_ratio(x.z, x.w),
    }
}

/// The subject's answer at `S`: the value and `d/dz`, widened exactly to binary64; nothing when the
/// record holds no usable input.
pub(super) fn answer<S: Real + Into<f64>>(id: Swept, record: &Record) -> Output {
    let Some(x) = input::<S>(id, record) else {
        return Output::new();
    };
    let r = shipped(id, x.seed());
    Output::from([
        ("value".to_string(), vec![r.v.into()]),
        ("d_branch".to_string(), r.d.map(Into::into).to_vec()),
    ])
}

/// A coefficient id answered outside [`Swept`] (`0062`): no switch of its own, so the sweep must not
/// see it, and its answer is a public function's.
///
/// An enum with an exhaustive `answer`, for the reason the `So3` note gives. `Helicoid` and
/// `HostStd` both dispatch through it, so what a subject `supports` and what it answers cannot
/// part: they once did, and `just conformance-twin` stopped on `coeff_alpha`'s first record.
#[derive(Clone, Copy)]
pub(super) enum Unswept {
    Alpha,
}

impl Unswept {
    const ALL: [(&'static str, Unswept); 1] = [("coeff_alpha", Unswept::Alpha)];

    pub(super) fn of_fn(fn_id: &str) -> Option<Self> {
        lookup(&Self::ALL, fn_id)
    }

    /// `z = fl(θ·θ)` at `S`, as the swept coefficients form it; `sinc` returns `d/dz`, the
    /// `d_branch` the corpus holds.
    pub(super) fn answer<S: Real + Into<f64>>(self, record: &Record) -> Output {
        let Some(theta) = exact_input::<S>(record, "theta") else {
            return Output::new();
        };
        let z = theta * theta;
        let (value, d) = match self {
            Unswept::Alpha => helicoid::sinc(z),
        };
        Output::from([
            ("value".to_string(), vec![value.into()]),
            ("d_branch".to_string(), vec![d.into()]),
        ])
    }
}
