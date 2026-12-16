//! SE(3) chart ids (`se3_{screw,decoupled,world}_{retract,local}`, `0060` decision 8).

use helicoid::{Chart, Decoupled, Screw, Tangent, Twist, WorldTranslation, SE3};
use helicoid_linalg::Real;

use super::{lookup, quat_out, scalars, sen3_of};
use crate::conformance::corpus::Record;
use crate::conformance::subject::Output;

/// An SE(3) chart id this subject answers (`0060` decision 8): `se3_<chart>_{retract,local}`,
/// through the chart types a consumer calls.
#[derive(Clone, Copy)]
pub(super) enum ChartId {
    ScrewRetract,
    ScrewLocal,
    DecoupledRetract,
    DecoupledLocal,
    WorldRetract,
    WorldLocal,
}

impl ChartId {
    const ALL: [(&'static str, ChartId); 6] = [
        ("se3_screw_retract", ChartId::ScrewRetract),
        ("se3_screw_local", ChartId::ScrewLocal),
        ("se3_decoupled_retract", ChartId::DecoupledRetract),
        ("se3_decoupled_local", ChartId::DecoupledLocal),
        ("se3_world_retract", ChartId::WorldRetract),
        ("se3_world_local", ChartId::WorldLocal),
    ];

    pub(super) fn of_fn(fn_id: &str) -> Option<Self> {
        lookup(&Self::ALL, fn_id)
    }

    /// The shipped answer at `S`; nothing when the record holds no usable input. The poses reach
    /// the group through `from_quat_unchecked`, as the geodesic's do.
    pub(super) fn answer<S: Real + Into<f64>>(self, record: &Record) -> Output {
        match self {
            ChartId::ScrewRetract => retract::<S, Screw<S>>(record),
            ChartId::ScrewLocal => local::<S, Screw<S>>(record),
            ChartId::DecoupledRetract => retract::<S, Decoupled<S>>(record),
            ChartId::DecoupledLocal => local::<S, Decoupled<S>>(record),
            ChartId::WorldRetract => retract::<S, WorldTranslation<S>>(record),
            ChartId::WorldLocal => local::<S, WorldTranslation<S>>(record),
        }
    }
}

fn retract<S, C>(record: &Record) -> Output
where
    S: Real + Into<f64>,
    C: Chart<Scalar = S, Point = SE3<S>, Tangent = Twist<S>>,
{
    let (Some(x), Some(tau)) = (
        sen3_of::<S, 1>(record, "q0", "x0"),
        scalars::<S>(record, "tau").filter(|t| t.len() == 6),
    ) else {
        return Output::new();
    };
    let (r, cols) = C::at(&x).retract(&Twist::read_dense(&tau)).parts();
    let mut out = quat_out(&r.quat());
    out.insert("x".to_string(), cols[0].0.map(Into::into).to_vec());
    out
}

fn local<S, C>(record: &Record) -> Output
where
    S: Real + Into<f64>,
    C: Chart<Scalar = S, Point = SE3<S>, Tangent = Twist<S>>,
{
    let (Some(x), Some(y)) = (
        sen3_of::<S, 1>(record, "q0", "x0"),
        sen3_of::<S, 1>(record, "q1", "x1"),
    ) else {
        return Output::new();
    };
    let mut tau = [S::zero(); 6];
    C::at(&x).local(&y).write_dense(&mut tau);
    let tau = tau.map(Into::into);
    Output::from([
        ("phi".to_string(), tau[..3].to_vec()),
        ("rho".to_string(), tau[3..].to_vec()),
    ])
}
