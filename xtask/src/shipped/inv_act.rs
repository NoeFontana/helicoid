//! Inverse-action ids (`0103`: `so3_inv_act`, `se3_inv_act`).

use helicoid::{Left, Quat, Right, SE3, SO3};
use helicoid_linalg::{Mat3, Matrix, Real, Vec3, Vector};

use super::{cols_out, lookup, scalars};
use crate::conformance::corpus::Record;
use crate::conformance::subject::Output;

/// An inverse-action id of `0103` this subject answers, at both precisions: `SO3::inv_act` and
/// `SE3::inv_act` with their right and left `inv_act_jacobians`.
#[derive(Clone, Copy)]
pub(crate) enum InvActId {
    So3,
    Se3,
}

impl InvActId {
    pub(crate) const ALL: [(&'static str, InvActId); 2] = [
        ("so3_inv_act", InvActId::So3),
        ("se3_inv_act", InvActId::Se3),
    ];

    pub(crate) fn of_fn(fn_id: &str) -> Option<Self> {
        lookup(&Self::ALL, fn_id)
    }

    /// The field the moved point is written under.
    pub(crate) fn value_field(self) -> &'static str {
        match self {
            InvActId::So3 => "Rinv_p",
            InvActId::Se3 => "Xinv_p",
        }
    }

    pub(super) fn answer<S: Real + Into<f64>>(self, record: &Record) -> Output {
        let Some((r, t, p)) = inv_act_inputs::<S>(self, record) else {
            return Output::new();
        };
        match self {
            InvActId::So3 => {
                let (jr, dp) = r.inv_act_jacobians::<Right>(p);
                let jl = r.inv_act_jacobians::<Left>(p).0;
                inv_act_out(self, r.inv_act(p), &jr, &jl, &dp)
            }
            InvActId::Se3 => {
                let x = SE3::from_rt(r, t);
                let pt = helicoid_linalg::Point(p.0);
                let (jr, dp) = x.inv_act_jacobians::<Right>(pt);
                let jl = x.inv_act_jacobians::<Left>(pt).0;
                inv_act_out(self, Vector(x.inv_act(pt).0), &jr, &jl, &dp)
            }
        }
    }
}

/// `(R, t, p)` of an inverse-action record, exactly at `S`; `t` is `0` for `so3_inv_act`, whose
/// records hold none. The quaternion is moved in as a struct literal, as `so3_act`'s is.
pub(crate) fn inv_act_inputs<S: Real>(
    id: InvActId,
    record: &Record,
) -> Option<(SO3<S>, Vec3<S>, Vec3<S>)> {
    let q = scalars::<S>(record, "q").filter(|q| q.len() == 4)?;
    let p = scalars::<S>(record, "p").filter(|p| p.len() == 3)?;
    let t = match id {
        InvActId::So3 => vec![S::zero(); 3],
        InvActId::Se3 => scalars::<S>(record, "x").filter(|x| x.len() == 3)?,
    };
    let r = SO3::from_quat_unchecked(Quat {
        w: q[0],
        x: q[1],
        y: q[2],
        z: q[3],
    });
    Some((r, Vector([t[0], t[1], t[2]]), Vector([p[0], p[1], p[2]])))
}

/// An inverse-action answer as the corpus holds it: the point, then `Jr`, `Jl` (`3 x 3` for
/// SO(3), `3 x 6` for SE(3)) and `Jp`, column-major.
pub(crate) fn inv_act_out<S: Real + Into<f64>, const C: usize>(
    id: InvActId,
    x: Vec3<S>,
    jr: &Matrix<S, 3, C>,
    jl: &Matrix<S, 3, C>,
    dp: &Mat3<S>,
) -> Output {
    Output::from([
        (id.value_field().to_string(), x.0.map(Into::into).to_vec()),
        ("Jr".to_string(), cols_out(jr)),
        ("Jl".to_string(), cols_out(jl)),
        ("Jp".to_string(), cols_out(dp)),
    ])
}
