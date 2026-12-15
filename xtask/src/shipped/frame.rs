//! `so3_from_x_z` and `so3_from_x_z_jac` (`0123` decision 6): `SO3::from_x_axis_z_hint` and its
//! Jacobians on both sides, as the corpus holds them.

use helicoid::{Left, Right, SO3};
use helicoid_linalg::{Real, Vec3, Vector};

use super::{cols_out, scalars};
use crate::conformance::corpus::Record;
use crate::conformance::subject::Output;

/// The value's id and the Jacobians'.
pub(crate) const IDS: [&str; 2] = ["so3_from_x_z", "so3_from_x_z_jac"];

/// `(x, z)` of a record, exactly at `S`, non-finite entries included.
pub(crate) fn frame_inputs<S: Real>(record: &Record) -> Option<(Vec3<S>, Vec3<S>)> {
    let v = |k: &str| {
        scalars::<S>(record, k)
            .filter(|v| v.len() == 3)
            .map(|v| Vector([v[0], v[1], v[2]]))
    };
    Some((v("x")?, v("z")?))
}

/// The value's fields: `q` (`w` first), `sin` and `valid`.
pub(crate) fn value_out<S: Real<Mask = bool> + Into<f64>>(
    r: &SO3<S>,
    sin: S,
    valid: bool,
) -> Output {
    let q = r.quat();
    Output::from([
        (
            "q".to_string(),
            [q.w, q.x, q.y, q.z].map(Into::into).to_vec(),
        ),
        ("sin".to_string(), vec![sin.into()]),
        ("valid".to_string(), vec![if valid { 1.0 } else { 0.0 }]),
    ])
}

/// The shipped answer to `fn_id` at `S`; nothing when the record holds no usable input.
pub(crate) fn answer<S: Real<Mask = bool> + Into<f64>>(fn_id: &str, record: &Record) -> Output {
    let Some((x, z)) = frame_inputs::<S>(record) else {
        return Output::new();
    };
    if fn_id == IDS[0] {
        let (r, sin, valid) = SO3::from_x_axis_z_hint(x, z);
        return value_out(&r, sin, valid);
    }
    let (_, jx_r, jz_r, _, _) = SO3::from_x_axis_z_hint_jacobians::<Right>(x, z);
    let (_, jx_l, jz_l, _, _) = SO3::from_x_axis_z_hint_jacobians::<Left>(x, z);
    Output::from([
        ("Jx_r".to_string(), cols_out(&jx_r)),
        ("Jz_r".to_string(), cols_out(&jz_r)),
        ("Jx_l".to_string(), cols_out(&jx_l)),
        ("Jz_l".to_string(), cols_out(&jz_l)),
    ])
}
