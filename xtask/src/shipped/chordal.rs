//! `so3_chordal_mean`'s records (`0122` decision 6): the samples a record holds, at `S`, and the
//! answer as the corpus holds it.

use helicoid::{Quat, SO3};
use helicoid_linalg::{Real, Vec3};

use super::scalars;
use crate::conformance::corpus::Record;
use crate::conformance::subject::Output;

/// `(Rᵢ, wᵢ)` of a record, exactly at `S`: `q` holds the quaternions `[w, x, y, z]` one after
/// another and `w` the weights, one per quaternion. Each quaternion is moved in as a struct
/// literal, as `so3_act`'s is. Nothing when the record holds no usable input.
pub(crate) fn chordal_inputs<S: Real>(record: &Record) -> Option<Vec<(SO3<S>, S)>> {
    let q = scalars::<S>(record, "q")?;
    let w = scalars::<S>(record, "w")?;
    if w.is_empty() || q.len() != 4 * w.len() {
        return None;
    }
    let samples = q.chunks_exact(4).zip(w).map(|(q, w)| {
        let r = SO3::from_quat_unchecked(Quat {
            w: q[0],
            x: q[1],
            y: q[2],
            z: q[3],
        });
        (r, w)
    });
    Some(samples.collect())
}

/// `(R̄, λ)` as the corpus holds them: `q`, `w` first, and `lambda`.
pub(crate) fn chordal_out<S: Real + Into<f64>>(mean: &SO3<S>, lambda: Vec3<S>) -> Output {
    let q = mean.quat();
    Output::from([
        (
            "q".to_string(),
            [q.w, q.x, q.y, q.z].map(Into::into).to_vec(),
        ),
        ("lambda".to_string(), lambda.0.map(Into::into).to_vec()),
    ])
}
